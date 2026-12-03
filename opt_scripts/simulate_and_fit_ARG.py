""" Simulate or load an Ancestral Recombination Graph (ARG), then fit it.

JCM 20260801
"""


import sys
import os
import logging
import time
import argparse
import warnings

sys.path.append('../glike/')
import estimate

import glike
import msprime
import json
import tskit
import numpy
import scipy.stats.distributions
import scipy.integrate
import scipy.optimize
import pandas as pd
import math

class ArgumentParserNoArgHelp(argparse.ArgumentParser):
    """Like *argparse.ArgumentParser*, but prints help when no arguments."""

    def error(self, message):
        """Print error message, then help."""
        sys.stderr.write('error: %s\n\n' % message)
        self.print_help()
        sys.exit(2)


class SimulateARG():
    """Wrapper class to allow functions to reference each other."""

    def ExistingFile(self, fname):
        """Return *fname* if existing file, otherwise raise ValueError."""
        if os.path.isfile(fname):
            return fname
        else:
            raise ValueError("%s must specify a valid file name" % fname)

    ########## Three popopulation out of Africa
    def three_pop_out_of_africa_demo_no_m(self,
        t1 = 848, t2 = 5600, t3 = 8800,
        N_anc = 7300, N_yri = 12300, N_ooa = 2100,
        N_ceu = 1000, N_chb = 510,
        gr_ceu = 0.004, gr_chb = 0.0055,
    ):
        # Migration matrices for each demographic epoch
        Q0 = numpy.array([
            [0,  0,                 0],
            [ 0,            0,      0],
            [ 0,             0,                0]
        ]) if max(0, 0, 0) > 0 else None

        Q1 = numpy.array([
            [0,  0],
            [ 0, 0]
        ]) if 0 > 0 else None

        demo = glike.Demo()

        # ---------------------------------------------------------
        # Epoch 0 -> t1
        #
        # Three populations:
        #   yri
        #   ceu
        #   chb
        #
        # CEU and CHB are growing populations.
        # ---------------------------------------------------------

        demo.add_phase(
            glike.Phase(
                0,
                1e-6,
                [
                    1/N_yri,
                    1/(N_ceu * math.exp(gr_ceu * t1)),
                    1/(N_chb * math.exp(gr_chb * t1))
                ],
                grs=[0, gr_ceu, gr_chb],
                populations=["yri", "ceu", "chb"]
            )
        )

        demo.add_phase(
            glike.Phase(
                1e-6,
                t1,
                [
                    1/N_yri,
                    1/(N_ceu * math.exp(gr_ceu * t1)),
                    1/(N_chb * math.exp(gr_chb * t1))
                ],
                grs=[0, gr_ceu, gr_chb],
                Q=Q0,
                populations=["yri", "ceu", "chb"]
            ),
            discretize=200
        )

        # ---------------------------------------------------------
        # t1 -> t2
        #
        # CEU and CHB merge into the OOA population.
        #
        # Going backwards in time:
        #
        #     YRI       -> YRI
        #     CEU + CHB -> OOA
        #
        # After t1, CEU/CHB migration is replaced by YRI-OOA
        # migration.
        # ---------------------------------------------------------

        P_ceu_chb_split = numpy.array([
            [1, 0],
            [0, 1],
            [0, 1]
        ])

        demo.add_phase(
            glike.Phase(
                t1,
                t2,
                [
                    1/N_yri,
                    1/N_ooa
                ],
                [0, 0],
                P=P_ceu_chb_split,
                Q=Q1,
                populations=["yri", "ooa"]
            ),
            discretize=500
        )

        # ---------------------------------------------------------
        # t2 -> t3
        #
        # OOA merges into the ancestral YRI population.
        #
        # Going backwards:
        #
        #     YRI + OOA -> ancestral population
        # ---------------------------------------------------------

        P_ooa_split = numpy.array([
            [1],
            [1]
        ])

        demo.add_phase(
            glike.Phase(
                t2,
                t3,
                [1/N_ooa],
                P=P_ooa_split,
                populations=["anc"]
            )
        )

        # ---------------------------------------------------------
        # t3 -> infinity
        #
        # The ancestral population changes size to N_anc.
        # ---------------------------------------------------------

        demo.add_phase(
            glike.Phase(
                t3,
                math.inf,
                [1/N_anc],
                populations=["anc"]
            )
        )

        return demo

    def three_pop_out_of_africa_demography_no_m(self,
        t1=848,
        t2=5600,
        t3=8800,
        N_anc=7300,
        N_yri=12300,
        N_ooa=2100,
        N_ceu=1000,
        N_chb=510,
        gr_ceu=0.004,
        gr_chb=0.0055,
    ):
        demography = msprime.Demography()

        # Present-day populations
        demography.add_population(
            name="yri",
            initial_size=N_yri,
        )

        demography.add_population(
            name="ceu",
            initial_size=N_ceu,
            growth_rate=gr_ceu,
        )

        demography.add_population(
            name="chb",
            initial_size=N_chb,
            growth_rate=gr_chb,
        )

        # t1: CEU and CHB split.
        # Going backwards in time, CHB merges into CEU.
        demography.add_mass_migration(
            time=t1,
            source="chb",
            dest="ceu",
            proportion=1,
        )

        # After the CEU/CHB split, CEU and CHB no longer exchange migrants.
        demography.set_symmetric_migration_rate(
            populations=["ceu", "chb"],
            rate=0,
        )

        # OOA ancestral population
        demography.add_population(
            name="ooa",
            initial_size=N_ooa,
        )

        # t2: OOA population joins the YRI population.
        # Going backwards in time, OOA merges into YRI.
        demography.add_mass_migration(
            time=t2,
            source="ceu",
            dest="yri",
            proportion=1,
        )

        # At t2, CEU/CHB ancestry is represented by the OOA population.
        # Set the appropriate ancestral population size.
        demography.add_population_parameters_change(
            time=t2,
            initial_size=N_ooa,
            growth_rate=0,
            population="yri",
        )

        # t3: ancestral African population size changes.
        demography.add_population_parameters_change(
            time=t3,
            initial_size=N_anc,
            growth_rate=0,
            population="yri",
        )

        return demography


    ########## Three popopulation out of Africa
    def three_pop_out_of_africa_demo(self,
        t1 = 848, t2 = 5600, t3 = 8800,
        N_anc = 7300, N_yri = 12300, N_ooa = 2100,
        N_ceu = 1000, N_chb = 510,
        gr_ceu = 0.004, gr_chb = 0.0055,
        m_yri_ooa = 25e-5, m_yri_ceu = 3e-5,
        m_yri_chb = 1.9e-5, m_ceu_chb = 9.6e-5
    ):
        # Migration matrices for each demographic epoch
        Q0 = numpy.array([
            [-m_yri_ceu-m_yri_chb,  m_yri_ceu,                 m_yri_chb],
            [ m_yri_ceu,            -m_yri_ceu-m_ceu_chb,      m_ceu_chb],
            [ m_yri_chb,             m_ceu_chb,                -m_yri_chb-m_ceu_chb]
        ]) if max(m_yri_ceu, m_yri_chb, m_ceu_chb) > 0 else None

        Q1 = numpy.array([
            [-m_yri_ooa,  m_yri_ooa],
            [ m_yri_ooa, -m_yri_ooa]
        ]) if m_yri_ooa > 0 else None

        demo = glike.Demo()

        # ---------------------------------------------------------
        # Epoch 0 -> t1
        #
        # Three populations:
        #   yri
        #   ceu
        #   chb
        #
        # CEU and CHB are growing populations.
        # ---------------------------------------------------------

        demo.add_phase(
            glike.Phase(
                0,
                1e-6,
                [
                    1/N_yri,
                    1/(N_ceu * math.exp(gr_ceu * t1)),
                    1/(N_chb * math.exp(gr_chb * t1))
                ],
                grs=[0, gr_ceu, gr_chb],
                populations=["yri", "ceu", "chb"]
            )
        )

        demo.add_phase(
            glike.Phase(
                1e-6,
                t1,
                [
                    1/N_yri,
                    1/(N_ceu * math.exp(gr_ceu * t1)),
                    1/(N_chb * math.exp(gr_chb * t1))
                ],
                grs=[0, gr_ceu, gr_chb],
                Q=Q0,
                populations=["yri", "ceu", "chb"]
            ),
            discretize=200
        )

        # ---------------------------------------------------------
        # t1 -> t2
        #
        # CEU and CHB merge into the OOA population.
        #
        # Going backwards in time:
        #
        #     YRI       -> YRI
        #     CEU + CHB -> OOA
        #
        # After t1, CEU/CHB migration is replaced by YRI-OOA
        # migration.
        # ---------------------------------------------------------

        P_ceu_chb_split = numpy.array([
            [1, 0],
            [0, 1],
            [0, 1]
        ])

        demo.add_phase(
            glike.Phase(
                t1,
                t2,
                [
                    1/N_yri,
                    1/N_ooa
                ],
                [0, 0],
                P=P_ceu_chb_split,
                Q=Q1,
                populations=["yri", "ooa"]
            ),
            discretize=500
        )

        # ---------------------------------------------------------
        # t2 -> t3
        #
        # OOA merges into the ancestral YRI population.
        #
        # Going backwards:
        #
        #     YRI + OOA -> ancestral population
        # ---------------------------------------------------------

        P_ooa_split = numpy.array([
            [1],
            [1]
        ])

        demo.add_phase(
            glike.Phase(
                t2,
                t3,
                [1/N_ooa],
                P=P_ooa_split,
                populations=["anc"]
            )
        )

        # ---------------------------------------------------------
        # t3 -> infinity
        #
        # The ancestral population changes size to N_anc.
        # ---------------------------------------------------------

        demo.add_phase(
            glike.Phase(
                t3,
                math.inf,
                [1/N_anc],
                populations=["anc"]
            )
        )

        return demo

    def three_pop_out_of_africa_demography(self,
        t1=848,
        t2=5600,
        t3=8800,
        N_anc=7300,
        N_yri=12300,
        N_ooa=2100,
        N_ceu=1000,
        N_chb=510,
        gr_ceu=0.004,
        gr_chb=0.0055,
        m_yri_ooa=25e-5,
        m_yri_ceu=3e-5,
        m_yri_chb=1.9e-5,
        m_ceu_chb=9.6e-5,
    ):
        demography = msprime.Demography()

        # Present-day populations
        demography.add_population(
            name="yri",
            initial_size=N_yri,
        )

        demography.add_population(
            name="ceu",
            initial_size=N_ceu,
            growth_rate=gr_ceu,
        )

        demography.add_population(
            name="chb",
            initial_size=N_chb,
            growth_rate=gr_chb,
        )

        # Migration between populations
        demography.set_symmetric_migration_rate(
            populations=["yri", "ceu"],
            rate=m_yri_ceu,
        )

        demography.set_symmetric_migration_rate(
            populations=["yri", "chb"],
            rate=m_yri_chb,
        )

        demography.set_symmetric_migration_rate(
            populations=["ceu", "chb"],
            rate=m_ceu_chb,
        )

        # t1: CEU and CHB split.
        # Going backwards in time, CHB merges into CEU.
        demography.add_mass_migration(
            time=t1,
            source="chb",
            dest="ceu",
            proportion=1,
        )

        # After the CEU/CHB split, CEU and CHB no longer exchange migrants.
        demography.set_symmetric_migration_rate(
            populations=["ceu", "chb"],
            rate=0,
        )

        # OOA ancestral population
        demography.add_population(
            name="ooa",
            initial_size=N_ooa,
        )

        # t2: OOA population joins the YRI population.
        # Going backwards in time, OOA merges into YRI.
        demography.add_mass_migration(
            time=t2,
            source="ceu",
            dest="yri",
            proportion=1,
        )

        # At t2, CEU/CHB ancestry is represented by the OOA population.
        # Set the appropriate ancestral population size.
        demography.add_population_parameters_change(
            time=t2,
            initial_size=N_ooa,
            growth_rate=0,
            population="yri",
        )

        # t3: ancestral African population size changes.
        demography.add_population_parameters_change(
            time=t3,
            initial_size=N_anc,
            growth_rate=0,
            population="yri",
        )

        return demography


    def sample_random_start(self, x0, bounds, seed=None):
        """
        Generate random starting parameters using log-uniform
        sampling for positive parameters and linear-uniform
        sampling for parameters whose lower bound is zero.

        Chronological parameters (t1, t2, ...) are sampled
        jointly and sorted to preserve temporal ordering.
        """

        rng = numpy.random.default_rng(seed)

        parameters = list(x0.keys())

        if len(parameters) != len(bounds):
            raise ValueError(
                "Number of parameters does not match number of bounds."
            )

        # -----------------------------------------------------
        # Helper: sample from a log-uniform distribution
        # -----------------------------------------------------
        def log_uniform(low, high):
            if low <= 0:
                raise ValueError(
                    "Log-uniform sampling requires positive bounds."
                )

            if low == high:
                return float(low)

            u = rng.uniform(0.0, 1.0)

            return float(
                numpy.exp(
                    numpy.log(low)
                    + u * (numpy.log(high) - numpy.log(low))
                )
            )

        # -----------------------------------------------------
        # Helper: sample from a linear-uniform distribution
        # -----------------------------------------------------
        def linear_uniform(low, high):

            if low == high:
                return float(low)

            return float(rng.uniform(low, high))

        # -----------------------------------------------------
        # Identify chronological parameters
        # -----------------------------------------------------
        time_parameters = sorted(
            [p for p in parameters
             if p.startswith("t") and p[1:].isdigit()],
            key=lambda p: int(p[1:])
        )

        x_random = {}

        # -----------------------------------------------------
        # Sample chronological parameters jointly
        # -----------------------------------------------------
        if time_parameters:

            time_bounds = []

            for parameter, bound in zip(parameters, bounds):
                if parameter in time_parameters:
                    for value in bound:
                        if isinstance(value, (int, float)):
                            time_bounds.append(float(value))

            time_low = min(time_bounds)
            time_high = max(time_bounds)

            if time_low <= 0:
                raise ValueError(
                    "Chronological log-uniform sampling requires "
                    "a positive lower bound."
                )

            sampled_times = sorted([
                log_uniform(time_low, time_high)
                for _ in time_parameters
            ])

            for parameter, value in zip(
                time_parameters, sampled_times
            ):
                x_random[parameter] = value

        # -----------------------------------------------------
        # Sample all remaining parameters
        # -----------------------------------------------------
        for parameter, bound in zip(parameters, bounds):

            if parameter in time_parameters:
                continue

            low, high = bound

            # Fixed parameters
            if low == high:
                x_random[parameter] = float(low)

            # Log-uniform sampling for strictly positive bounds
            elif low > 0:
                x_random[parameter] = log_uniform(low, high)

            # Linear-uniform sampling when lower bound is zero
            else:
                x_random[parameter] = linear_uniform(low, high)

        # Preserve original parameter ordering
        x_random = {
            parameter: x_random[parameter]
            for parameter in parameters
        }

        return x_random


    def simulateARGParser(self):
        """Return *argparse.ArgumentParser* for ``simulate_ARG.py``."""
        parser = ArgumentParserNoArgHelp(
            description=(
                '''
                Simulate and fit trees, or load an existing 3G09 replicate
                from true_<rep>.trees and positions_<rep>.json. Loaded samples
                must be ordered YRI, CEU, CHB, with equal counts per population.
                '''),
            formatter_class=argparse.ArgumentDefaultsHelpFormatter)
        parser.add_argument(
            '--trees-dir', '--TREES_DIR', dest='TREES_DIR',
            # default='/project2/jitang_1167/projects/glike_sglike_data/glike_on_3g09_model/trees_reps20-trees20_msprime1.0.0_no-mig-in-sim-est',
            # default='/project2/jitang_1167/projects/glike_sglike_data/glike_on_3g09_model/trees_reps20-trees20_msprime1.0.0_fix-all-mig-rates',
            help='Directory containing true_<rep>.trees and positions_<rep>.json; '
                 'skip simulation when supplied.')
        parser.add_argument(
            '--rep', '--REP', dest='REP', type=int,
            help='Replicate ID in the input filenames (required with --trees-dir).')
        parser.add_argument(
            '--samples-per-pop', '--N_SAMPLES_PER_POP',
            dest='N_SAMPLES_PER_POP', type=int, default=500,
            help='Number of sample nodes per population in loaded trees '
                 '(YRI, then CEU, then CHB; not diploid individuals).')
        parser.add_argument(
            '--N_SAMPLES', type=float,
            dest='N_SAMPLES',
            help=('Number of samples to be simulated.'),
            default=1000.0)
        parser.add_argument(
            '--SEQUENCE_LENGTH', type=float,
            dest='SEQUENCE_LENGTH',
            help=('Length of sequence to be simulated.'),
            default=3e7)
        parser.add_argument(
            '--RECOMBINATION_RATE', type=float,
            dest='RECOMBINATION_RATE',
            help=('Rate of recombination.'),
            default=1e-8)
        parser.add_argument(
            '--SEED', type=int,
            dest='SEED',
            help=('Random seed.'),
            default=1)
        parser.add_argument(
            '--NUM_TREES', type=int,
            dest='NUM_TREES',
            help=('Number of equally distant trees to simulate.'),
            default=10)
        parser.add_argument(
            '--OPTIMIZER', type=str,
            dest='OPTIMIZER',
            help=('Optimization strategy for fitting ARGs.'),
            default='maximize')
        parser.add_argument(
            '--MODEL', type=str,
            dest='MODEL',
            help=('Assumed demographic scenario.'),
            default='NH')
        parser.add_argument(
            '--KAPPA', type=int,
            dest='KAPPA',
            help=('Kappa parameter for the simulation.'),
            default=10000)
        parser.add_argument(
            '--TRUE_START', action='store_true',
            help=('Initial starting conditions based on simulation.')
        )
        parser.add_argument(
            '--FIXED_START',
            action='store_true',
            default=True,
            help='Fixed starting conditions.'
        )
        parser.add_argument(
            '--RANDOM_START',
            action='store_true',
            default=False,
            help='Generate random starting conditions.'
        )
        parser.add_argument(
            '--START_SEED',
            type=int,
            default=1,
            help='Random seed for optimizer starting conditions.'
        )
        parser.add_argument(
            'outprefix', type=str,
            help='The file prefix for the output files.')
        return parser

    def load_trees(self, trees_dir, rep, n_samples_per_pop, logger):
        """Load one replicate and assign populations by sample-node order."""
        arg_path = os.path.join(trees_dir, f"true_{rep}.trees")
        positions_path = os.path.join(trees_dir, f"positions_{rep}.json")
        for path in (arg_path, positions_path):
            if not os.path.isfile(path):
                raise FileNotFoundError(f"Input file not found: {path}")

        arg = tskit.load(arg_path)
        with open(positions_path) as f:
            positions = json.load(f)
        if not isinstance(positions, list) or not positions:
            raise ValueError(f"{positions_path} must contain a nonempty JSON list.")
        for pos in positions:
            if (isinstance(pos, bool) or not isinstance(pos, (int, float))
                    or not math.isfinite(pos) or not 0 <= pos < arg.sequence_length):
                raise ValueError(
                    f"Invalid tree position {pos!r}; expected 0 <= position "
                    f"< {arg.sequence_length} in {positions_path}."
                )

        sample_ids = list(arg.samples())
        expected = 3 * n_samples_per_pop
        if len(sample_ids) != expected:
            raise ValueError(
                f"Expected {expected} sample nodes ({n_samples_per_pop} per "
                f"population), found {len(sample_ids)} in {arg_path}. "
                "Set --samples-per-pop to match the input."
            )
        pops = (["yri"] * n_samples_per_pop + ["ceu"] * n_samples_per_pop
                + ["chb"] * n_samples_per_pop)
        # Use actual node IDs; these need not be consecutive in external files.
        samples = dict(zip(sample_ids, pops))
        trees = [arg.at(pos).copy() for pos in positions]
        logger.info(f"Loaded {len(trees)} trees from {arg_path}")
        logger.info(
            f"Assigned {n_samples_per_pop} sample nodes each to YRI, CEU, CHB "
            "in sample-node order."
        )
        return trees, samples

    def main(self):
        """Execute main function."""
        # Parse command line arguments
        parser = self.simulateARGParser()
        args = vars(parser.parse_args())
        prog = parser.prog
        if args['TREES_DIR'] is not None:
            if args['REP'] is None:
                parser.error('--rep is required with --trees-dir.')
            if args['MODEL'] not in ('3G09', '3G09_no_m'):
                parser.error('--trees-dir requires --MODEL 3G09 or 3G09_no_m '
                             'for the YRI/CEU/CHB sample mapping.')
            if args['N_SAMPLES_PER_POP'] <= 0:
                parser.error('--samples-per-pop must be positive.')
        elif args['REP'] is not None:
            parser.error('--rep requires --trees-dir.')

        # Assign arguments
        N_SAMPLES = args['N_SAMPLES']
        SEQUENCE_LENGTH = args['SEQUENCE_LENGTH']
        RECOMBINATION_RATE = args['RECOMBINATION_RATE']
        SEED = args['SEED']
        NUM_TREES = args['NUM_TREES']
        OPTIMIZER = args['OPTIMIZER']
        MODEL = args['MODEL']
        KAPPA = args['KAPPA']
        TRUE_START = args['TRUE_START']
        FIXED_START = args['FIXED_START']
        RANDOM_START = args['RANDOM_START']
        START_SEED = args['START_SEED']
        outprefix = args['outprefix']

        # Numpy options
        numpy.set_printoptions(linewidth=numpy.inf)

        # create output directory if needed
        outdir = os.path.dirname(args['outprefix'])
        if outdir:
            if not os.path.isdir(outdir):
                if os.path.isfile(outdir):
                    os.remove(outdir)
                os.mkdir(outdir)

        # Output files: logfile
        # Remove output files if they already exist
        underscore = '' if args['outprefix'][-1] == '/' else '_'
        logfile = '{0}{1}simulate_ARG.log'.format(args['outprefix'], underscore)
        output_posfile = \
            '{0}{1}NH_positions.json'.format(
                args['outprefix'], underscore)
        to_remove = [logfile]
        if args['TREES_DIR'] is None:
            to_remove.append(output_posfile)
        for f in to_remove:
            if os.path.isfile(f):
                os.remove(f)

        # Set up to log everything to logfile.
        logging.shutdown()
        logging.captureWarnings(True)
        logging.basicConfig(
            format='%(asctime)s - %(levelname)s - %(message)s',
            level=logging.INFO)
        logger = logging.getLogger(prog)
        warning_logger = logging.getLogger("py.warnings")
        logfile_handler = logging.FileHandler(logfile)
        logger.addHandler(logfile_handler)
        warning_logger.addHandler(logfile_handler)
        formatter = logging.Formatter(
            '%(asctime)s - %(levelname)s - %(message)s')
        logfile_handler.setFormatter(formatter)
        logger.setLevel(logging.INFO)

        # print some basic information
        logger.info('Beginning execution of {0} in directory {1}\n'.format(
            prog, os.getcwd()))
        logger.info('Progress is being logged to {0}\n'.format(logfile))
        logger.info('Parsed the following arguments:\n{0}\n'.format(
            '\n'.join(['\t{0} = {1}'.format(*tup) for tup in args.items()])))

        samples = {}
        if args['TREES_DIR'] is not None:
            try:
                trees, samples = self.load_trees(
                    args['TREES_DIR'], args['REP'],
                    args['N_SAMPLES_PER_POP'], logger
                )
                print(trees[0])
            except (OSError, ValueError, tskit.FileFormatError) as exc:
                logger.error(f"Could not load input trees: {exc}")
                raise SystemExit(1) from exc
        else:
            # inherit true params from glike
            if MODEL == '3G09' or MODEL == '3G09_no_m':
                demography = self.three_pop_out_of_africa_demography(
                    t1=848, t2=5600, t3=8800,
                    N_anc=7300, N_yri=12300, N_ooa=2100, N_ceu=1000, N_chb=510,
                    gr_ceu=0.004, gr_chb=0.0055,
                    m_yri_ooa=0, m_yri_ceu=0, m_yri_chb=0, m_ceu_chb=0
                )
                arg = msprime.sim_ancestry(
                    {"ceu": N_SAMPLES},
                    sequence_length=SEQUENCE_LENGTH,
                    recombination_rate=RECOMBINATION_RATE,
                    demography=demography,
                    ploidy=1,
                    random_seed=SEED
                )
            elif MODEL == '3I21':
                demography = glike.neandertal_admixture_demography(
                    t1=30, t2=50, t3=73.95, t4=290,
                    N_yri=10000, N_ceu=10000, N_nea = 10000,
                    m1=0.029
                )
                arg = msprime.sim_ancestry(
                    {"ceu": N_SAMPLES},
                    sequence_length=SEQUENCE_LENGTH,
                    recombination_rate=RECOMBINATION_RATE,
                    demography=demography,
                    ploidy=1,
                    random_seed=SEED
                )
            elif MODEL == '4A21':
                demography = glike.ancient_europe_demography()
                arg = msprime.sim_ancestry(
                    {"bronze": N_SAMPLES},
                    sequence_length=SEQUENCE_LENGTH,
                    recombination_rate=RECOMBINATION_RATE,
                    demography=demography,
                    ploidy=1,
                    random_seed=SEED
                )
            else:
                demography = glike.native_hawaiians_demography()
                arg = msprime.sim_ancestry(
                    {"admix": N_SAMPLES},
                    sequence_length=SEQUENCE_LENGTH,
                    recombination_rate=RECOMBINATION_RATE,
                    demography=demography,
                    ploidy=1,
                    random_seed=SEED,
                )

            trees = [
                arg.at((i + 0.5) * SEQUENCE_LENGTH // NUM_TREES).copy()
                for i in range(NUM_TREES)
            ]
            i = 0
            for tree in trees:
                # Save ARG
                output_treefile = \
                    '{0}{1}NH_ARG_{2}.trees'.format(
                        args['outprefix'], underscore, i)
                arg_path = output_treefile
                arg.dump(arg_path)
                i = i + 1

            # Compute and save tree position
            step = int(SEQUENCE_LENGTH) // (NUM_TREES + 1)
            positions = list(range(step, int(SEQUENCE_LENGTH), step))[:NUM_TREES]
            positions_path = output_posfile
            with open(positions_path, "w") as f:
                json.dump(positions, f)

            logger.info('Finished simulating ARG.')

        # Demographic model
        if MODEL == '3G09_no_m':
            x_true = {
                "t1": 848, "t2": 5600, "t3": 8800,
                "N_anc": 7300, "N_yri": 12300, "N_ooa": 2100, "N_ceu": 1000, "N_chb": 510,
                "gr_ceu": 0.004, "gr_chb": 0.0055
            }
            true_demo = self.three_pop_out_of_africa_demo_no_m(**x_true)
        elif MODEL == '3G09':
            x_true = {
                "t1": 848, "t2": 5600, "t3": 8800,
                "N_anc": 7300, "N_yri": 12300, "N_ooa": 2100, "N_ceu": 1000, "N_chb": 510,
                "gr_ceu": 0.004, "gr_chb": 0.0055,
                "m_yri_ooa": 0, "m_yri_ceu": 0, "m_yri_chb": 0, "m_ceu_chb": 0,
            }
            # m1 temporarily set to 0
            true_demo = self.three_pop_out_of_africa_demo(**x_true)
        elif MODEL == '3I21':
            x_true = {
                't1': 30, 't2': 50, 't3': 73.95, 't4': 290,
                'N_yri': 10000, 'N_ceu': 10000, 'N_nea': 10000,
                'm1': 0.029
            }
            # m1 temporarily set to 0, originally set to 0.029
            true_demo = glike.neandertal_admixture_demo(**x_true)
        elif MODEL == '4A21':
            x_true = {
                't1': 140, 't2': 180, 't3': 200, 't4': 600,
                't5': 800, 't6': 1500,'r1': 0.5, 'r2': 0.5, 'r3': 0.75,
                'N_ana': 50000, 'N_neo': 50000, 'N_whg': 10000,
                'N_bronze': 50000, 'N_yam': 5000, 'N_ehg': 10000,
                'N_ne': 5000, 'N_wa': 5000, 'N_ooa': 5000, 'gr': 0.067
            }
            true_demo = glike.ancient_europe_demo(**x_true)
        else:
            x_true = {
                't1':19, 't2':411, 't3':1040, 't4':2004, 'r1':0.0,
                'r2':0.198, 'r3':0.334, 'N_admix':35682, 'N_afr':10000,
                'N_eur':13388, 'N_asia':25234, 'N_pol':15695, 'N_aa':2702,
                'N_ooa':2470, 'N_anc':2665, 'gr':0.078
            }
            true_demo = glike.native_hawaiians_demo(**x_true)
        true_demo.print()

        logp_true = glike.glike_trees(trees, true_demo, samples=samples)
        logger.info(f'Log likelihood of reference parameters: {logp_true}.')
        parameter_scales = None

        if MODEL == '3G09_no_m':
            def fun(t1, t2, t3, N_anc, N_yri, N_ooa, N_ceu, N_chb, gr_ceu, gr_chb):
                demo = self.three_pop_out_of_africa_demo_no_m(
                    t1, t2, t3, N_anc, N_yri, N_ooa, N_ceu, N_chb, gr_ceu, gr_chb
                )
                return glike.glike_trees(trees, demo, samples=samples, kappa=KAPPA, spread=1.0)
            x0 = {
                't1': 1000, 't2': 5000, 't3': 10000,
                'N_anc': 7500, 'N_yri': 12500, 'N_ooa': 2000, 'N_ceu': 1000,
                'N_chb': 500, 'gr_ceu': 0.01, 'gr_chb': 0.01,
            }
            bounds = [
                (1, 't2'), ('t1', 't3'), ('t2', 3e4),
                (100, 50000), (100, 50000), (100, 5000), (100, 5000),
                (100, 5000), (0, 0.05), (0, 0.05),
            ]
        elif MODEL == '3G09':
            def fun(t1, t2, t3, N_anc, N_yri, N_ooa, N_ceu, N_chb, gr_ceu, gr_chb,
                    m_yri_ooa, m_yri_ceu, m_yri_chb, m_ceu_chb):
                demo = self.three_pop_out_of_africa_demo(
                    t1, t2, t3, N_anc, N_yri, N_ooa, N_ceu, N_chb,
                    gr_ceu, gr_chb, m_yri_ooa, m_yri_ceu, m_yri_chb, m_ceu_chb
                )
                return glike.glike_trees(trees, demo, samples=samples, kappa=KAPPA)
            x0 = {
                't1': 10, 't2': 50, 't3': 100,
                'N_anc': 10000, 'N_yri': 10000, 'N_ooa': 10000, 'N_ceu': 10000,
                'N_chb': 10000, 'gr_ceu': 0.1, 'gr_chb': 0.1,
                'm_yri_ooa': 0.0, 'm_yri_ceu': 0.0, 'm_yri_chb': 0.0,
                'm_ceu_chb': 0.0
            }
            bounds = [
                (1, 't2'), ('t1', 't3'), ('t2', 1e4),
                (100, 100000), (100, 100000), (100, 100000), (100, 100000),
                (100, 100000), (0, 0.5), (0, 0.5),
                (0.0, 0.0), (0.0, 0.0), (0.0, 0.0), (0.0, 0.0)
            ]
        elif MODEL == '3I21':
            def fun(t1, t2, t3, t4, N_yri, N_ceu, N_nea, m1):
                demo = glike.neandertal_admixture_demo(
                    t1, t2, t3, t4, N_yri, N_ceu, N_nea, m1
                )
                return glike.glike_trees(trees, demo, samples=samples)
            x0 = {
                't1': 10, 't2': 50, 't3': 100, 't4': 300,
                'N_yri': 10000, 'N_ceu': 10000, 'N_nea': 10000,
                'm1': 0.0
            }
            bounds = [
                (1, 't2'), ('t1', 't3'), ('t2', 't4'), ('t3', 1e3),
                (100, 100000), (100, 100000), (100, 100000), (0.0, 0.0)
            ]
        elif MODEL == '4A21':
            def fun(t1, t2, t3, t4, t5, t6, r1, r2, r3, N_ana, N_neo, N_whg, N_bronze,
                    N_yam, N_ehg, N_chg, N_ne, N_wa, N_ooa, gr):
                demo = glike.ancient_europe_demo(
                    t1, t2, t3, t4, t5, t6,
                    r1, r2, r3, N_ana, N_neo, N_whg, N_bronze, N_yam, N_ehg, N_chg,
                    N_ne, N_wa, N_ooa, gr
                )
            x0 = {
                't1': 100, 't2': 200, 't3': 300, 't4': 500, 't5': 1000, 't6': 2000,
                'r1': 0.5, 'r2': 0.5, 'r3': 0.5,
                'N_ana': 10000, 'N_neo': 10000, 'N_whg': 10000, 'N_bronze': 10000,
                'N_yam': 10000, 'N_ehg': 10000, 'N_ne': 10000, 'N_wa': 10000, 'N_ooa': 10000,
                'gr': 0.1
            }
            bounds = [
                (1, 't2'), ('t1', 't3'), ('t2', 't4'), ('t3', 't5'), ('t4', 't6'),
                ('t5', 5e3), (0, 1), (0, 1), (0, 1),
                (100, 100000), (100, 100000), (100, 100000), (100, 100000),
                (100, 100000), (100, 100000), (100, 100000), (100, 100000),
                (100, 100000), (0, 0.5)
            ]
        else:
            def fun(t1, t2, t3, t4, r1, r2, r3, N_admix, N_afr, N_eur, N_asia,
                    N_pol, N_aa, N_ooa, N_anc, gr):
                demo = glike.native_hawaiians_demo(t1, t2, t3, t4, r1, r2, r3,
                                            N_admix, N_afr, N_eur, N_asia,
                                            N_pol, N_aa, N_ooa, N_anc, gr)
                return glike.glike_trees(trees, demo, samples=samples)

            x0 = {'t1':10, 't2': 100, 't3': 1000, 't4': 2000,
                  'r1':0.25, 'r2':0.25, 'r3':0.25,
                  'N_admix': 10000, 'N_afr': 10000, 'N_eur': 10000,
                  'N_asia': 10000, 'N_pol': 10000, 'N_aa': 10000,
                  'N_ooa': 10000, 'N_anc': 10000, 'gr': 0.1}
            bounds = [(1, "t2"), ("t1", "t3"), ("t2", "t4"), ("t3", 1e4),
                      (0.0, 1.0), (0.0, 1.0), (0.0, 1.0),
                      (100, 100000), (100, 100000), (100, 100000), (100, 100000),
                      (100, 100000), (100, 100000), (100, 100000), (100, 100000),
                      (0, 0.5)]
            print('wrong_model')

        if TRUE_START:
            if MODEL == '3G09_no_m':
                x_true = {
                    "t1": 848, "t2": 5600, "t3": 8800,
                    "N_anc": 7300, "N_yri": 12300, "N_ooa": 2100, "N_ceu": 1000, "N_chb": 510,
                    "gr_ceu": 0.004, "gr_chb": 0.0055
                }
            elif MODEL == '3G09':
                x_true = {
                    "t1": 848, "t2": 5600, "t3": 8800,
                    "N_anc": 7300, "N_yri": 12300, "N_ooa": 2100, "N_ceu": 1000, "N_chb": 510,
                    "gr_ceu": 0.004, "gr_chb": 0.0055,
                    "m_yri_ooa": 0, "m_yri_ceu": 0, "m_yri_chb": 0, "m_ceu_chb": 0,
                }
            elif MODEL == '3I21':
                x_true = {
                    't1': 30, 't2': 50, 't3': 73.95, 't4': 290,
                    'N_yri': 10000, 'N_ceu': 10000, 'N_nea': 10000,
                    'm1': 0.029
                }
            elif MODEL == '4A21':
                x_true = {
                    't1': 140, 't2': 180, 't3': 200, 't4': 600,
                    't5': 800, 't6': 1500,'r1': 0.5, 'r2': 0.5, 'r3': 0.75,
                    'N_ana': 50000, 'N_neo': 50000, 'N_whg': 10000,
                    'N_bronze': 50000, 'N_yam': 5000, 'N_ehg': 10000,
                    'N_ne': 5000, 'N_wa': 5000, 'N_ooa': 5000, 'gr': 0.067
                }
            else:
                x_true = {
                    't1':19, 't2':411, 't3':1040, 't4':2004, 'r1':0.0,
                    'r2':0.198, 'r3':0.334, 'N_admix':35682, 'N_afr':10000,
                    'N_eur':13388, 'N_asia':25234, 'N_pol':15695, 'N_aa':2702,
                    'N_ooa':2470, 'N_anc':2665, 'gr':0.078
                }
            x0 = x_true
        # -----------------------------------------------------
        # Random optimizer initialization
        # -----------------------------------------------------
        if args['RANDOM_START']:

            START_SEED = (
                args['START_SEED']
                if args['START_SEED'] is not None
                else SEED
            )

            x0 = self.sample_random_start(
                x0=x0,
                bounds=bounds,
                seed=START_SEED
            )

            logger.info(
                f'Using randomly generated starting conditions '
                f'(seed={START_SEED}).'
            )

            logger.info(f'Random starting parameters: {x0}')

        logger.info('Starting glike optimization.')
        t_start = time.time()
        if OPTIMIZER == 'CMA_ES':
            print(bounds)
            x, logp = estimate.maximize_CMA_ES(fun, x0, bounds = bounds, model=MODEL, verbose = True, parameter_scales = parameter_scales)
        else:
            x, logp = glike.maximize(fun, x0, bounds = bounds, verbose = True)
        elapsed = time.time() - t_start
        hours = int(elapsed // 3600)
        minutes = int((elapsed % 3600) // 60)

        logger.info('Finished fitting ARG.')
        logger.info(f"Finished in {hours}h {minutes}m {elapsed % 60:.1f}s")
        logger.info(f"Estimated: {x}")
        logger.info(f"logp = {logp}  (true = {logp_true})")
        logger.info('Pipeline executed succesfully.')



if __name__ == '__main__':
    SimulateARG().main()
