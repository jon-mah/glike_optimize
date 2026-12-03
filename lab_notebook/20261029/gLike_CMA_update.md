# gLike CMA update

## Summary

Consult this lab [notebook entry](../20261007/20261007.md) for further details on code refactoring / restructuring. There are three major changes:
* Replaced arbitrary parameter scaling with log-scaled normalization
    * All parameters are now mapped onto a normalized [0, 1] space instead of arbitrarily scaling down by a factor of 50,000 for population (as an example)
    * This results in multiplicative (logarithmic) rather than additive parameter geometry, which is likely much more appropriate for demographic parameters which span orders of magnitude.
    * CMA-ES precision of 0.05 is now interpretable and evenly applied to all parameters
* Parameter bounds (e.g., time can't be negative) and parameter restrictions (e.g., time parameters must strictly increase from t_1 --> t_2 --> t_3 --> etc.)
    * Ad hoc parameter clipping / repair is no longer needed (e.g., we used to do: if time is negative, set to 0.00001, etc.) 
* "Generations" in CMA-ES are now clearly defined and able to be tracked. As a consequence of this, we can now more directly compare performance between the methods.

**Note**: All simulations have been done with:
* 20 generations
* 25 trees
* The same initial starting conditions
* the 3G09 demographic model encoded with no migration
* kappa = 10,000 or kappa = 20,000
    * Note: kappa > 20,000 might not be computationally viable with 25 trees due to memory error. I have been requesting all available memory on a node and still encountering OOM errors. Either the number of trees would need to decrease or kappa would need to be at or below 20,000.

## Performance benchmark: log likelihood
![Image](./loglikelihood_comparison_logp_true.png)
![Image](./loglikelihood_comparison.png)

In all cases it seems we still have the phenomenon in which the log likelihood of the true simulation parameters is outperformed by the log likelihood of the fit parameters.

For gLike, increasing kappa from 10,000 to 20,000 did not seem to substantially increase the log likelihood; however, there does seem to be some improvement in log likelihood due to kappa with CMA-ES.

## Performance benchmark: runtime
![Image](./runtime.png)

In this case again we find that kappa increases the runtime. We also find that, again, CMA-ES seems to outperform the original gLike method in terms of runtime.

## Performance benchmark: percentage error
![Image](./gLike_param_error.png)
![Image](./CMA_ES_param_error.png)

## Parameter movement across generations: CMA-ES
* I don't have similar results for kappa as the log output is quite different and I haven't written a log parsing script for the gLike optimizer (needs cases for x_up, x, and x_down)
![Image](./t1_chronological_10000.png)
![Image](./t1_chronological_20000.png)
![Image](./t2_chronological_10000.png)
![Image](./t2_chronological_20000.png)
![Image](./t3_chronological_10000.png)
![Image](./t3_chronological_20000.png)
![Image](./N_anc_chronological_10000.png)
![Image](./N_anc_chronological_20000.png)
![Image](./N_yri_chronological_10000.png)
![Image](./N_yri_chronological_20000.png)
![Image](./N_ooa_chronological_10000.png)
![Image](./N_ooa_chronological_20000.png)
![Image](./N_ceu_chronological_10000.png)
![Image](./N_ceu_chronological_20000.png)
![Image](./N_chb_chronological_10000.png)
![Image](./N_chb_chronological_20000.png)
![Image](./gr_ceu_chronological_10000.png)
![Image](./gr_ceu_chronological_20000.png)
![Image](./gr_chb_chronological_10000.png)
![Image](./gr_chb_chronological_20000.png)

## TODO
* Where to improve:
    * Initial guesses (don't start with 10 generations for time, etc.)
        * Random distribution of initial guesses between [0 1]
* Increase number of trees
* Increase number of generations
* Increase precision
* Try CMA-ES and gLike with true starting initial conditions