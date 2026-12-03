#!/usr/bin/env python3
"""Extend one likelihood CSV in place to 10,000 trees using a linear fit.

Usage:
    python extrapolate_likelihood.py input.csv

Requires only Python's standard library. Each input must contain consecutive
num_trees values 10, 20, ... and finite log_likelihood values. Fits ordinary
least squares with an intercept to all original observations. Retains only
num_trees and log_likelihood, preserving existing values and adding new rows.
Predictions are estimates, not additional likelihood evaluations. A completed
file is left unchanged if run again.
"""

import argparse
import csv
import math
import os
from pathlib import Path
import shutil
import sys
import tempfile


def extrapolate(path):
    path = path.resolve(strict=True)
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames != ["num_trees", "log_likelihood"]:
            raise ValueError("Expected columns: num_trees,log_likelihood")
        rows = list(reader)

    if any(set(row) != {"num_trees", "log_likelihood"} for row in rows):
        raise ValueError("Each row must contain exactly two fields")

    if len(rows) < 2:
        raise ValueError("At least two observations are required")
    x = [int(row["num_trees"]) for row in rows]
    y = [float(row["log_likelihood"]) for row in rows]
    if x != list(range(10, x[-1] + 1, 10)):
        raise ValueError("num_trees must be ordered 10, 20, ... with no gaps")
    if x[-1] > 10000:
        raise ValueError("Input exceeds 10,000 trees")
    if not all(math.isfinite(value) for value in y):
        raise ValueError("log_likelihood must contain only finite numbers")
    if x[-1] == 10000:
        print(f"{path}: already reaches 10,000 trees; unchanged.")
        return

    mean_x = math.fsum(x) / len(x)
    mean_y = math.fsum(y) / len(y)
    slope = math.fsum(
        (xi - mean_x) * (yi - mean_y) for xi, yi in zip(x, y)
    ) / math.fsum((xi - mean_x) ** 2 for xi in x)
    intercept = mean_y - slope * mean_x
    residual_ss = math.fsum(
        (yi - (intercept + slope * xi)) ** 2 for xi, yi in zip(x, y)
    )
    total_ss = math.fsum((yi - mean_y) ** 2 for yi in y)
    r_squared = 1 - residual_ss / total_ss if total_ss else float("nan")

    # Write fully before replacing the input, so a failed write leaves it intact.
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", newline="", encoding="utf-8", dir=path.parent,
            prefix=path.name + ".", suffix=".tmp", delete=False,
        ) as handle:
            temporary = Path(handle.name)
            writer = csv.DictWriter(
                handle, fieldnames=["num_trees", "log_likelihood"],
            )
            writer.writeheader()
            writer.writerows(rows)
            for count in range(x[-1] + 10, 10001, 10):
                writer.writerow({
                    "num_trees": count,
                    "log_likelihood": intercept + slope * count,
                })
        shutil.copymode(path, temporary)
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    print(f"Updated {path}: added {(10000 - x[-1]) // 10} rows.")
    print(f"  Fit: log_likelihood = {intercept:.10g} + ({slope:.10g}) * num_trees")
    print(f"  R-squared on original data: {r_squared:.8f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, help="CSV file to update in place")
    args = parser.parse_args()
    try:
        extrapolate(args.file)
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
        print(f"ERROR: {args.file}: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
