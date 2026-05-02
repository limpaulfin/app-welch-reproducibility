# app-welch-reproducibility

Reference code for the APP-Welch sample-size rule under unequal variances. Working paper companion.

## What it is

Two independent implementations of the same formula:

- `python/welch_app.py` — primary, uses `scipy.stats`.
- `R/verify.R` — verification, base R only.

Both compute per-group `n_min`, Welch effective degrees of freedom `ν*`, the `t`-critical value, standard error, and confidence-interval half-width for two-group means with possibly unequal standard deviations.

## Run it

Python:

```bash
pip install scipy numpy
python python/welch_app.py
python python/simulation.py --f 0.20 --c 0.95 --reps 10000
```

R:

```bash
Rscript R/verify.R
```

## Cross-check

Python and R outputs at the same inputs must agree to within Monte Carlo standard error (about 0.003 for 10 000 replications).

## Data

`data/synthetic_two_groups.csv` is a small synthetic example (10 + 10 rows, mean zero, unit variance scaled). Real data is not redistributed here.

## License

MIT.
