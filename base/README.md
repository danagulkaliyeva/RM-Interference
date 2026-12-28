# Base: two-stage household experiment

This folder implements the **two-stage household randomization setting** used as a benchmark for Basse, Feller, and Toulis (2019), *Randomization Tests of Causal Effects under Interference*. There are no published simulations for the paper, so this is our implementation of the design.

## Design

1. Assign `N` individuals to `K` households (at least two individuals per household).
2. Select `Kj` households uniformly for treatment.
3. Select one individual uniformly for treatment within each treated household.
4. Select one untreated **focal individual per household**.
5. Compare focal outcomes for untreated versus treated households; compute a Monte Carlo conditional randomization p-value by reassigning exactly `Kj` treated households.

For the simulation in `functions.R`,

```text
Y_i = a + tau * Zi + gamma * (Wj - Zi) + u_i,
```

when `interference=TRUE`; otherwise the `gamma = 0`. For the untreated focal units, the household-spillover null is `gamma = 0`.

## Files

| File | Purpose |
| --- | --- |
| `functions.R` | `randomization1()`, `generate_outcomes()`, `select_focalunits()`, `test_spillover()`, `p_val()`, `simulate_p()` |
| `example.R` | One simulated assignment; calculates p-values with and without household spillovers |
| `simulation.R` | Monte Carlo size/power and a rejection-probability curve varying `gamma` |
| `power_size_graph.png` | Saved output figure |
| `Test1.R` | Generic Bernoulli-assignment experiment |

## How to run

Start R in the `base/` directory, then run:

```r
library(tidyverse)
source("functions.R")
source("example.R")
source("simulation.R")  # computationally more expensive
```

`R` denotes the number of simulated experiments; `B` denotes the number of assignments sampled to calculate **each** conditional randomization p-value. The p-value uses the usual Monte Carlo correction:

```text
p = (1 + number of simulated statistics >= observed statistic) / (B + 1).
```

The main `simulation.R` regenerates population membership, assignments, and errors each repetition; it does not hold a finite population fixed across repetitions.

## Notes

- Install `tidyverse` if needed (`install.packages("tidyverse")`).
- `Test1.R` explores a different unrestricted Bernoulli assignment mechanism. It can also generate treatment allocations with no members in one exposure group, for which its mean-difference statistic is undefined.