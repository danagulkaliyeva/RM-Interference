Village-level randomization test (extension of Basse et al. 2019)

Files:
  village_functions.R    Population, 3-stage randomization, outcome model, focal selection, p-value, MC replication.
  village_example.R      One experiment under H0 and H1; verifies design counts.
  village_simulation.R   1,000-run size/power and a rejection-rate curve across delta values.

Put all three .R files in one directory and run in R/RStudio:
  source("village_example.R")
  source("village_simulation.R")

Required R package: tidyverse (install.packages("tidyverse") if missing).

Design: select M1 of M villages; within each treated village select 1 household; within each such household select 1 individual.
Focal selection: uniformly choose 1 untreated household per village, then 1 focal individual from that household.
Exposures for focals: (0,0,0) if their village is untreated vs (0,0,1) if treated.

Outcome model:
  y = a + tau*Zi + gamma*(Wj-Zi) + delta*(Vv-Wj) + u,
  u ~ N(0, sigma^2).
  H0: delta=0; H1: delta!=0. gamma can be nonzero under H0.

p-value: (1 + number of B permuted statistics >= observed statistic)/(B+1).
Permutation keeps exactly M1 exposed focal units. This is a Monte Carlo test, not exhaustive enumeration.

The population (households/villages) is generated once and fixed across simulation replications.
Random errors, treatment assignments, and focal units are generated anew for each replication.

Outputs of village_simulation.R (current R working directory):
  village_rejection_rates.csv
  village_rejection_curve.png

Note: R execution was not available in the file-creation environment; scripts have not been run in R here.
