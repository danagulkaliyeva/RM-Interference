library(tidyverse)
#source("\village_simulation_files\village_functions.R")
set.seed(100)

# One population with 200 households in 50 villages (4 households/village).
N <- 1000
K <- 200
M <- 50
M1 <- 20 # Number of treated villages; need not be M/2.

population <- generate_population_village(N, K, M)
assigned <- randomization_village(population, M1)

# Checks for the three-stage design.
stopifnot(
  n_distinct(assigned$village[assigned$Vv == 1]) == M1,
  n_distinct(assigned$j[assigned$Wj == 1]) == M1,
  sum(assigned$Zi) == M1
)

# Under H0: delta=0. Within-household spillovers gamma=-0.5 remain.
data_H0 <- generate_outcomes_village(assigned, delta = 0, gamma = -0.5)
focals_H0 <- select_village_focals(data_H0)
print(table(focals_H0$Ev)) # Expected: M-M1 with 0; M1 with 1
print(p_val_village(B = 1000, selected = focals_H0)$p)

# Under H1: between-household (same-village) spillover delta=-0.5.
data_H1 <- generate_outcomes_village(assigned, delta = -0.5, gamma = -0.5)
focals_H1 <- select_village_focals(data_H1)
print(table(focals_H1$Ev))
print(p_val_village(B = 1000, selected = focals_H1)$p)
