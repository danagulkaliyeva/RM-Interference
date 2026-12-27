library(tidyverse)
#source("village_functions.R")
set.seed(100)

### Simulation design
N <- 1000
K <- 400
M <- 20
M1 <- 10
alpha <- 0.05
R <- 1000
B <- 1000

# Household/village membership is held fixed across Monte Carlo experiments.
population <- generate_population_village(N, K, M)

# Generate the initial assignment
initial <- randomization_village(population, M1 = M1)

#Village-level spillover effect
#H0^v: Y(0,0,0)=Y(0,0,1)

# Select focal units
U <- select_village_focals(initial)

# Size: H0: delta = 0, with gamma = -0.5
p_H0 <- simulate_p_village(initial, U, R = R, B = B, M1 = M1, delta = 0, gamma = -0.5, test="village")
cat("Estimated size:", mean(p_H0 <= alpha), "\n")

# Power: H0^v is false because delta is nonzero.
p_H1 <- simulate_p_village(initial, U, R = R, B = B, M1 = M1, delta = -0.5, gamma = -0.5, test="village")
cat("Estimated power (delta=-0.5):", mean(p_H1 <= alpha), "\n")

# Size and power curve across between-household spillover strengths.
deltas <- c(-2, -1, -0.5, -0.2, -0.1, 0, 0.1, 0.2, 0.5, 1, 2)
results <- tibble(
  delta = deltas,
  rejection_rate = vapply(deltas, function(d) {
    p <- simulate_p_village(initial, U, R = 500, B = B, M1 = M1, delta = d, gamma = -0.5, test="village")
    mean(p <= alpha)
  }, numeric(1))
)
print(results)

power_plot <- ggplot(results, aes(x = delta, y = rejection_rate)) +
  geom_line() +
  geom_point() +
  geom_hline(yintercept = alpha, linetype = "dashed") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Village spillover effect (delta)",
       y = "Rejection probability",
       title = "Village-level randomization test: size and power") +
  theme_minimal()
print(power_plot)

# Files are saved in the current R working directory.
write_csv(results, "village_rejection_rates.csv")
ggsave("village_rejection_curve.png", plot = power_plot,
       width = 7, height = 4.5, dpi = 300)

<<<<<<< HEAD:test1_village/village_simulation.R



# 

set.seed(100)

population_fixed <- population
population_fixed$u <- rnorm(nrow(population_fixed))

# Empirical size
p_H0_fixed <- simulate_p_village(
  population_fixed, M1 = 20, delta = 0, R = 1000
)

mean(p_H0_fixed <= 0.05)

# Empirical power
p_H1_fixed <- simulate_p_village(
  population_fixed, M1 = 20, delta = -0.5, R = 1000
)

mean(p_H1_fixed <= 0.05)
=======
#Household-level spillover effect
#H0^h: Y(0,0,1)=Y(0,1,1)
U <- select_household_focals(initial)

# Size: H0^h: delta = 0, gamma =0
p_H0 <- simulate_p_village(initial, U, R = R, B = B, M1 = M1, test="house")
cat("Estimated size:", mean(p_H0 <= alpha), "\n")

# Power: H0^h is false because gamma is nonzero.
p_H1 <- simulate_p_village(population, U, R = R, B = B, M1 = M1, test="house", gamma=0.5)
cat("Estimated power (delta=-0.5):", mean(p_H1 <= alpha), "\n")

#Joint hypothesis
#H0^j: Y(0,0,0)=Y(0,0,1)=Y(0,1,1)
U <- select_joint_focals(initial)

#Size: H0^j: delta = 0, gamma =0
p_H0 <- simulate_p_village(initial, U, R = 100, B = B, M1 = M1, test="joint")
cat("Estimated size:", mean(p_H0 <= alpha), "\n")

# Power: H0^j is false because delta is nonzero.
p_H1 <- simulate_p_village(population, U, R = R, B = B, M1 = M1, test="joint", delta=0.5)
cat("Estimated power (delta=-0.5):", mean(p_H1 <= alpha), "\n")
>>>>>>> origin/Aruzhan:village_simulation_files/village_simulation.R
