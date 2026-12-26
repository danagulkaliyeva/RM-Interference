library(tidyverse)
#source("village_functions.R")
set.seed(100)

### Simulation design
N <- 1000
K <- 200
M <- 50
M1 <- 20
alpha <- 0.05
R <- 1000
B <- 1000

# Household/village membership is held fixed across Monte Carlo experiments.
population <- generate_population_village(N, K, M)

# Size: H0^v is true (delta = 0), although gamma = -0.5 is nonzero.
p_H0 <- simulate_p_village(population, M1, delta = 0,
                           gamma = -0.5, R = R, B = B)
cat("Estimated size:", mean(p_H0 <= alpha), "\n")

# Power: H0^v is false because delta is nonzero.
p_H1 <- simulate_p_village(population, M1, delta = -0.5,
                           gamma = -0.5, R = R, B = B)
cat("Estimated power (delta=-0.5):", mean(p_H1 <= alpha), "\n")

# Size and power curve across between-household spillover strengths.
deltas <- c(-2, -1, -0.5, -0.2, -0.1, 0, 0.1, 0.2, 0.5, 1, 2)
results <- tibble(
  delta = deltas,
  rejection_rate = vapply(deltas, function(d) {
    p <- simulate_p_village(population, M1, delta = d,
                            gamma = -0.5, R = 500, B = B)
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