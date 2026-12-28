library(tidyverse)

source("extension/extension_functions.R")
set.seed(100)

### Simulation parameters
N <- 1000
K <- 400
M <- 20
M1 <- 10
alpha <- 0.05
R <- 1000 #### 
B <- 1000 #### 

### Experiment
## Household/village membership is held fixed across Monte Carlo experiments.
# Columns : i - unit, j - household, l - village
population <- generate_population_village(N, K, M)

## Fix error terms
population$u <- rnorm(N, mean = 0, sd = 1)

## Generate the initial assignment
# Columns: Vl - is village treated, Wj - is household treated, Zi - is unit treated,
initial <- randomization_village(population, M1 = M1)

### Testing
# df$y <- a + tau*df$Zi + gamma*df$Wj + delta*df$Vl + df$u 
# so Y(0,0,0) = a + u, Y(0,0,1) = a + delta + u, Y(0,1,1) = a + gamma + delta + u

## Village-level spillover effect
# H0^v: Y(0,0,0) = Y(0,0,1) which is equivalent to delta = 0 here since

# Select focal units
U_village <- select_village_focals(initial)

# Size: H0^v: delta = 0
p_H0 <- simulate_p_village(initial = initial, U = U_village, R = R, B = B, N = N, K = K, M1 = M1, delta = 0, test="village")
cat("Estimated size:", mean(p_H0 <= alpha), "\n")

# Power: H0^v is false because delta is nonzero.
p_H1 <- simulate_p_village(initial = initial, U = U_village, R = R, B = B, N = N, K = K, M1 = M1, delta = -0.5, test="village")
cat("Estimated power (delta=-0.5):", mean(p_H1 <= alpha), "\n")

# Size and power curve across between-household spillover strengths.
effects <- c(-2, -1, -0.5, -0.2, -0.1, 0, 0.1, 0.2, 0.5, 1, 2)
results_village <- tibble(
  effect = effects,
  rejection_rate = vapply(effects, function(e) {
    p <- simulate_p_village(initial = initial, U = U_village, R = R, B = B, M1 = M1, delta = e, test="village")
    mean(p <= alpha)
  }, numeric(1))
)
print(results_village)

power_plot_village <- ggplot(results_village, aes(x = effect, y = rejection_rate)) +
  geom_line() +
  geom_point() +
  geom_hline(yintercept = alpha, linetype = "dashed") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Village-level spillover effect (delta)",
       y = "Rejection probability") +
  theme_minimal()
print(power_plot_village)

# Files are saved in the current R working directory.
write_csv(results_village, "village_level_rejection_rates.csv")
ggsave("village_level_rejection_curve.png", plot = power_plot_village,
       width = 7, height = 4.5, dpi = 300)

set.seed(100)

# Household-level spillover effect
# H0^h: Y(0,0,1)=Y(0,1,1) which is equivalent to gamma = 0 in our model
U_household <- select_household_focals(initial)

# Size: H0^h: gamma = 0
p_H0 <- simulate_p_village(initial = initial, U = U_household, R = R, B = B, M1 = M1, test="household")
cat("Estimated size:", mean(p_H0 <= alpha), "\n")

# Power: H0^h is false because gamma is nonzero.
p_H1 <- simulate_p_village(initial = initial, U = U_household, R = R, B = B, M1 = M1, test="household", gamma=0.5)
cat("Estimated power (gamme=0.5):", mean(p_H1 <= alpha), "\n")

# Size and power curve across within-household spillover strengths.
results_household <- tibble(
  effect = effects,
  rejection_rate = vapply(effects, function(s) {
    p <- simulate_p_village(
      initial = initial, U = U_household, R = R, B = B, M1 = M1,
      gamma = s,
      test = "household"
    )
    mean(p <= alpha)
  }, numeric(1))
)
print(results_household)

power_plot_household <- ggplot(results_household, aes(x = effect, y = rejection_rate)) +
  geom_line() +
  geom_point() +
  geom_hline(yintercept = alpha, linetype = "dashed") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Household spillover effect (gamma - delta)",
       y = "Rejection probability") +
  theme_minimal()
print(power_plot_household)

# Files are saved in the current R working directory.
write_csv(results_household, "household_level_rejection_rates.csv")
ggsave("Household_level_rejection_curve.png", plot = power_plot_household,
       width = 7, height = 4.5, dpi = 300)


# Graph for the paper:
# combining both graphs above
results_two_separate <- bind_rows(
  mutate(results_village, test = "Village"),
  mutate(results_household, test = "Household")
)

power_plot_two_separate <- ggplot(
  results_two_separate,
  aes(x = effect, y = rejection_rate, color = test)
) +
  geom_line() +
  geom_point() +
  geom_hline(yintercept = alpha, linetype = "dashed") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    x = "Spillover effect",
    y = "Rejection probability",
    color = "Test"
  ) +
  theme_minimal()

print(power_plot_two_separate)

ggsave("separate_spillovers_rejection_curve.png", plot = power_plot_two_separate,
       width = 7, height = 4.5, dpi = 300)


# Joint hypothesis
# H0^j: Y(0,0,0)=Y(0,0,1)=Y(0,1,1) which is same as delta = gamma = 0
U_joint <- select_joint_focals(initial)

# P-val calculation is not efficient, especially for joint testing
# For now, reduce the computation time:
R_joint <- 150
B_joint <- 150

effects_joint <- c(-2, -0.5, 0, 0.5, 2)

# Size: H0^j: delta = 0, gamma =0
p_H0 <- simulate_p_village(initial = initial, U = U_joint, R = R_joint, B = B_joint, M1 = M1, test="joint", delta = 0, gamma = 0)
cat("Estimated size:", mean(p_H0 <= alpha), "\n")

# Power: H0^j is false because delta is nonzero.
p_H1 <- simulate_p_village(initial = initial, U = U_joint, R = R_joint, B = B_joint, M1 = M1, test="joint", delta=0.5)
cat("Estimated power (delta=0.5):", mean(p_H1 <= alpha), "\n")

# Power: H0^j is false because gamma is nonzero.
p_H1 <- simulate_p_village(initial = initial, U = U_joint, R = R_joint, B = B_joint, M1 = M1, test="joint", gamma=0.5)
cat("Estimated power (gamma=0.5):", mean(p_H1 <= alpha), "\n")

# Power: H0^j is false because both delta and gamma are nonzero.
p_H1 <- simulate_p_village(initial = initial, U = U_joint, R = R_joint, B = B_joint, M1 = M1, test="joint", delta=0.5, gamma = 0.5)
cat("Estimated power (delta=gamma=0.5):", mean(p_H1 <= alpha), "\n")

# Village spillover only: delta = s, gamma = 0
results_village_only <- tibble(
  effect = effects_joint,
  scenario = "Village only",
  rejection_rate = vapply(effects_joint, function(s) {
    p <- simulate_p_village(
      initial, U = U_joint, R = R_joint, B = B_joint, M1 = M1,
      delta = s, gamma = 0, test = "joint"
    )
    mean(p <= alpha)
  }, numeric(1))
)

# 2. Household spillover only: delta = 0, gamma = s
results_household_only <- tibble(
  effect = effects_joint,
  scenario = "Household only",
  rejection_rate = vapply(effects_joint, function(s) {
    p <- simulate_p_village(
      initial, U = U_joint, R = R_joint, B = B_joint, M1 = M1,
      delta = 0, gamma = s, test = "joint"
    )
    mean(p <= alpha)
  }, numeric(1))
)

# 3. Both spillovers: delta = s, gamma = s
results_both <- tibble(
  effect = effects_joint,
  scenario = "Both spillovers",
  rejection_rate = vapply(effects_joint, function(s) {
    p <- simulate_p_village(
      initial, U = U_joint, R = R_joint, B = B_joint, M1 = M1,
      delta = s, gamma = s, test = "joint"
    )
    mean(p <= alpha)
  }, numeric(1))
)

# Combine results
results_joint <- bind_rows(
  results_village_only,
  results_household_only,
  results_both
)

print(results_joint)

# Plot
power_plot_joint <- ggplot(
  results_joint,
  aes(x = effect, y = rejection_rate,
      color = scenario, linetype = scenario)
) +
  geom_line() +
  geom_point() +
  geom_hline(yintercept = alpha, linetype = "dashed") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    x = "Spillover effect size",
    y = "Rejection probability",
    color = "Alternative",
    linetype = "Alternative"
  ) +
  theme_minimal()

print(power_plot_joint)

# Save results
write_csv(results_joint, "joint_rejection_rates.csv")

ggsave(
  "joint_rejection_curve.png",
  plot = power_plot_joint,
  width = 7, height = 4.5, dpi = 300
)

