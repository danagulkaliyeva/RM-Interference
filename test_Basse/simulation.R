library(tidyverse)

### Simulation
set.seed(100)
N <- 1000
K <- 200
Kj <- 100

# Size
p_H0 <- simulate_p(FALSE, R = 1000)
mean(p_H0 <= 0.05)

# Power
p_H1 <- simulate_p(TRUE, R = 1000)
mean(p_H1 <= 0.05)



gammas <- c(0, -0.1, -0.2, -0.5, -1)

results <- tibble(
  gamma = gammas,
  rejection_rate = sapply(gammas, function(g) {
    p <- simulate_p(TRUE, gamma = g, R = 500, B = 1000)
    mean(p <= 0.05)
  })
)

ggplot(results, aes(x = gamma, y = rejection_rate)) +
  geom_line() +
  geom_point() +
  geom_hline(yintercept = 0.05, linetype = "dashed") +
  labs(
    x = "Spillover effect (gamma)",
    y = "Rejection probability",
    title = "Rejection Probability by Spillover Effect"
  ) +
  theme_minimal()


