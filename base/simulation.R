library(tidyverse)
source("base/functions.R")

### Simulation
set.seed(100)
N <- 1000
K <- 200
Kj <- 100

#Initial dataset
initial <- randomization1(N, K, Kj)

# Fixed individual error terms
initial$u <- rnorm(nrow(initial))

# Fixed focal set
U <- select_focalunits(initial)$i

# Size
p_H0 <- simulate_p(initial, U, FALSE, R = 1000)
mean(p_H0 <= 0.05)

# Power
p_H1 <- simulate_p(initial, U, TRUE, R = 1000)
mean(p_H1 <= 0.05)

# Different spillover effects
gammas <- c(0, 0.1, 0.2, 0.5, 1)

results <- tibble(
  gamma = gammas,
  rejection_rate = sapply(gammas, function(g) {
    p <- simulate_p(initial, U, TRUE,
                    gamma = g, R = 500, B = 1000)
    mean(p <= 0.05)
  })
)

result_plot <- ggplot(results, aes(x = gamma, y = rejection_rate)) +
  geom_line() +
  geom_point() +
  geom_hline(yintercept = 0.05, linetype = "dashed") +
  labs(
    x = "",
    y = "Rejection probability",
    title = "Size and power by effect size"
  ) +
  theme_minimal()

ggsave("base/power_size_graph.png", plot = result_plot)


