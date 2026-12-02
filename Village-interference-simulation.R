# Run from the folder containing functions.R.
source("C:/Users/user/Desktop/Research Module in Econometrics and Statistics/Village-interference-functions.R")
set.seed(100)

### Simulation: size and power of the test of H0^v.
N <- 1000
K <- 200
M <- 100
M1 <- 50
alpha <- 0.05
R <- 1000  # Monte Carlo replications of the experiment
B <- 1000  # Conditional randomization draws per replication

# Fixed population and baseline potential outcomes for all experiments.
population <- make_population(N, K, M)
u <- rnorm(N)

# Size: gamma = 0, allowing household spillover delta != 0.
p_H0 <- simulate_p(FALSE, gamma = 0, R = R, B = B,
                   N = N, K = K, M = M, M1 = M1,
                   population = population, u = u, delta = -0.5)
size <- mean(p_H0 <= alpha)
print(size)
print(binom.test(sum(p_H0 <= alpha), R)$conf.int)

# Power: gamma = -0.5.
p_H1 <- simulate_p(TRUE, gamma = -0.5, R = R, B = B,
                   N = N, K = K, M = M, M1 = M1,
                   population = population, u = u, delta = -0.5)
power <- mean(p_H1 <= alpha)
print(power)
print(binom.test(sum(p_H1 <= alpha), R)$conf.int)

# Rejection probability by spillover effect (same gamma grid as original).
gammas <- c(0, -0.1, -0.2, -0.5, -1)

R_curve <- 500
p_by_gamma <- lapply(gammas, function(g) {
  set.seed(101)
  simulate_p(TRUE, gamma = g, R = R_curve, B = B,
             N = N, K = K, M = M, M1 = M1,
             population = population, u = u, delta = -0.5)
})
rejections <- vapply(p_by_gamma, function(p) sum(p <= alpha), integer(1))
CI <- t(vapply(rejections, function(r) binom.test(r, R_curve)$conf.int, numeric(2)))
results <- data.frame(gamma = gammas, rejection_rate = rejections / R_curve,
                      lower = CI[, 1], upper = CI[, 2], R = R_curve, B = B)
results <- results[order(results$gamma), ]
print(results)
write.csv(results, "village_power_size_results.csv", row.names = FALSE)


if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  p <- ggplot(results, aes(x = gamma, y = rejection_rate)) +
    geom_line() + geom_point() +
    geom_hline(yintercept = alpha, linetype = "dashed") +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Spillover effect (gamma)", y = "Rejection probability",
         title = "Rejection Probability by Spillover Effect") +
    theme_minimal()
  print(p)
  ggsave("village_power_size_graph.png", p, width = 10, height = 8, dpi = 150)
} else {
  png("village_power_size_graph.png", width = 1000, height = 800)
  plot(results$gamma, results$rejection_rate, type = "b", pch = 19,
       ylim = c(0, 1), xlab = "Spillover effect (gamma)",
       ylab = "Rejection probability", main = "Rejection Probability by Spillover Effect")
  abline(h = alpha, lty = 2)
  dev.off()
}


# For a study with unequal numbers of households per village - M < K/2.
M_grid <- c(20, 50, 100)
sensitivity <- do.call(rbind, lapply(M_grid, function(M_current) {
   M1_current <- M_current / 2
   pop_current <- make_population(N, K, M_current)
   p <- simulate_p(TRUE, gamma = -0.5, R = 500, B = B,
                   N = N, K = K, M = M_current, M1 = M1_current,
                   population = pop_current, u = u)
   data.frame(M = M_current, M1 = M1_current, power = mean(p <= alpha))
 }))
print(sensitivity)
