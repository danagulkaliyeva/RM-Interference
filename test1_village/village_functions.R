# Village-level extension of Basse, Feller & Toulis (2019)
# Requires dplyr (included in tidyverse).

# Generate a population once, BEFORE treatment is randomized.
# Each household has at least 2 individuals; each village has K/M households.
generate_population_village <- function(N, K, M) {
  stopifnot(N >= 2*K, K %% M == 0, K/M >= 2, M >= 2)

  j <- c(rep(seq_len(K), each = 2),
         sample(seq_len(K), size = N - 2*K, replace = TRUE))
  j <- sample(j)

  # Household-to-village membership is fixed before treatment assignment.
  village_of_household <- sample(rep(seq_len(M), each = K/M))

  df <- tibble::tibble(
    i = seq_len(N),
    j = j,
    l = village_of_household[j]
  )

  df %>%
    dplyr::group_by(j) %>%
    dplyr::mutate(nj = dplyr::n()) %>%
    dplyr::ungroup()
}

# Three-stage randomization:
#   (1) exactly M1 treated villages;
#   (2) exactly one treated household in each treated village;
#   (3) exactly one treated individual in each treated household.
randomization_village <- function(df, M1) {
  villages <- sort(unique(df$l))
  M <- length(villages)
  stopifnot(M1 >= 1, M1 < M)

  treated_villages <- sample(villages, size = M1, replace = FALSE)
  df$Vl <- as.integer(df$l %in% treated_villages)

  treated_households <- vapply(treated_villages, function(v) {
    sample(unique(df$j[df$l == v]), size = 1)
  }, integer(1))
  df$Wj <- as.integer(df$j %in% treated_households)

  df$Zi <- 0L
  for (h in treated_households) {
    treated_i <- sample(which(df$j == h), size = 1)
    df$Zi[treated_i] <- 1L
  }

  df
}

# Potential-outcome DGP consistent with h_i(Z) = (Zi, Wj, Vv):
# Y_i(Z) = a + tau*Zi + gamma*(Wj-Zi) + delta*(Vv-Wj) + u_i.
# The null a=(0,0,0) vs b=(0,0,1) corresponds to delta=0.
# gamma may be nonzero under this null.
generate_outcomes_village <- function(df, delta = 0,
                                      a = 0, tau = 1, gamma = -0.5,
                                      sigma = 1) {
  if (!"u" %in% names(df)) {
  df$u <- rnorm(nrow(df), mean = 0, sd = sigma)
  }
  
  # df$u <- rnorm(nrow(df), mean = 0, sd = sigma)
  
  df$S <- df$Wj - df$Zi  # treated household members other than self
  df$Ev <- df$Vl - df$Wj # treated individuals in other village households

  df$y <- a + tau*df$Zi + gamma*df$S + delta*df$Ev + df$u
  df
}

# Conditioning mechanism: within EACH village first choose one UNTREATED
# household uniformly, then choose one individual uniformly in that household.
select_village_focals <- function(df) {
  eligible <- df %>% dplyr::filter(Wj == 0)

  focal_households <- eligible %>%
    dplyr::distinct(l, j) %>%
    dplyr::group_by(l) %>%
    dplyr::slice_sample(n = 1) %>%
    dplyr::ungroup()

  selected <- eligible %>%
    dplyr::semi_join(focal_households, by = c("l", "j")) %>%
    dplyr::group_by(j) %>%
    dplyr::slice_sample(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(l)

  stopifnot(nrow(selected) == dplyr::n_distinct(df$l),
            all(selected$Zi == 0), all(selected$Wj == 0),
            all(selected$Ev == selected$Vl))
  selected
}

# Absolute difference in means for the focal exposure contrast a vs b.
test_spillover <- function(e, y) {
  stopifnot(length(e) == length(y), all(e %in% c(0, 1)))
  if (all(e == 0) || all(e == 1)) stop("Both exposure groups must be present.")
  abs(mean(y[e == 0]) - mean(y[e == 1]))
}

# Monte Carlo conditional randomization test.
# Permuting focal village exposures is justified by the uniformity result.
# sample(e) preserves exactly M1 exposed focal units, but samples
# permutations with replacement across Monte Carlo replications.
p_val_village <- function(B, selected) {
  stopifnot(B >= 1, !anyDuplicated(selected$l))
  e <- selected$Ev
  y <- selected$y
  stopifnot(all(e == selected$Vl))

  t0 <- test_spillover(e, y)
  t_b <- replicate(B, test_spillover(sample(e), y))

  p <- (1 + sum(t_b >= t0)) / (B + 1)
  list(t0 = t0, t_b = t_b, p = p)
}

# Repeat independent treatment assignments, outcomes and focal selections
# while keeping household/village membership fixed (as in the theoretical design).
simulate_p_village <- function(population, M1, delta = 0,
                               R = 100, B = 1000,
                               a = 0, tau = 1, gamma = -0.5,
                               sigma = 1) {
  replicate(R, {
    selected <- population %>%
      randomization_village(M1 = M1) %>%
      generate_outcomes_village(delta = delta, a = a, tau = tau,
                                gamma = gamma, sigma = sigma) %>%
      select_village_focals()
    p_val_village(B = B, selected = selected)$p
  })
}

