assign_villages <- function(df, households_per_village = 4) {

  households <- sample(unique(df$j))
  K <- length(households)

  stopifnot(K %% households_per_village == 0)

  village_ids <- rep(
    seq_len(K / households_per_village),
    each = households_per_village
  )

  df$village <- village_ids[match(df$j, households)]

  df
}

generate_outcomes_village <- function(df, a = 0, tau = 1,
                                      gamma = -0.5, delta = -0.5) {

  df$u <- rnorm(nrow(df))

  treated_household <- ave(df$Zi, df$j, FUN = sum)
  treated_village <- ave(df$Zi, df$village, FUN = sum)

  # Treated individuals in own household, excluding oneself
  df$S <- treated_household - df$Zi

  # Treated individuals in other households of same village
  df$V <- treated_village - treated_household

  df$y <- a + tau * df$Zi +
    gamma * df$S +
    delta * df$V + df$u

  df
}

library(tidyverse)

set.seed(100)

N <- 1000
K <- 200
Kj <- 100

data_village <- randomization1(N, K, Kj) %>%
  assign_villages(households_per_village = 4) %>%
  generate_outcomes_village(delta = -0.5)

head(data_village)

selected <- data_village %>%
  filter(Zi == 0, Wj == 0, V %in% c(0, 1)) %>%
  select_focalunits()

# Number of focal units in each exposure group
table(selected$V)

# Observed difference in means
test_spillover(selected$V, selected$y)






randomization_village <- function(N, K, V, V_treated) {

  # Ensure at least two individuals per household
  # and equal numbers of households per village
  stopifnot(N >= 2*K, K %% V == 0, V_treated <= V)

  # Assign individuals to households
  j <- c(rep(1:K, each = 2),
         sample(1:K, N - 2*K, replace = TRUE))

  df <- data.frame(i = 1:N, j = sample(j))

  # Assign households randomly to villages
  village_assignment <- sample(rep(1:V, each = K/V))
  df$village <- village_assignment[df$j]

  # Stage 1: Select treated villages
  treated_villages <- sample(1:V, V_treated, replace = FALSE)

  df$Vv <- as.integer(df$village %in% treated_villages)

  # Stage 2: Select one household per treated village
  treated_households <- sapply(treated_villages, function(v) {
    sample(which(village_assignment == v), 1)
  })

  df$Wj <- as.integer(df$j %in% treated_households)

  # Stage 3: Select one individual per treated household
  df$Zi <- 0

  for (h in treated_households) {
    individuals <- which(df$j == h)
    treated_individual <- sample(individuals, 1)
    df$Zi[treated_individual] <- 1
  }

  # Household size
  df$nj <- ave(df$i, df$j, FUN = length)

  # Exposure to treatment in another household of the village
  df$Ev <- as.integer(df$Vv == 1 & df$Wj == 0)

  df
}

set.seed(100)

N <- 1000
K <- 200
V <- 50
V_treated <- 25

data <- randomization_village(N, K, V, V_treated)

data %>%
  summarise(
    treated_villages = n_distinct(village[Vv == 1]),
    treated_households = n_distinct(j[Wj == 1]),
    treated_individuals = sum(Zi)
  )

select_village_focals <- function(df) {
  df %>%
    filter(Wj == 0) %>%

    # One random individual per untreated household
    group_by(village, j) %>%
    slice_sample(n = 1) %>%
    ungroup() %>%

    # One random untreated household per village
    group_by(village) %>%
    slice_sample(n = 1) %>%
    ungroup() %>%
    arrange(village)
}

p_val_village <- function(B, selected) {

  e <- selected$Ev
  y <- selected$y

  t0 <- test_spillover(e, y)

  # Permute village-level exposures
  t_b <- replicate(B, {
    eb <- sample(e)
    test_spillover(eb, y)
  })

  p <- (1 + sum(t_b >= t0)) / (B + 1)

  list(t0 = t0, t_b = t_b, p = p)
}

set.seed(100)

N <- 1000
K <- 200
V <- 50
V_treated <- 20

# Generate assignments
data <- randomization_village(N, K, V, V_treated)

# Under H0: no between-household spillovers
data_H0 <- generate_outcomes_village(data, delta = 0)

focals_H0 <- select_village_focals(data_H0)

p_val_village(1000, focals_H0)$p

# Under H1: between-household spillovers
data_H1 <- generate_outcomes_village(data, delta = -0.5)

focals_H1 <- select_village_focals(data_H1)

p_val_village(1000, focals_H1)$p

table(focals_H0$Ev)

all(focals_H0$Zi == 0)
all(focals_H0$Wj == 0)