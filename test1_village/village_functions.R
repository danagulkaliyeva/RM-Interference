# Village-level extension of Basse, Feller & Toulis (2019)
# Requires dplyr (included in tidyverse).

# Generate a population once, BEFORE treatment is randomized.
# Each household has at least 2 individuals; each village has at least 2 households.
generate_population_village <- function(N, K, M) {
  stopifnot(N >= 2*K, K >= 2*M, M >= 2)

  # Unit-to-household membership
  j <- c(rep(seq_len(K), each = 2),
         sample(seq_len(K), size = N - 2*K, replace = TRUE))
  j <- sample(j)

  # Household-to-village membership
  m <- tabulate(c(
  rep(seq_len(M), each = 2),
  sample(seq_len(M), K - 2*M, replace = TRUE)
  ), nbins = M)

  village_of_household <- sample(rep(seq_len(M), times = m))

  # Dataset
  df <- tibble::tibble(
    i = seq_len(N),
    j = j,
    l = village_of_household[j]
  )
}

# Three-stage randomization:
#   (1) exactly M1 treated villages;
#   (2) exactly one treated household in each treated village;
#   (3) exactly one treated individual in each treated household.
randomization_village <- function(df, M1 = NULL) {

  # Stage (1): Select M1 treated villages
  villages <- sort(unique(df$l))
  M <- length(villages)

  ## If M1 is not given, then treat (at most) half of M
  if (is.null(M1)) M1 <- M %/% 2

  stopifnot(M1 >= 1, M1 < M, M1 == as.integer(M1))

  treated_villages <- sample(villages, size = M1, replace = FALSE)
  df$Vl <- as.integer(df$l %in% treated_villages)

  # Stage (2): Select one treated household per treated village
  treated_households <- vapply(treated_villages, function(v) {
    sample(unique(df$j[df$l == v]), size = 1)
  }, integer(1))

  df$Wj <- as.integer(df$j %in% treated_households)

  # Stage (3): Select one treated unit per treated household
  treated_individuals <- vapply(treated_households, function(h) {
    sample(unique(df$i[df$j == h]), size = 1)
  }, integer(1))

  df$Zi <- as.integer(df$i %in% treated_individuals)

  # Exposure indicators
  # 
  # Under this design, Vl and Wj are binary, with Wj <= Vl.
  df$Ev <- df$Vl - df$Wj
  df$Ej <- df$Vl + df$Wj

  # The dataset with the randomization results
  df
}

# Potential-outcome DGP consistent with h_i(Z) = (Zi, Wj, Vl):
# Y_i(Z) = a + tau*Zi + gamma*(Wj-Zi) + delta*(Vl-Wj) + u_i.
# The null a=(0,0,0) vs b=(0,0,1) corresponds to delta=0.
# The null b=(0,0,1) vs c=(0,1,1) corresponds to gamma=delta.
# gamma may be nonzero under this null.
generate_outcomes_village <- function(df, delta = 0,
                                      a = 0, tau = 1, gamma = 0,
                                      sigma = 1) {
  
  df$treated_neighbor <- df$Wj - df$Zi  # treated household members other than self

  if (!"u" %in% names(df)) {
    df$u <- rnorm(nrow(df), mean = 0, sd = sigma)
  }
    
  df$y <- a + tau*df$Zi + gamma*df$treated_neighbor + delta*df$Ev + df$u
  df
}

# Focal unit selection

# For village-level spillover testing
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
    dplyr::group_by(l) %>%
    dplyr::slice_sample(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(l)

  stopifnot(nrow(selected) == dplyr::n_distinct(df$l),
            all(selected$Zi == 0), all(selected$Wj == 0),
            all(selected$Ev == selected$Vl))
  selected$i
}

# For household-level spiilover testing
# Conditioning mechanism: Restrict to treated villages (Vl == 1).
# Then choose one untreated individual uniformly in each household.
select_household_focals <- function(df) {
  eligible <- df %>% dplyr::filter(Vl == 1, Zi == 0)
  
  selected <- eligible %>%
    dplyr::group_by(j) %>%
    dplyr::slice_sample(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(j)
  
  stopifnot(all(selected$Zi == 0), all(selected$Vl == 1))
  selected$i
}

# For joint spillover testing
# Conditioning mechanism: within each household choose an untreated unit.
select_joint_focals <- function(df) {
  eligible <- df %>% dplyr::filter(Zi == 0)
  
  selected <- eligible %>%
    dplyr::group_by(j) %>%
    dplyr::slice_sample(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(j)
  
  stopifnot(all(selected$Zi == 0))
  selected$i
}

# Generate alternative treatment assignments conditional on
# the selected focal set U.
# Restrictions differ depending on the null hypothesis.
#C, i.e. (U,Z) are held fixed. 
# Generate alternative treatment assignments conditional on
# the selected focal set U.
# Restrictions differ depending on the null hypothesis. 
# That is why below we have three functions.

# For village effect null, we select the treated villages as usual.
# But, households of focal units should remain untreated.
# Therefore, below we remove them from sample(, 1) function.
draw_assignment_village_test <- function(initial, U, M1) {
  
  df <- initial[, 1:4]
  
  villages <- sort(unique(df$l))
  focal <- df[match(U, df$i), ]
  
  stopifnot(nrow(focal) == length(villages),
    !anyDuplicated(focal$l),
    all(sort(focal$l) == sort(villages)))
  
  focal_hh <- setNames(focal$j, focal$l)
  
  treated_villages <- sample(villages, M1, replace = FALSE)
  
  df$Vl <- as.integer(df$l %in% treated_villages)
  df$Wj <- 0L
  df$Zi <- 0L
  
  for (v in treated_villages) {
    
    eligible_hh <- setdiff(unique(df$j[df$l == v]), focal_hh[as.character(v)])
    
    treated_hh <- eligible_hh[sample.int(length(eligible_hh), 1)]
    
    df$Wj[df$j == treated_hh] <- 1L
    
    treated_i <- sample(which(df$j == treated_hh), 1)
    
    df$Zi[df$i == treated_i] <- 1L
  }
  
  df$Ev <- df$Vl - df$Wj
  df$Ej <- df$Vl + df$Wj
  
  df
}

#We do not choose treated villages. Because all focal units should have that their Vl==1.
#In a treated village, we choose a household. Then, we choose a person in that household, removing
#focal units beforehand.
draw_assignment_household_test <- function(initial, U, M1) {
  
  df <- initial[,1:5]
  
  treated_villages <-sort(unique(df$l[df$Vl==1]))
  
  focal <- df[match(U, df$i), ]
  
  focal_i <- setNames(focal$i, focal$j)
  
  df$Wj <- 0L
  df$Zi <- 0L
  
  for (v in treated_villages) {
    
    hh <- unique(df$j[df$l==v])
    
    treated_hh <- sample(hh, 1)
    
    df$Wj[df$j == treated_hh] <- 1L
    
    eligible_i <- setdiff(unique(df$i[df$j == treated_hh]), focal_i[as.character(treated_hh)])
    
    treated_i <- eligible_i[sample.int(length(eligible_i), 1)]
    
    df$Zi[df$i == treated_i] <- 1L
  }
  
  df$Ev <- df$Vl - df$Wj
  df$Ej <- df$Vl + df$Wj
  
  df
}

#We choose the treated village. Then in that village we choose a household to be treated. 
#No change until there. Afterwards, when we choose individuals, we simply remove focal units.
draw_assignment_joint_test <- function(initial, U, M1) {
  
  df <- initial[,1:4]
  
  villages <- sort(unique(df$l))
  
  treated_villages <- sample(villages, M1, replace = FALSE)
  
  hh <-sort(unique(df$j))
  
  focal <- df[match(U, df$i), ]
  
  focal_i <- setNames(focal$i, focal$j)
  
  df$Vl <- as.integer(df$l %in% treated_villages)
  df$Wj <- 0L
  df$Zi <- 0L
  
  for (v in treated_villages){
    
    treated_hh <- sample(unique(df$j[df$l==v]), 1)
    
    df$Wj[df$j == treated_hh] <- 1L
    
    eligible_i <- setdiff(unique(df$i[df$j == treated_hh]), focal_i[as.character(treated_hh)])
    
    treated_i <- eligible_i[sample.int(length(eligible_i), 1)]
    
    df$Zi[df$i == treated_i] <- 1L
  }
  
  df$Ev <- df$Vl - df$Wj
  df$Ej <- df$Vl + df$Wj
  
  df
}

# Absolute difference in means for the focal exposure contrast a vs b.
test_spillover2 <- function(e, y) {
  stopifnot(length(e) == length(y), all(e %in% c(0, 1)))
  if (all(e == 0) || all(e == 1)) stop("Both exposure groups must be present.")
  abs(mean(y[e == 0]) - mean(y[e == 1]))
}

# Maximum absolute difference in means for the focal exposure contrast a vs b, b vs c, a vs. c.
# Later Ej will be used for indicator the exposure. 
# 0 is for a, 1 is for b, 2 is for c.
test_spillover3 <- function(e, y) {
  stopifnot(length(e) == length(y), all(e %in% c(0, 1, 2)))
  if (!all(0:2 %in% e))
  stop("All exposure groups must be present.")
  max(abs(mean(y[e == 0]) - mean(y[e == 1])), abs(mean(y[e == 1]) - mean(y[e == 2])), abs(mean(y[e == 0]) - mean(y[e == 2])))
}

# Function for permuting the exposure for joint hypothesis. 
# First choose the village, then the household. 
sample_villhouse <- function(selected, M1) {
  
  villages <- sort(unique(selected$l))
  
  stopifnot(M1 >= 1, M1 < length(villages))
  
  # Select exactly M1 treated villages
  treated_villages <- sample(villages, M1, replace = FALSE)
  
  # Exposure 0 initially
  e <- integer(nrow(selected))
  
  for (v in treated_villages) {
    
    # All focal individuals in treated village
    idx <- which(selected$l == v)
    
    # Give them exposure 1
    e[idx] <- 1L
    
    # Select one treated household (one focal unit)
    treated_focal <- sample(idx, 1)
    
    # Give that focal individual exposure 2
    e[treated_focal] <- 2L
  }
  
  e
}

sample_household_exposures <- function(selected) {
  e <- integer(nrow(selected))  # 0 = b, 1 = c

  for (v in unique(selected$l)) {
    idx <- which(selected$l == v)
    e[idx[sample.int(length(idx), 1)]] <- 1L
  }

  e
}

# Monte Carlo conditional randomization test.
# Permuting focal village exposures is justified by the uniformity result.
# sample(e) preserves exactly M1 exposed focal units, but samples
# permutations with replacement across Monte Carlo replications.
p_val_village <- function(B, selected, test, M1 = NULL) {
  
  stopifnot(B >= 1)

  y <- selected$y
  
  if (test == "village") {
    e <- selected$Ev
    t0 <- test_spillover2(e, y)
    
    t_b <- replicate(B, {
      test_spillover2(sample(e), y)
    })
    
  } else if (test == "household") {
    
    e <- selected$treated_neighbor
    t0 <- test_spillover2(e, y)

    t_b <- replicate(B, {
      e_b <- sample_household_exposures(selected)
      test_spillover2(e_b, y)
    })
    
  } else if (test == "joint") {

    e <- selected$Ej

    t0 <- test_spillover3(e, y)
    
    t_b <- replicate(B, {e_b <- sample_villhouse(selected, M1)
      test_spillover3(e_b, y)
    })
  }
  
  p <- (1 + sum(t_b >= t0)) / (B + 1)
  
  list(t0 = t0, t_b = t_b, p = p)
}

# Repeat independent treatment assignments, outcomes and focal selections
# while keeping household/village membership fixed (as in the theoretical design) and focal units.
simulate_p_village <- function(initial, U, R = 100, B = 1000, M1 = 10, delta = 0, gamma = 0, tau = 1, a = 0, sigma = 1, test) {
  test <- match.arg(test, c("village", "household", "joint"))

  p_values <- numeric(R)
  
  for (r in seq_len(R)) {
    if(test=="village"){
    # Assignment conditional on the fixed focal set
    newdraw <- draw_assignment_village_test(initial, U, M1)
    
    # Generate outcomes
    newdraw <- generate_outcomes_village(newdraw, delta = delta, gamma = gamma, tau = tau, a = a, sigma = sigma)
    
    selected_r <- newdraw[match(U, newdraw$i), ]
    
    p_values[r] <- p_val_village(B = B, selected = selected_r, test = "village")$p
    }
    
    if(test=="household"){
      # Assignment conditional on the fixed focal set
      newdraw <- draw_assignment_household_test(initial, U, M1)
      
      # Generate outcomes
      newdraw <- generate_outcomes_village(newdraw, delta = delta, gamma = gamma, tau = tau, a = a, sigma = sigma)
      
      selected_r <- newdraw[match(U, newdraw$i), ]
      
      p_values[r] <- p_val_village(B = B, selected = selected_r, test = "household")$p
    }
    if (test == "joint") {
      
      newdraw <- draw_assignment_joint_test(initial, U, M1)
      
      newdraw <- generate_outcomes_village(newdraw,delta = delta,gamma = gamma,tau = tau,a = a, sigma = sigma)
      
      selected_r <- newdraw[match(U, newdraw$i), ]
      
      p_values[r] <- p_val_village(B = B,selected = selected_r, test = "joint",M1 = M1)$p
    }}
  
  p_values
}

    
