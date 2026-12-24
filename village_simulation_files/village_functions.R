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
    village = village_of_household[j]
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
  villages <- sort(unique(df$village))
  M <- length(villages)
  stopifnot(M1 >= 1, M1 < M)

  treated_villages <- sample(villages, size = M1, replace = FALSE)
  df$Vv <- as.integer(df$village %in% treated_villages)

  treated_households <- vapply(treated_villages, function(v) {
    sample(unique(df$j[df$village == v]), size = 1)
  }, integer(1))
  df$Wj <- as.integer(df$j %in% treated_households)

  df$Zi <- 0L
  for (h in treated_households) {
    treated_i <- sample(which(df$j == h), size = 1)
    df$Zi[treated_i] <- 1L
  }

  # 1 if another household in the individual's village is treated.
  # Under this design, Vv and Wj are binary, with Wj <= Vv.
  df$Ev <- df$Vv - df$Wj
  df
}

# Potential-outcome DGP consistent with h_i(Z) = (Zi, Wj, Vv):
# Y_i(Z) = a + tau*Zi + gamma*(Wj-Zi) + delta*(Vv-Wj) + u_i.
# The null a=(0,0,0) vs b=(0,0,1) corresponds to delta=0.
# gamma may be nonzero under this null.
generate_outcomes_village <- function(df, delta = 0,
                                      a = 0, tau = 1, gamma = -0.5,
                                      sigma = 1) {
  df$u <- rnorm(nrow(df), mean = 0, sd = sigma)
  df$S <- df$Wj - df$Zi  # treated household members other than self
  df$Ev <- df$Vv - df$Wj # treated individuals in other village households

  df$y <- a + tau*df$Zi + gamma*df$S + delta*df$Ev + df$u
  df
}

# Conditioning mechanism: within EACH village first choose one UNTREATED
# household uniformly, then choose one individual uniformly in that household.
select_village_focals <- function(df) {
  eligible <- df %>% dplyr::filter(Wj == 0)

  focal_households <- eligible %>%
    dplyr::distinct(village, j) %>%
    dplyr::group_by(village) %>%
    dplyr::slice_sample(n = 1) %>%
    dplyr::ungroup()

  selected <- eligible %>%
    dplyr::semi_join(focal_households, by = c("village", "j")) %>%
    dplyr::group_by(village) %>%
    dplyr::slice_sample(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(village)

  stopifnot(nrow(selected) == dplyr::n_distinct(df$village),
            all(selected$Zi == 0), all(selected$Wj == 0),
            all(selected$Ev == selected$Vv))
  selected
}

# Absolute difference in means for the focal exposure contrast a vs b.
test_spillover2 <- function(e, y) {
  stopifnot(length(e) == length(y), all(e %in% c(0, 1)))
  if (all(e == 0) || all(e == 1)) stop("Both exposure groups must be present.")
  abs(mean(y[e == 0]) - mean(y[e == 1]))
}

test_spillover3 <- function(e, y) {
  stopifnot(length(e) == length(y), all(e %in% c(0, 1, 2)))
  if (none(e, \(x) x==0) || none(e, \(x) x==1) || none(e, \(x) x==2)) stop("All exposure groups must be present.")
  max(abs(mean(y[e == 0]) - mean(y[e == 1])), abs(mean(y[e == 1]) - mean(y[e == 2])), abs(mean(y[e == 0]) - mean(y[e == 2])))
}

sample_villhouse<-function(selected){
wj<-numeric(length(selected$y))
vl<-numeric(length(selected$y))
t_v<-sample(unique(selected$l), 1)
t_j<-sample(unique(selected[selected$l==t_v,]$j), 1)
wj[t_j]<-1
vl[which(selected$l==t_v)]<-1
e1<-wj+vl
return(e1)}
# Monte Carlo conditional randomization test.
# Permuting focal village exposures is justified by the uniformity result.
# sample(e) preserves exactly M1 exposed focal units, but samples
# permutations with replacement across Monte Carlo replications.
p_val_village <- function(B, selected, joint=FALSE) {
  stopifnot(B >= 1, !anyDuplicated(selected$village))
  y <- selected$y
  
  if(joint==FALSE){
  e <- selected$Ev
  t0 <- test_spillover2(e, y)
  t_b <- replicate(B, test_spillover2(sample(e), y))}
  
  if(joint==TRUE){
    e<-selected$Ej
    t0 <- test_spillover3(e, y)
    t_b <- replicate(B, test_spillover3(sample_villhouse(selected), y))}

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
