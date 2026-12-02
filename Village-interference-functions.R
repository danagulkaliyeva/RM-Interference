# Village-Level Interference
# Davronova D., Kaliyeva D., Taken A.

# Section 2: fixed household and village memberships
make_population <- function(N, K, M) {
  stopifnot(N == as.integer(N), K == as.integer(K), M == as.integer(M),
            M >= 2L, K >= 2L * M, N >= K)
  # n_j >= 1: every household contains at least one individual.
  j <- c(seq_len(K), sample.int(K, N - K, replace = TRUE))
  j <- j[sample.int(N)]
  # m_ell >= 2: every village contains at least two households, ell:village index.
  ell_j <- c(rep(seq_len(M), each = 2L),
             sample.int(M, K - 2L * M, replace = TRUE))
  ell_j <- ell_j[sample.int(K)]
  data.frame(i = seq_len(N), j = j, ell = ell_j[j],
             nj = tabulate(j, nbins = K)[j],
             mell = tabulate(ell_j, nbins = M)[ell_j[j]])
}

# The main simulation uses equivalent index vectors to avoid dense matrices.
membership_matrices <- function(population) {
  N <- nrow(population)
  K <- max(population$j)
  M <- max(population$ell)
  ell_j <- population$ell[match(seq_len(K), population$j)]
  Rij <- matrix(0L, nrow = N, ncol = K)
  Rij[cbind(population$i, population$j)] <- 1L
  Ljell <- matrix(0L, nrow = K, ncol = M)
  Ljell[cbind(seq_len(K), ell_j)] <- 1L
  list(Rij = Rij, Ljell = Ljell)
}

# Constructing W, V and h_i(Z) from Z.
assignment_from_Z <- function(population, Z) {
  df <- population
  N <- nrow(df)
  K <- max(df$j)
  M <- max(df$ell)
  stopifnot(length(Z) == N, all(Z %in% c(0L, 1L)))
  W <- tabulate(df$j[Z == 1L], nbins = K)
  V <- tabulate(df$ell[Z == 1L], nbins = M)
  stopifnot(all(W <= 1L), all(V <= 1L))
  df$Zi <- as.integer(Z)
  
# Individual rows contain W_[i] and V_[[i]].
  df$Wj <- W[df$j]
  df$Vell <- V[df$ell]
  # h_i(Z) = (Z_i, W_[i], V_[[i]])
  df$hi <- ifelse(df$Zi == 1L, "d",
                  ifelse(df$Wj == 1L, "c",
                         ifelse(df$Vell == 1L, "b", "a")))
  df
}

# Three-stage treatment assignment.
# Supplying the same population in repeated simulations to keep memberships fixed.
randomization1 <- function(N, K, M, M1, population = NULL) {
  stopifnot(M1 == as.integer(M1), M1 > 0L, M1 < M)
  if (is.null(population)) population <- make_population(N, K, M)
  stopifnot(nrow(population) == N,
            identical(as.integer(population$i), seq_len(N)),
            setequal(population$j, seq_len(K)),
            setequal(population$ell, seq_len(M)))
  ell_j <- population$ell[match(seq_len(K), population$j)]
  stopifnot(all(population$ell == ell_j[population$j]),
            all(tabulate(ell_j, nbins = M) >= 2L),
            all(population$nj == tabulate(population$j, nbins = K)[population$j]),
            all(population$mell == tabulate(ell_j, nbins = M)[population$ell]))
# Stage 1: Selecting exactly M1 of the M villages uniformly at random.
  treated_villages <- sample.int(M, M1, replace = FALSE)
  Z <- integer(N)
  for (ell in treated_villages) {
# Stage 2: Selecting one household uniformly in each treated village.
    households <- which(ell_j == ell)
    j <- households[sample.int(length(households), 1L)]
# Stage 3: select one individual uniformly in each treated household.
    individuals <- which(population$j == j)
    i <- individuals[sample.int(length(individuals), 1L)]
    Z[i] <- 1L
  }
  df <- assignment_from_Z(population, Z)
  stopifnot(sum(df$Zi) == M1,
            sum(!duplicated(df$j) & df$Wj == 1L) == M1,
            sum(!duplicated(df$ell) & df$Vell == 1L) == M1)
  df
}

# Section 3: Generating potential outcomes and observed outcomes.

# mu is the intercept.
# gamma is the village-level spillover in exposure b;
# delta is the household-level spillover in exposure c;
# tau is the direct-exposure effect in exposure d.
# H0^v holds when gamma = 0, even when delta and tau are nonzero.
# interference = FALSE switches off village spillover only.
generate_outcomes <- function(df, interference = FALSE, mu = 0,
                              tau = 1, gamma = -0.5, delta = -0.5,
                              u = NULL) {
  if (is.null(u)) u <- rnorm(nrow(df))
  stopifnot(length(u) == nrow(df), all(is.finite(u)))
  if (!interference) gamma <- 0
  df$u <- u
  df$Y_a <- mu + u
  df$Y_b <- df$Y_a + gamma
  df$Y_c <- df$Y_a + delta
  df$Y_d <- df$Y_a + tau
  # Y_i(Z) = mu + tau*Z_i + delta*(W_[i]-Z_i)
  #                + gamma*(V_[[i]]-W_[i]) + u_i.
  df$y <- mu + tau * df$Zi + delta * (df$Wj - df$Zi) +
    gamma * (df$Vell - df$Wj) + u
  stopifnot(isTRUE(all.equal(df$y,
    ifelse(df$hi == "a", df$Y_a, ifelse(df$hi == "b", df$Y_b,
    ifelse(df$hi == "c", df$Y_c, df$Y_d))))))
  df
}

# Selecting focal units according to f(U | Z).
select_focalunits <- function(df) {
  M <- max(df$ell)
  selected_rows <- integer(M)
  for (ell in seq_len(M)) {
    # Control village: all households are eligible.
    # Treated village: only untreated households (W_j = 0) are eligible.
    eligible <- which(df$ell == ell & df$Wj == 0L)
    households <- unique(df$j[eligible])
    j <- households[sample.int(length(households), 1L)]
    individuals <- eligible[df$j[eligible] == j]
    selected_rows[ell] <- individuals[sample.int(length(individuals), 1L)]
  }
  selected <- df[selected_rows, , drop = FALSE]
  # Section 7: H_ell(Z) = 0 for a; 1 for b, and H(Z) = V(Z).
  selected$H <- as.integer(selected$hi == "b")
  stopifnot(nrow(selected) == M, all(selected$ell == seq_len(M)),
            all(selected$Zi == 0L), all(selected$Wj == 0L),
            all(selected$hi %in% c("a", "b")),
            all(selected$H == selected$Vell))
  rownames(selected) <- NULL
  selected
}

# Equation 1: T(H | Y, C).
test_spillover <- function(H, y) {
  stopifnot(length(H) == length(y), all(H %in% c(0L, 1L)),
            any(H == 0L), any(H == 1L), all(is.finite(y)))
  abs(mean(y[H == 0L]) - mean(y[H == 1L]))
}

# Conditional randomization test.
# Hold U and observed focal outcomes fixed; only permute H = V.
# exact = TRUE enumerates all choose(M,M1) assignments for small M.
p_val <- function(B = 1000, selected, exact = FALSE) {
  selected <- selected[order(selected$ell), , drop = FALSE]
  H <- selected$H
  y <- selected$y
  M <- length(H)
  M1 <- sum(H)
  stopifnot(all(selected$ell == seq_len(M)),
            all(selected$Wj == 0L), all(selected$hi %in% c("a", "b")),
            all(H == selected$Vell), all(H == as.integer(selected$hi == "b")),
            M1 > 0L, M1 < M)
  t0 <- test_spillover(H, y)
  T_for_v <- function(treated_villages) {
    v <- integer(M)
    v[treated_villages] <- 1L
    test_spillover(v, y)
  }
  if (exact) {
    if (choose(M, M1) > 1e5) stop("Too many permutations; use exact = FALSE.")
    t_b <- combn(M, M1, FUN = T_for_v)
    p <- mean(t_b >= t0)
  } else {
    stopifnot(B >= 1L, B == as.integer(B))
    t_b <- replicate(B, T_for_v(sample.int(M, M1, replace = FALSE)))
    # Include the observed assignment for a valid Monte Carlo p-value.
    p <- (1 + sum(t_b >= t0)) / (B + 1)
  }
  list(t0 = t0, t_b = t_b, p = p, M = M, M1 = M1,
       U = selected$i, H = H, exact = exact)
}

# Equation 2: f(U | Z), including zero off its support.
f_U_given_Z <- function(df, U) {
  M <- max(df$ell)
  rows <- match(U, df$i)
  if (length(U) != M || anyNA(rows) || anyDuplicated(U)) return(0)
  focal <- df[rows, , drop = FALSE]
  if (!setequal(focal$ell, seq_len(M)) || any(focal$Wj != 0L)) return(0)
  prod(1 / ((focal$mell - focal$Vell) * focal$nj))
}

# Equation 4: Pr(Z = z | V = v) for a permissible z.
pr_Z_given_V <- function(df) {
  treated <- df[df$Zi == 1L, , drop = FALSE]
  prod(1 / (treated$mell * treated$nj))
}

# Enumerating all unit assignments for a fixed focal set U,
# including assignments incompatible with U (which have f(U|Z) = 0).

check_uniformity <- function(population, U, M1, max_assignments = 1e5) {
  M <- max(population$ell)
  stopifnot(M1 > 0L, M1 < M, length(U) == M, !anyDuplicated(U),
            all(U %in% population$i),
            setequal(population$ell[match(U, population$i)], seq_len(M)))
  if (choose(M, M1) > max_assignments) stop("Use a smaller population.")
  treated_sets <- combn(M, M1, simplify = FALSE)
  focal <- population[match(U, population$i), , drop = FALSE]
  constant <- prod(1 / (focal$mell * focal$nj))
  out <- lapply(treated_sets, function(treated_villages) {
    v <- integer(M)
    v[treated_villages] <- 1L
    candidates <- lapply(treated_villages, function(ell) which(population$ell == ell))
    if (prod(lengths(candidates)) > max_assignments) stop("Use a smaller population.")
    assignments <- do.call(expand.grid, c(candidates, list(KEEP.OUT.ATTRS = FALSE)))
    f_times_pr <- numeric(nrow(assignments))
    pr <- numeric(nrow(assignments))
    for (r in seq_len(nrow(assignments))) {
      z <- integer(nrow(population))
      z[as.integer(unlist(assignments[r, , drop = FALSE], use.names = FALSE))] <- 1L
      df <- assignment_from_Z(population, z)
      pr[r] <- pr_Z_given_V(df)
      f_times_pr[r] <- f_U_given_Z(df, U) * pr[r]
    }
    data.frame(v = paste(v, collapse = ""),
               n_assignments = nrow(assignments), sum_pr_Z_given_V = sum(pr),
               sum_f_times_pr = sum(f_times_pr), theoretical_constant = constant)
  })
  out <- do.call(rbind, out)
  out$pr_V_given_C <- out$sum_f_times_pr / sum(out$sum_f_times_pr)
  out$theoretical_pr <- 1 / choose(M, M1)
  stopifnot(isTRUE(all.equal(out$sum_pr_Z_given_V, rep(1, nrow(out)))),
            isTRUE(all.equal(out$sum_f_times_pr, out$theoretical_constant)),
            isTRUE(all.equal(out$pr_V_given_C, out$theoretical_pr)))
  out
}

# Repeated randomization: empirical size and power of H0^v.
# R is the number of simulation replications (Rij is the membership matrix).
# Memberships are fixed across repetitions. If u is supplied, so are all 
# potential outcomes for a given gamma; otherwise u is drawn once per call.
simulate_p <- function(interference, gamma = -0.5, R = 100, B = 1000,
                       N = 1000, K = 200, M = 100, M1 = 50,
                       population = NULL, u = NULL, mu = 0,
                       tau = 1, delta = -0.5, exact = FALSE) {
  stopifnot(R >= 1L, R == as.integer(R))
  if (is.null(population)) population <- make_population(N, K, M)
  if (is.null(u)) u <- rnorm(N)
  replicate(R, {
    data <- randomization1(N, K, M, M1, population)
    data <- generate_outcomes(data, interference, mu, tau, gamma, delta, u)
    selected <- select_focalunits(data)
    p_val(B, selected, exact = exact)$p
  })
}
