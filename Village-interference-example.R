# Run from the folder containing functions.R.
source("C:/Users/user/Desktop/Research Module in Econometrics and Statistics/Village-interference-functions.R")
set.seed(100)

### Example: 
N <- 1000
K <- 200
M <- 100
M1 <- 50
population <- make_population(N, K, M)
u <- rnorm(N)
data <- randomization1(N, K, M, M1, population)
head(data)
table(data$hi)

# Verifying R_ij, L_jell, [i], [[i]], W_j and V_ell.
mat <- membership_matrices(population)
Rij <- mat$Rij
Ljell <- mat$Ljell
Z <- data$Zi
W <- as.vector(crossprod(Rij, Z))
V <- as.vector(crossprod(Ljell, W))
stopifnot(all(as.vector(Rij %*% seq_len(K)) == data$j),
          all(as.vector(Rij %*% Ljell %*% seq_len(M)) == data$ell),
          all(W[data$j] == data$Wj), all(V[data$ell] == data$Vell))

# H0^v: no village-level spillover, but household spillover can exist.
data1 <- generate_outcomes(data, interference = FALSE, u = u)
U1 <- select_focalunits(data1)
stopifnot(all(data1$Y_a == data1$Y_b))
print(table(U1$hi))
print(test_spillover(U1$H, U1$y))
print(p_val(1000, U1)$p)

# H1^v: village-level spillover, gamma = -0.5.

data2 <- generate_outcomes(data, interference = TRUE, gamma = -0.5, u = u)
U2 <- data2[match(U1$i, data2$i), , drop = FALSE]
U2$H <- as.integer(U2$hi == "b")
print(head(U2))
print(test_spillover(U2$H, U2$y))
print(p_val(1000, U2)$p)

### Exact finite-population verification of uniformity.
# Deliberately unequal household and village sizes; includes singleton households.
# Village 1: households 1,2 (sizes 1,2)
# Village 2: households 3,4 (sizes 1,3)
# Village 3: households 5,6,7 (sizes 2,1,1)
j <- rep(1:7, times = c(1, 2, 1, 3, 2, 1, 1))
ell_j <- c(1L, 1L, 2L, 2L, 3L, 3L, 3L)
small_population <- data.frame(i = seq_along(j), j = j, ell = ell_j[j],
                               nj = tabulate(j, 7)[j],
                               mell = tabulate(ell_j, 3)[ell_j[j]])
# Fix a focal individual in each village (U = {1,4,8}).
# The sum in Section 8 should equal 1/24 for every v, and the
# conditional probability of each v should be 1/3 when M1 = 1.
print(check_uniformity(small_population, U = c(1, 4, 8), M1 = 1))
# With two treated villages the same constant and probability hold.
print(check_uniformity(small_population, U = c(1, 4, 8), M1 = 2))

# Exact randomization test on a larger small example (choose(8,4) = 70).
small_population2 <- make_population(N = 40, K = 20, M = 8)
small_data <- randomization1(40, 20, 8, 4, small_population2)
small_data <- generate_outcomes(small_data, interference = FALSE)
small_U <- select_focalunits(small_data)
exact_test <- p_val(selected = small_U, exact = TRUE)
print(exact_test$p)
stopifnot(length(exact_test$t_b) == choose(8, 4))
