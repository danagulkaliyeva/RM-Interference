#Treatment assignment 
randomization1 <- function(N, K, Kj) {
  
  # Assign individuals to K households
  # Ensure that every household has at least two individuals
  j <- c(rep(1:K, each = 2), sample(1:K, N - 2*K, replace = TRUE))
  
  j <- sample(j)
  
  df <- data.frame(
    i = 1:N,
    j = j
  )
  
  # Stage 1: Randomly select Kj households for treatment
  treated_households <- sample(1:K, size = Kj, replace = FALSE)
  
  df$Wj <- as.integer(df$j %in% treated_households)
  
  # Stage 2: Randomly select one individual in each treated household
  df$Zi <- 0
  
  for (h in treated_households) {
    individuals <- which(df$j == h)
    treated_individual <- sample(individuals, size = 1)
    df$Zi[treated_individual] <- 1
  }
  
  # Household size
  df$nj <- ave(df$i, df$j, FUN = length)
  
  df
}

#Generating outcomes 
generate_outcomes <- function(df, interference = FALSE, a = 0, tau = 1, gamma = 0.5) {

  if (!"u" %in% names(df)) {
  df$u <- rnorm(nrow(df))
  }
  
  spillover <- ave(df$Zi, df$j, FUN = sum) - df$Zi

  if (interference) {
    df$y <- a + tau * df$Zi + gamma * spillover + df$u
  } else {
    df$y <- a + tau * df$Zi + df$u
  }

  df
}

#Choosing focal units
select_focalunits <- function(df, col = j) {
  df %>%
    # filtering out the treated units
    filter(Zi != 1) %>%
    
    # Choosing an untreated unit at random in each household
    group_by({{ col }}) %>%
    slice_sample(n = 1) %>%
    ungroup()
}

# Fixing the C
draw_assignment_conditional <- function(initial, U, Kj) {
  df <- initial

  df$Zi <- 0L

  households <- unique(df$j)
  treated <- households[sample.int(length(households), Kj)]

  df$Wj <- as.integer(df$j %in% treated)

  for (h in treated) {
    eligible <- which(df$j == h & !(df$i %in% U))

    chosen <- eligible[sample.int(length(eligible), 1)]
    df$Zi[chosen] <- 1L
  }

  df
}

# Calculating the test statistic
test_spillover <- function(w, y) {
  if (all(w == 0) || all(w == 1)) return(0)

  mean(y[w == 1]) - mean(y[w == 0])
}

# Calculating the p-value
p_val <- function(B, selected) {

  w <- selected$Wj
  y <- selected$y

  K <- length(w) 
  Kj <- sum(w)

  t0 <- test_spillover(w, y)

  # Draw from conditional randomization distribution
  t_b <- replicate(B, {
    
    # Exactly Kj treated households
    wb <- integer(K)
    
    treated <- sample(seq_len(K), size = Kj, replace = FALSE)
    
    wb[treated] <- 1
    
    test_spillover(wb, y)
  })
  
  p <- (1 + sum(t_b >= t0)) / (B + 1)

  list(t0 = t0, t_b = t_b, p = p)
}

#Simulation
simulate_p <- function(initial, U, interference,
                       gamma = 0.5, R = 100, B = 1000) {

  Kj <- length(unique(initial$j[initial$Wj == 1]))

  replicate(R, {
    df <- draw_assignment_conditional(initial, U, Kj)

    df <- generate_outcomes(
      df,
      interference = interference,
      gamma = gamma
    )

    selected <- df[df$i %in% U, ]

    p_val(B, selected)$p
  })
}
