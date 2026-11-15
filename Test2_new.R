#Treatment assignment 
randomization1 <- function(N, K, Kj) {
  
  # Assign individuals to K households
  # Ensure that every household has at least one individual
  j <- c(rep(1:K, each = 2), sample(1:K, N - 2*K, replace = TRUE))
  
  j <- sample(j)
  
  df <- data.frame(
    i = 1:N,
    j = j
  )
  
  # Stage 1: Randomly select Kj households for treatment
  treated_households <- sample(1:K, size = Kj, replace = FALSE)
  
  df$Kj <- as.integer(df$j %in% treated_households)
  
  # Stage 2: Randomly select one individual in each treated household
  df$Zi <- 0
  
  for (h in treated_households) {
    individuals <- which(df$j == h)
    treated_individual <- sample(individuals, size = 1)
    df$Zi[treated_individual] <- 1
  }
  
  # Household-level treatment indicator
  df$Wj <- as.integer(ave(df$Zi, df$j, FUN = max) > 0)
  
  # Household size
  df$nj <- ave(df$i, df$j, FUN = length)
  
  df
}

# Example
N <- 1000
K <- 200
Kj <- 100

data <- randomization1(N, K, Kj)


#Generating outcomes for H0:
gen_uy<-function(df, a){df$u=rnorm(nrow(df))
df$y=a+df$u
df}

#Generating outcomes under interference:
gen_uyint<-function(df, a, b){df$u=rnorm(nrow(df))
sumb=ave(a, b, FUN=sum)
df$y=a-0.5*sumb+df$u
df}

#Creating a new df without individuals not of our interest (i.e. if Zi==1)
notreated <- function(data, a){subset(data, !(a == 1 ))}

#Choosing an untreated unit at random in each household
selectuntreat <- function(data, col){do.call(rbind, lapply(split(data, col),function(x) x[sample(nrow(x), 1), ]))}

test_spillover <- function(w, y) {
  if (all(w == 0) || all(w == 1)) return(0)

  abs(mean(y[w == 0]) - mean(y[w == 1]))
}

p_val <- function(B, selected) {

  w <- selected$Wj
  y <- selected$y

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
  
#Checking if outcomes with and without interference make sense
#set.seed(100)
data1<-gen_uy(data, data$Zi)
#set.seed(100)
data2<-gen_uyint(data, data$Zi, data$j)

#Calculating p_values without interference
data<-data1
data_new<-notreated(data, data$Zi)
selected<-selectuntreat(data_new,data_new$j)
test_spillover(selected$Wj, selected$y)
p_val(1000, selected)$p

#Calculating p_values with interference
data<-data2
data_new<-notreated(data, data$Zi)
selected<-selectuntreat(data_new,data_new$j)
test_spillover(selected$Wj, selected$y)
p_val(100, selected)$p

simulate_p <- function(interference, R = 100, B = 1000) {

  replicate(R, {
    data <- randomization1(N, K, Kj)

    if (interference) {
      data <- gen_uyint(data, data$Zi, data$j)
    } else {
      data <- gen_uy(data, data$Zi)
    }

    data_new <- subset(data, Zi == 0)
    selected <- selectuntreat(data_new, data_new$j)

    p_val(B, selected)$p
  })
}

# Size
p_H0 <- simulate_p(FALSE)
mean(p_H0 <= 0.05)

# Power
p_H1 <- simulate_p(TRUE)
mean(p_H1 <= 0.05)