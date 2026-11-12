#DGP under H0(no causal relationship)
data_H1f = function(n=30, beta0=0, beta1=1){
  u <- rnorm(n)
  w <- rbinom(n, size=1, prob=0.5)
  y <- beta0 + beta1*w + u
  data.frame(w=w,y=y)
}

#DGP under H1(with causal relationship)
data_H0f <- function(n=30){
  w <- rbinom(n, size=1, prob=0.5)
  y <- rnorm(n)
  data.frame(w=w,y=y)
}

#Function for calculating test-statistic
##|Average of y's conditional on w=1 minus average of y's conditional on w=0|, p.49, eq 11.4
test <- function(y, w){
  abs(sum(y[w==1])/sum(w==1)-sum(y[w==0])/sum(w==0))
}

#Function that returns a list of test-statistic for original data, permutated w's,
#new test-statistic for each permuation, and the p-value.
#line 23 makes sure that the original data is not in the permutation
#p-value is calculayed by 11.6, p.49

# This is older version:
#  p_val <- function(B, w, y){
#    t0 <- test(y, w) 

    #w1 <- replicate(B, rbinom(n=length(w), size=1, prob=0.5))
    #
    #while(any(colSums(w1 == w) == nrow(w1))){
    #  w1 <- replicate(B, rbinom(n=length(w), size=1, prob=0.5))
    #}

#    w1 <- replicate(B, sample(w))
    
    # older version: t_b <- apply(w1, 2, test, y=y)
#    t_b <- apply(w1, 2, function(wb) test(y, wb))

#    p <- (1/(1+B)) * (1 + sum(t_b >= t0))
    
#    list(t0=t0, w_b=w1, t_b=t_b, p=p)
#  }

### This is a new version that permutes without replacement
p_val <- function(B, w, y) {
  n <- length(w)
  stopifnot(n <= 30, B <= 2^n - 1)

  t0 <- test(y, w)

  # Encode the original assignment
  original <- sum(w * 2^(0:(n-1)))

  # Draw B distinct assignments, excluding original
  ids <- sample.int(2^n - 1, B, replace=FALSE) - 1
  ids <- ids + (ids >= original)

  # Convert assignments back to binary vectors
  w1 <- vapply(ids, function(id)
    as.integer(intToBits(as.integer(id)))[1:n],
    integer(n))

  # Compute test statistics
  t_b <- apply(w1, 2, function(wb) test(y, wb))

  p <- (1 + sum(t_b >= t0)) / (B + 1)

  list(t0=t0, w_b=w1, t_b=t_b, p=p)
}

#Simulating 100 times the permutations of size B=10000 under H0
data_H0 <- data_H0f()
p_H0 <- p_val(10000, data_H0$w, data_H0$y)
p_H0$p

# p_valsH0 <- replicate(100, p_val(10000, data_H0$w, data_H0$y)$p)
# New version draws a new dataset each time
p_valsH0 <- replicate(100, {
  df <- data_H0f()
  p_val(10000, df$w, df$y)$p
})

#Checking how often we reject H0
mean(p_valsH0<0.05)

#Simulating 100 times the permutations of size B=10000 under H1
data_H1 <- data_H1f(n=30, beta1=1)
p_H1 <- p_val(10000, data_H1$w, data_H1$y)
p_H1$p<0.05
#p_valsH1 <- replicate(100, p_val(10000, data_H1$w, data_H1$y)$p)
p_valsH1 <- replicate(100, {
  df <- data_H1f(n=30, beta1=1)
  p_val(10000, df$w, df$y)$p
})

#Checking how often we reject H0
mean(p_valsH1<0.05)


