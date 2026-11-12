#Treatment assignment 
randomization1 <- function(N,K){
  i=(1:N)
  df<-data.frame(i=(1:N), j=replicate(N, sample(1:K, size = 1)))
  df$Zi<-rbinom(N, size=1, prob=0.5)
  df$Wj<-as.integer(ave(df$Zi,df$j)>0)
  df$nj <- ave(df$i, df$j, FUN = length)
  df
}

#Generating outcomes for H1:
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

  # Conditional exposure probabilities
  p_j <- 1 - 1 / (2^selected$nj - 1)

  t0 <- test_spillover(w, y)

  # Draw from conditional randomization distribution
  t_b <- replicate(B, {
    wb <- rbinom(length(w), size = 1, prob = p_j)
    test_spillover(wb, y)
  })

  p <- (1 + sum(t_b >= t0)) / (B + 1)

  list(t0 = t0, t_b = t_b, p = p)
}
  

#Generating individuals and households
N<-1000
K<-200
data<-randomization1(N,K)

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
p_H1<-p_val(1000, selected$Wj, selected$y)
p_valsH1<-replicate(100, p_val(1000, selected$Wj, selected$y)$p)
mean(p_valsH1<0.05)

#Calculating p_values without interference
data<-data2
data_new<-notreated(data, data$Zi)
selected<-selectuntreat(data_new,data_new$j)
test_spillover(selected$Wj, selected$y)
p_H1<-p_val(100, selected$Wj, selected$y)
p_valsnotH1<-replicate(100, p_val(1000, selected$Wj, selected$y)$p)
mean(p_valsnotH1<0.05)


simulate_p <- function(interference, R = 100, B = 1000) {

  replicate(R, {
    data <- randomization1(1000, 200)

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