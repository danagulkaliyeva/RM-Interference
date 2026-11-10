#DGP under H0(no causal relationship)
data_H1f = function(n=30, beta0=0, beta1=1){
u<-rnorm(n)
w<-rbinom(n, size=1, prob=0.5)
y<-beta0+beta1*w+u
data.frame(w=w,y=y)}

#DGP under H1(with causal relationship)
data_H0f <-function(n=30){w<-rbinom(n, size=1, prob=0.5)
y<-rnorm(n)
data.frame(w=w,y=y)}

#Function for calculating test-statistic
##|Average of y's conditional on w=1 minus average of y's conditional on w=0|, p.49
test<-function(y, w){abs(sum(y[w==1])/sum(w==1)-sum(y[w==0])/sum(w==0))}

#Function that returns a list of test-statistic for original data, permutated w's,
#new test-statistic for each permuation, and the p-value.
#line 23 makes sure that the original data is not in the permutation
#p-value is calculayed by 11.6, p.49
p_val<- function(B, w, y){t0<-test(y, w)
w1<-replicate(B, rbinom(n=length(w), size=1, prob=0.5))
while(any(colSums(w1 == w) == nrow(w1))){w1<-replicate(B, rbinom(n=length(w), size=1, prob=0.5))}
t_b<-apply(w1, 2, test, y=y)
p<-1/(1+B)*(1+sum(t_b>=t0))
list(t0=t0, w_b=w1, t_b=t_b, p=p)}

#Simulating 100 times the permutations of size B=10000 under H0
data_H0<-data_H0f()
p_H0<-p_val(10000, data_H0$w, data_H0$y)
p_H0$p
p_valsH0<-replicate(100, p_val(10000, data_H0$w, data_H0$y)$p)
#Checking how many times out of 100 we reject H0
sum(p_valsH0<0.05)

#Simulating 100 times the permutations of size B=10000 under H1
data_H1<-data_H1f(n=30, beta1=1)
p_H1<-p_val(10000, data_H1$w, data_H1$y)
p_H1$p<0.05
p_valsH1<-replicate(100, p_val(10000, data_H1$w, data_H1$y)$p)
#Checking how many times out of 100 we reject H0
sum(p_valsH1<0.05)

