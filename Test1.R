generate_data = function(n=30, beta0=1, beta1=1){
u<-rnorm(n)
w<-rbinom(n, size=1, prob=0.5)
y<-beta0+beta1*w+u
list(w=w,y=y)}

test<-function(y, w){abs(sum(y[w==1])/sum(w==1)-sum(y[w==0])/sum(w==0))}

p_val<- function(B, w, y){t0<-test(data$y, data$w)
w1<-replicate(B, rbinom(n=length(w), size=1, prob=0.5))
while(any(colSums(w1 == w) == nrow(w1))){w1<-replicate(B, rbinom(n=length(w), size=1, prob=0.5))}
t_b<-apply(w1, 2, test, y=y)
p<-1/(1+B)*(1+sum(t_b>=t0))
list(t0=t0, w_b=w1, t_b=t_b, p=p)}
p_val(100, data$w, data$y)

