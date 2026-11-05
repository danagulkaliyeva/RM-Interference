generate_data = function(n=10, beta0=1, beta1=1){
u<-rnorm(n)
w<-rbinom(n, size=1, prob=0.3)
y<-beta0+beta1*w+u
list(w=w,y=y)}
test<-function(y, w){abs(sum(y[w==1])/sum(w==1)-sum(y[w==0])/sum(w==0))}
p_val(B){
w1<-replicate(B, )
p<-1/(1+B)(1+sum())
list(T=T, p=p)}
test(data$y, data$w)

