#Treatment assignment 
randomization1<-function(N,K){
i=(1:N)
df<-data.frame(i=(1:N), j=replicate(N, sample(1:K, size = 1)))
df$Zi<-rbinom(N, size=1, prob=0.5)
df$Wj<-as.integer(ave(df$Zi,df$j)==1)
df}
N<-5
K<-2
data<-randomization1(N,K)

#Creating a new df without individuals not of our interest (i.e. if Zi==1 & Wj==1)
data_new <- subset(data, !(Zi == 1 & Wj == 1))

#Choosing an untreated unit at random in each household
selected <- do.call(rbind, lapply(split(data_new, data_new$j),function(x) x[sample(nrow(x), 1), ]))

#Function for computing test-statistic
test_spillover<-function(w, y){sum(y[w==1])/sum(w==1)-sum(y[w==0])/sum(w==0)}

#Generating outcomes
selected$u=rnorm(nrow(selected))
selected$y=selected$Zi+selected$u

#Computing test statistic
test_spillover(selected$Wj, selected$y)

