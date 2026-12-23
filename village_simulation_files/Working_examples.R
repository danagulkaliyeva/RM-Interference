#Example1

M1=1
data<-data.frame(i=1:15, 
                 j=c(rep(1,3), rep(2:7, each=2)), 
                 l=c(rep(1,7), rep(2:3, each=4)), 
                 Zi=c(1, rep(0,14)), 
                 Wj=c(rep(1,3), rep(0, 12)), 
                 Vl=c(rep(1,7), rep(0,8)), 
                 y=c(c(0,2,1,1,2,0,0,2), rep(0,7)))
data$Ev <- data$Vl - data$Wj

stopifnot(
  n_distinct(data$l[data$Vl == 1]) == M1,
  n_distinct(data$j[data$Wj == 1]) == M1,
  sum(data$Zi) == M1
)

focal<-data[c(4,9,12), ]

set.seed(100)
distr<-p_val_village(B = 10000, selected = focal)$t_b
unique(distr)
h<-hist(distr, freq=FALSE)
unique(diff(h$breaks))[1]*h$density
