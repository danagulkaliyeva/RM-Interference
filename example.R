library(tidyverse)

set.seed(100)

### Example
N <- 1000
K <- 200
Kj <- 100

data <- randomization1(N, K, Kj)
head(data)

#Calculating p_values without interference
data1 <- data %>% 
  generate_outcomes() %>%
  select_focalunits()

test_spillover(data1$Wj, data1$y)
p_val(100, data1)$p

#Calculating p_values with interference
data2 <- data %>% 
  generate_outcomes(interference = TRUE) %>%
  select_focalunits()
head(data2) 

test_spillover(data2$Wj, data2$y)
p_val(100, data2)$p

