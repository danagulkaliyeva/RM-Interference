library(tidyverse)

set.seed(100)

### Example
N <- 1000
K <- 200
Kj <- 100

# Dataset
data <- randomization1(N, K, Kj)
data$u <- rnorm(nrow(data))
head(data)

# Focal units
U <- select_focalunits(data)$i

# No interference
data1 <- generate_outcomes(data, interference = FALSE)
data1 <- data1[data1$i %in% U, ]

p_val(100, data1)$p

# With interference
data2 <- generate_outcomes(data, interference = TRUE)
data2 <- data2[data2$i %in% U, ]

p_val(100, data2)$p

