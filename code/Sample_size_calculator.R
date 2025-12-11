#Title: Sample size calculator
#Author: Sofia Batalha, 2024

#Description: Determining the population size necessary to retrieve a given cell subset

##Negative Binomial: n trials, r successes, k failures, p cell type abundance
library(tidyverse)
n <- c(7000, 8000, 9000, 10000, 11000, 12000)
r <- 300
k <- n-r
p <- 0.03

NBprobcdf <- pnbinom(k, size = r, prob = p)
plot(n, NBprobcdf, xaxt = "n", main= paste0("Negative Binomial CDF (p=", p,")"), 
     xlab="n trials", ylab=paste("P(X<k) for", r, "successes"))
axis(1, at=n, labels=n)
abline(h=0.95, col="red")



