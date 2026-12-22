## Density of the generalized von Mises distribution of order two.
dgvm2 <- function(x, mu1, mu2, k1, k2, rads = TRUE, logden = FALSE) {
  .check.gvm2(mu1, mu2, k1, k2)
  if ( !rads ) {
    x <- x * pi / 180
    mu1 <- mu1 * pi / 180
    mu2 <- mu2 * pi / 180
  }
  den <- k1 * cos(x - mu1) + k2 * cos( 2 * (x - mu2) ) - .gvm2.lognc(mu2 - mu1, k1, k2)
  if ( logden )  den  else  exp(den)
}


## Logarithm of the normalizing constant, using the trapezoid rule, whose error
## decays exponentially fast for smooth periodic functions.
.gvm2.lognc <- function(del, k1, k2) {
  N <- max( 200, ceiling( 20 * sqrt(k1 + 4 * k2) ) )
  x <- 2 * pi * (1:N) / N
  g <- k1 * cos(x) + k2 * cos( 2 * (x - del) )
  m <- max(g)
  m + log( 2 * pi * mean( exp(g - m) ) )
}
