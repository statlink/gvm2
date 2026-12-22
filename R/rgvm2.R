## Random values from the generalized von Mises distribution of order two,
## f(x) proportional to exp( k1 * cos(x - mu1) + k2 * cos( 2 * (x - mu2) ) ).
rgvm2 <- function(n, mu1, mu2, k1, k2, rads = TRUE) {

  if ( length(n) != 1 || !is.finite(n) || n < 1 )  stop("n must be a positive integer.")
  .check.gvm2(mu1, mu2, k1, k2)
  n <- as.integer(n)
  if ( !rads ) {
    mu1 <- mu1 * pi / 180
    mu2 <- mu2 * pi / 180
  }

  if ( k1 == 0 && k2 == 0 ) {
    x <- runif(n, 0, 2 * pi)
  } else {
    env <- .gvm2.env(mu2 - mu1, k1, k2)
    x <- .Fortran(F_rgvm2f, n = n, nseg = length(env$a), a = env$a, b = env$b,
                  ya = env$ya, yb = env$yb, k1 = as.double(k1), k2 = as.double(k2),
                  del = as.double(mu2 - mu1), gmax = env$gmax, x = double(n) )$x
    x <- (x + mu1) %% (2 * pi)
  }

  if ( !rads )  x <- x * 180 / pi
  x
}


## Piecewise linear envelope of exp(g(x) - max(g)), where
## g(x) = k1 * cos(x) + k2 * cos( 2 * (x - del) ), i.e. x is centred at mu1.
## The nodes are the extrema and the inflexion points of the density. Where the
## density is convex the envelope is the chord, and where it is concave the
## envelope is the two tangents at the ends, up to the point where they meet.
.gvm2.env <- function(del, k1, k2) {

  g <- function(x)  k1 * cos(x) + k2 * cos( 2 * (x - del) )
  g1 <- function(x)  -k1 * sin(x) - 2 * k2 * sin( 2 * (x - del) )
  g2 <- function(x)  -k1 * cos(x) - 4 * k2 * cos( 2 * (x - del) )

  ## Fourier coefficients (orders -2,...,2) of g' and g''
  B <- k2 * exp(-2i * del)
  d1 <- c( Conj(1i * B), -1i * k1 / 2, 0, 1i * k1 / 2, 1i * B )
  d2 <- c( Conj(-2 * B), -k1 / 2, 0, -k1 / 2, -2 * B )
  ## f'' / f = g'^2 + g'' (orders -4,...,4)
  h <- c(0, 0, d2, 0, 0)
  for (i in 1:5)  h[i:(i + 4)] <- h[i:(i + 4)] + d1[i] * d1

  ex <- .circ.roots(d1)
  node <- sort( c( ex, .circ.roots(h) ) )
  node <- c( node, node[1] + 2 * pi )
  node <- node[ c(TRUE, diff(node) > 1e-12) ]

  gmax <- max( g(ex) )
  f <- exp( g(node) - gmax )
  s <- f * g1(node)

  m <- length(node)
  a <- node[-m]     ;    b <- node[-1]
  fa <- f[-m]       ;    fb <- f[-1]
  sa <- s[-m]       ;    sb <- s[-1]
  mid <- 0.5 * (a + b)
  concave <- g1(mid)^2 + g2(mid) < 0

  ## any splitting point in [a, b] yields a valid envelope, hence the safeguards
  sp <- (fb - fa + sa * a - sb * b) / (sa - sb)
  sp[ !is.finite(sp) ] <- mid[ !is.finite(sp) ]
  sp <- pmin( pmax(sp, a), b )

  i <- which(concave)   ;   j <- which(!concave)
  A <- c( a[j], a[i], sp[i] )
  B <- c( b[j], sp[i], b[i] )
  ya <- c( fa[j], fa[i], fb[i] - sb[i] * (b[i] - sp[i]) )
  yb <- c( fb[j], fa[i] + sa[i] * (sp[i] - a[i]), fb[i] )
  area <- 0.5 * (B - A) * (ya + yb)
  ## largest pieces first, so that the search in Fortran is short
  id <- order(area, decreasing = TRUE)
  id <- id[ area[id] > 0 ]

  list( a = A[id], b = B[id], ya = ya[id], yb = yb[id], gmax = gmax, area = sum(area) )
}


## Angles of the zeros of a real trigonometric polynomial, given its
## Fourier coefficients of orders -p,...,p. These are the zeros on the unit circle
## of an ordinary polynomial of degree 2p. The tolerance is generous on purpose,
## as a superfluous node can only tighten the envelope.
.circ.roots <- function(co) {
  co <- co / max( Mod(co) )
  while ( Mod( co[1] ) < 1e-12 )  co <- co[ -c( 1, length(co) ) ]
  z <- polyroot(co)
  Arg( z[ abs( Mod(z) - 1 ) < 1e-3 ] )
}


.check.gvm2 <- function(mu1, mu2, k1, k2) {
  pa <- list(mu1, mu2, k1, k2)
  if ( !all( lengths(pa) == 1 ) || !all( is.finite( unlist(pa) ) ) )
    stop("mu1, mu2, k1 and k2 must be finite numbers.")
  if ( k1 < 0 || k2 < 0 )  stop("k1 and k2 must be non-negative.")
}
