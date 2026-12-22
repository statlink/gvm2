\name{Generalized von Mises distribution of order two}
\alias{rgvm2}
\alias{dgvm2}
\title{Simulation from and density of the generalized von Mises distribution of order two}

\description{
Simulation from and density of the generalized von Mises distribution of order two.
}

\usage{
rgvm2(n, mu1, mu2, k1, k2, rads = TRUE)
dgvm2(x, mu1, mu2, k1, k2, rads = TRUE, logden = FALSE)
}

\arguments{
\item{n}{
The number of random values to generate.
}
\item{x}{
A numerical vector with the angles at which the density is computed.
}
\item{mu1}{
The first location parameter, an angle, identifiable in \eqn{[0, 2\pi)}.
}
\item{mu2}{
The second location parameter, an angle, identifiable in \eqn{[0, \pi)}.
}
\item{k1}{
The first concentration parameter, a non-negative number.
}
\item{k2}{
The second concentration parameter, a non-negative number.
}
\item{rads}{
If TRUE, all angles (input and output) are in radians, otherwise they are in degrees.
The density is always with respect to radians.
}
\item{logden}{
If TRUE the logarithm of the density is returned.
}
}

\details{
The density of the generalized von Mises distribution of order two is
\deqn{f(x) = \frac{1}{C}\exp\{\kappa_1\cos(x-\mu_1)+\kappa_2\cos[2(x-\mu_2)]\},}{f(x) = exp(k1 * cos(x - mu1) + k2 * cos(2 * (x - mu2))) / C,}
where \eqn{C} is the normalizing constant, computed numerically. The density may be symmetric or
asymmetric, and unimodal or bimodal. With \eqn{\kappa_2=0} it reduces to the von Mises distribution.

The random values are generated with the acceptance-rejection algorithm of Pfyffer and Gatto (2013).
The envelope is piecewise linear, with nodes at the local extrema and the inflexion points of the
density. It consists of chords where the density is convex and of tangents where the density is concave.
The algorithm is exact. The acceptance probability decreases as the concentration
parameters increase.
}

\value{
\code{rgvm2} returns a vector with \code{n} values in \eqn{[0, 2\pi)} (or \eqn{[0, 360)} if
\code{rads = FALSE}). \code{dgvm2} returns a vector with the (log-)density values.
}

\references{
Th. Dietrich and W.-D. Richter (2017). Classes of geometrically generalized von
Mises distributions. Sankhya B, 79: 21--59.

W.-D.Richter. Simulation of geometrically generalized von Mises distributions.
IEEE: 20th International Conference on Information Fusion,
Xi'an, July 10--13 2017, Proceedings 1--6.
}

\author{
Algorithm and original Fortran 90 program: Wolf-Dieter Richter.

R package: Michail Tsagris.
}

\examples{
x <- rgvm2(1000, mu1 = 2, mu2 = 1, k1 = 1, k2 = 2)
hist(x, breaks = 40, probability = TRUE)
curve( dgvm2(x, 2, 1, 1, 2), from = 0, to = 2 * pi, add = TRUE )
}
