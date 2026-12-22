! Acceptance-rejection simulation from the generalized von Mises distribution
! of order two with a piecewise linear envelope.
!
! Algorithm: Pfyffer S. and Gatto R. (2013). An efficient simulation algorithm
! for the generalized von Mises distribution of order two.
! Computational Statistics, 28(1): 255-268.
!
! The envelope has nseg linear pieces. The j-th one is defined on [a(j), b(j)]
! with heights ya(j) and yb(j) at its two ends.

SUBROUTINE rgvm2f(n, nseg, a, b, ya, yb, k1, k2, del, gmax, x)
IMPLICIT NONE

  INTEGER, INTENT(IN)           :: n, nseg
  DOUBLE PRECISION, INTENT(IN)  :: a(nseg), b(nseg), ya(nseg), yb(nseg)
  DOUBLE PRECISION, INTENT(IN)  :: k1, k2, del, gmax
  DOUBLE PRECISION, INTENT(OUT) :: x(n)

  DOUBLE PRECISION              :: cumw(nseg), u, w, t, y, env, dens
  INTEGER                       :: i, j, nprop
  DOUBLE PRECISION, EXTERNAL    :: gvm2unif
  EXTERNAL                      :: gvm2start, gvm2end, gvm2check

  ! cumulative areas of the pieces of the envelope
  w = 0.0d0
  DO j = 1, nseg
    w = w + 0.5d0 * ( b(j) - a(j) ) * ( ya(j) + yb(j) )
    cumw(j) = w
  END DO

  CALL gvm2start()
  i = 0
  nprop = 0

  DO WHILE ( i < n )

    nprop = nprop + 1
    IF ( nprop == 1000000 ) THEN    ! allow the user to interrupt
      CALL gvm2check()
      nprop = 0
    END IF

    ! choose a piece with probability proportional to its area
    u = gvm2unif() * cumw(nseg)
    j = 1
    DO WHILE ( j < nseg .AND. u > cumw(j) )
      j = j + 1
    END DO

    ! invert the distribution function of the linear density on that piece
    u = gvm2unif()
    t = u * ( ya(j) + yb(j) ) / ( ya(j) + SQRT( ya(j)**2 + u * ( yb(j)**2 - ya(j)**2 ) ) )
    y = a(j) + t * ( b(j) - a(j) )
    env = ya(j) + t * ( yb(j) - ya(j) )

    ! accept or reject
    dens = EXP( k1 * COS(y) + k2 * COS( 2.0d0 * (y - del) ) - gmax )
    IF ( gvm2unif() * env <= dens ) THEN
      i = i + 1
      x(i) = y
    END IF

  END DO

  CALL gvm2end()

END SUBROUTINE rgvm2f
