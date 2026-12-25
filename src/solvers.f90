MODULE solvers
    USE kinds
    IMPLICIT NONE

    CONTAINS

    ! Subroutine to solve the system using the derivative matrix
    ! Apply gauss eleminitation method
    ! Solves Au = b
    SUBROUTINE GAUSS_SOLVER(N, A, b, u)
        IMPLICIT NONE
        INTEGER, PARAMETER :: dp = KIND(1.0D0)

        INTEGER             :: N, k, j
        REAL(dp), DIMENSION(0:N)  ::  b, u
        REAL(dp), DIMENSION(0:N, 0:N) :: A
        REAL(dp)               :: multip
        REAL(dp), DIMENSION(1:N-1, 1:N-1) :: Aint
        REAL(dp), DIMENSION(1:N-1) :: bint

        ! Doing calculations only on the interior
        Aint = A(1:N-1, 1:N-1)
        bint = b(1:N-1)

        ! Forward elimination
        DO k = 1, N-1
            DO j = k+1, N-1
                multip = Aint(j,k) / Aint(k,k)
                Aint(j, k:N-1) = Aint(j, k:N-1) - multip * Aint(k, k:N-1)
                bint(j) = bint(j) - multip * bint(k)

            END DO
        END DO

        ! Back substitution
        DO j = N-1, 1, -1
            u(j) = (bint(j) - SUM(Aint(j, j+1:N-1) * u(j+1:N-1))) / Aint(j,j)
        END DO

        u(0) = 0.0_dp
        u(N) = 0.0_dp

    END SUBROUTINE GAUSS_SOLVER

    ! Solves A u = b on the interior nodes using LAPACK's dgesv
    ! (Gaussian elimination with partial pivoting).
    ! Same interface as GAUSS_SOLVER.
    SUBROUTINE LAPACK_SOLVER(N, A, b, u)
        IMPLICIT NONE
        INTEGER, PARAMETER :: dp = KIND(1.0D0)

        INTEGER                        :: N
        REAL(dp), DIMENSION(0:N, 0:N)  :: A
        REAL(dp), DIMENSION(0:N)       :: b, u

        REAL(dp), DIMENSION(N-1, N-1)  :: Aint     ! interior matrix (dgesv overwrites it)
        REAL(dp), DIMENSION(N-1)       :: bint     ! right-hand side, becomes the solution
        INTEGER,  DIMENSION(N-1)       :: ipiv     ! pivot indices, filled in by dgesv
        INTEGER                        :: n_int, info

        EXTERNAL :: dgesv                          ! tells the compiler dgesv comes from a library

        n_int = N - 1
        Aint  = A(1:N-1, 1:N-1)
        bint  = b(1:N-1)

        !          n      nrhs  A     lda    ipiv  b     ldb    info
        CALL dgesv(n_int, 1,    Aint, n_int, ipiv, bint, n_int, info)

        IF (info /= 0) THEN
            PRINT *, "dgesv failed, info =", info
            STOP
        END IF

        u(1:N-1) = bint            ! interior solution
        u(0)     = 0.0_dp          ! Dirichlet boundary values
        u(N)     = 0.0_dp
    END SUBROUTINE
END MODULE solvers