MODULE lagrange
    USE kinds
    IMPLICIT NONE

    CONTAINS

    ! Subroutine to calculate L_n(x)
    ! n - order of the polynomial
    ! x - value at which to evaluate the polynomial
    ! l_n0 = L_N(n, x)
    ! l_n1 = L_N(n-1, x)
    ! l_n2 = L_N(n-2, x)
    SUBROUTINE L_N(n, x, res)
        IMPLICIT NONE
        INTEGER, PARAMETER :: dp = KIND(1.0D0)

        INTEGER         :: n, i
        REAL(dp)            :: x, res
        REAL(dp)            :: l_n0, l_n1, l_n2

        l_n2 = 1.0_dp
        l_n1 = x
        IF (n == 0) THEN
            res = l_n2
        ELSE IF (n == 1) THEN
            res = l_n1
        ELSE 
            DO i = 2, n
                l_n0 = ((2*i - 1)*x*l_n1 - (i - 1)*l_n2) / i
                l_n2 = l_n1
                l_n1 = l_n0
            END DO
            res = l_n0
        END IF
    END SUBROUTINE L_N

    ! Derivative of L_n(x)
    ! n - order of the polynomial
    ! x - value at which to evaluate the derivative
    ! dl_n0 = derivative of L_N(n, x)
    SUBROUTINE dL_N(n, x, res)
        IMPLICIT NONE
        INTEGER, PARAMETER :: dp = KIND(1.0D0)

        INTEGER         :: n, i
        REAL(dp)            :: x, res
        REAL(dp)            :: l_n1
        REAL(dp)            :: dl_n0, dl_n1, dl_n2

        dl_n1 = 1.0_dp
        dl_n2 = 0.0_dp
        IF (n == 0) THEN
            res = dl_n2
        ELSE IF (n == 1) THEN
            res = dl_n1
        ELSE 
            DO i = 2, n
                CALL L_N(i-1, x, l_n1)
                dl_n0 = (2*i - 1)*l_n1 + dl_n2
                dl_n2 = dl_n1
                dl_n1 = dl_n0
            END DO
            res = dl_n0
        END IF
    END SUBROUTINE dL_N

    SUBROUTINE roots_legrande(N, max_iter, tol, roots)
        IMPLICIT NONE
        INTEGER, PARAMETER :: dp = KIND(1.0D0)

        INTEGER             :: N, j, max_iter, iter
        REAL(dp)                :: xj, f_val, df_val, d2f_val, dx, tol 
        REAL(dp), DIMENSION(0:N):: roots
        REAL(dp), PARAMETER     :: PI = 4.0_dp*ATAN(1.0)

        ! Endpoints
        roots(0) = -1.0_dp
        roots(N) = 1.0_dp

        ! Iterate though the roots and find them using Newton's method
        DO j = 1, N-1
            ! Initial guess for the root
            xj = -COS(PI * REAL(j, dp) / REAL(N, dp))

            DO iter = 1, max_iter
                CALL L_N(N, xj, f_val)
                CALL dL_N(N, xj, df_val)
                d2f_val = (2*xj*df_val - REAL(N, dp)*REAL(N+1, dp)*f_val) / (1.0_dp - xj**2)

                ! Update the guess using Newton's method
                dx = df_val / d2f_val
                xj = xj - dx

                ! Check for convergence
                IF (ABS(dx) < tol) THEN
                    roots(j) = xj
                    EXIT
                END IF
            END DO
            
            IF (iter == max_iter+1) THEN
                PRINT *, "Warning: Maximum iterations reached for root ", j
                roots(j) = xj
            END IF

        END DO

    END SUBROUTINE roots_legrande

    SUBROUTINE weights_legrande(N, roots, weights)
        IMPLICIT NONE
        INTEGER, PARAMETER :: dp = KIND(1.0D0)

        INTEGER             :: N, j
        REAL(dp), DIMENSION(0:N)  :: roots, weights
        REAL(dp)               :: l_n1

        ! Calculate the weights using the formula
        DO j = 0, N
            CALL L_N(N, roots(j), l_n1)
            weights(j) = 2.0_dp / (N*(N+1) * l_n1**2)
        END DO

    END SUBROUTINE weights_legrande

    SUBROUTINE derivative_matrix(N, roots, d_matrix)
        IMPLICIT NONE
        INTEGER, PARAMETER :: dp = KIND(1.0D0)

        INTEGER             :: N, i, j
        REAL(dp), DIMENSION(0:N)  :: roots
        REAL(dp), DIMENSION(0:N, 0:N) :: d_matrix
        REAL(dp), DIMENSION(0:N)    :: Lx

        DO i = 0, N
            CALL L_N(N, roots(i), Lx(i))       ! Lx(0:N) is a REAL(dp) array
        END DO

        ! Calculate the derivative matrix using the formula
        DO i = 0, N
            DO j = 0, N
                IF (i /= j) THEN
                    d_matrix(i,j) = Lx(i) / (Lx(j) * (roots(i) - roots(j)))
                ELSE
                    d_matrix(i,j) = 0.0_dp
                END IF
            END DO
        END DO
        
        d_matrix(0,0) = -N*(N+1)/4.0_dp
        d_matrix(N,N) = N*(N+1)/4.0_dp


    END SUBROUTINE derivative_matrix

END MODULE lagrange