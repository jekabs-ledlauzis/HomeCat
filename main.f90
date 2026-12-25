
PROGRAM main
    IMPLICIT NONE
    INTEGER, PARAMETER :: dp = KIND(1.0D0)

    INTEGER                                 :: output_file = 1
    INTEGER, DIMENSION(:), ALLOCATABLE      :: y_mesh
    INTEGER                                 :: i, N, max_iter, j
    REAL(dp)                                :: temp
    REAL(dp), DIMENSION(:), ALLOCATABLE     :: y_roots, y_weights, result, du, exact
    REAL(dp), DIMENSION(:), ALLOCATABLE     :: u, f, b, u_lapack
    REAL(dp)                                :: tol
    REAL(dp), DIMENSION(:,:), ALLOCATABLE   :: d_matrix, A
    REAL(dp), PARAMETER                     :: PI = 4.0_dp*ATAN(1.0_dp)
    REAL(dp), DIMENSION(2:30)               :: err, err_lapack
    REAL(dp), DIMENSION(:,:), ALLOCATABLE   :: WD
    
    ! Set up the parameters
    N = 2
    max_iter = 10000
    tol = 1.0E-15
    temp = 0.0_dp

    ! Set up the arrays
    ALLOCATE(y_mesh(0:N))
    ALLOCATE(y_roots(0:N))
    ALLOCATE(y_weights(0:N))
    ALLOCATE(result(0:N))

    ALLOCATE(du(0:N))
    ALLOCATE(u(0:N))
    ALLOCATE(f(0:N))
    ALLOCATE(exact(0:N))
    ALLOCATE(b(0:N))
    ALLOCATE(u_lapack(0:N)) 
    
    ALLOCATE(d_matrix(0:N, 0:N))
    ALLOCATE(WD(0:N, 0:N))
    ALLOCATE(A(0:N, 0:N))
    ! -------------------------------------------------------------
    ! Do some calculations and fill the result array
    !DO i = 0, N 
    !    result(i) = 0.0_dp
    !    y_mesh(i) = i
    !END DO

    ! -------------------------------------------------------------
    ! Write the results to a file
    !OPEN(newunit=output_file, file="output.txt", status="replace", form="formatted", action="write")
    !DO i = 0, N
    !    WRITE(output_file, '(I0, F6.3)') y_mesh(i), result(i)
    !END DO
    !CLOSE(output_file)

    ! -------------------------------------------------------------
    ! Test for L_n(x) and its derivative
    !DO i = 0, 5
    !    CALL dL_N(i, .5, temp)
    !    PRINT *, "L_", i, "(0.5) = ", temp
    !END DO
    
    ! -------------------------------------------------------------
    ! Test for roots and wights of Legendre polynomials
    !CALL roots_legrande(N, y_roots, max_iter, tol)
    !CALL weights_legrande(N, y_roots, y_weights)

    !DO i = 0, 2*N-1
    !    temp = SUM(y_weights * y_roots**(i))
    !    IF (MOD(i, 2) == 0) THEN
    !        PRINT *, "k =", i, " sum =", temp, "  exact =", 2.0_dp/REAL(i+1, dp)
    !    ELSE
    !        PRINT *, "k =", i, " sum =", temp, "  exact = 0"
    !    END IF
    !END DO

    ! -------------------------------------------------------------
    ! Test for derivative matrix
    !DO i = 2, 30
    !    IF (ALLOCATED(y_roots)) THEN
    !        DEALLOCATE(y_roots, y_weights, d_matrix, u, du, exact)
    !    END IF
    !    ALLOCATE(y_roots(0:i), y_weights(0:i), d_matrix(0:i, 0:i), &
    !         u(0:i), du(0:i), exact(0:i))

    !    CALL roots_legrande(i, max_iter, tol, y_roots)
    !    CALL weights_legrande(i, y_roots, y_weights)
    !    CALL derivative_matrix(i, y_roots, d_matrix)

    !    u = SIN(PI * y_roots)
    !    du =  MATMUL(d_matrix, u)
    !    exact  = PI * COS(PI * y_roots)
    !    err(i) = MAXVAL(ABS(du(:) - exact(:)))
    !END DO

    !write N, err(N) to a file → plot with a log scale on the y-axis
    !OPEN(newunit=output_file, file="output.txt", status="replace", form="formatted", action="write")
    !DO i = 2, 30
    !    WRITE(output_file, '(I0, ", ", ES12.4)') i, err(i)
    !END DO
    !CLOSE(output_file)

    ! -------------------------------------------------------------
    ! Gauss elimination test
    DO i = 3, 30
        IF (ALLOCATED(y_roots)) THEN
            DEALLOCATE(y_roots, y_weights, d_matrix, u, f, A, WD, b, exact, &
            u_lapack)
        END IF
        ALLOCATE(y_roots(0:i), y_weights(0:i), d_matrix(0:i, 0:i), &
             u(0:i), f(0:i), A(0:i, 0:i), WD(0:N, 0:N), b(0:i), exact(0:i), &
             u_lapack(0:i))

        CALL roots_legrande(i, max_iter, tol, y_roots)
        CALL weights_legrande(i, y_roots, y_weights)
        CALL derivative_matrix(i, y_roots, d_matrix)

        u = 0.0_dp
        exact = 1.0_dp - y_roots**2 !SIN(PI * y_roots)
        f = 2.0_dp !PI**2 * SIN(PI * y_roots)
        b = y_weights * f

        DO j = 0, i
            DEALLOCATE(WD)
            ALLOCATE(WD(0:i, 0:i))
            WD(j, :) = y_weights(j) * d_matrix(j, :)     ! WD = W * D
        END DO
        A = MATMUL(TRANSPOSE(d_matrix), WD)             ! A = D^T * W * D

        CALL GAUSS_SOLVER(i, A, b, u)
        CALL LAPACK_SOLVER(i, A, b, u_lapack)
        err(i) = MAXVAL(ABS(u - exact))
        err_lapack(i) = MAXVAL(ABS(u_lapack - exact))
    END DO

    ! write the results
    OPEN(newunit=output_file, file="output.txt", status="replace", form="formatted", action="write")
    DO i = 2, 30
        WRITE(output_file, '(I0, ", ", ES12.4, ", ", ES12.4)') i, err(i), err_lapack(i)
    END DO
    CLOSE(output_file)
    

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

END PROGRAM main


