PROGRAM poisson_1element
    USE kinds
    USE lagrange
    USE solvers
    IMPLICIT NONE

    INTEGER                                 :: output_file = 1
    INTEGER, DIMENSION(:), ALLOCATABLE      :: y_mesh
    INTEGER                                 :: i, N, max_iter, j, ele
    REAL(dp)                                :: temp
    REAL(dp), DIMENSION(:), ALLOCATABLE     :: y_roots, y_weights, result, du, exact
    REAL(dp), DIMENSION(:), ALLOCATABLE     :: u, f, b, u_lapack
    REAL(dp)                                :: tol
    REAL(dp), DIMENSION(:,:), ALLOCATABLE   :: d_matrix, A
    REAL(dp), DIMENSION(2:30)               :: err, err_lapack
    REAL(dp), DIMENSION(:,:), ALLOCATABLE   :: WD
    
    ! Set up the parameters
    N = 2
    max_iter = 10000
    tol = 1.0E-15
    temp = 0.0_dp
    ele = 10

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

    ! Writes the error values :)
    OPEN(newunit=output_file, file="results/poisson_1element.txt", status="replace", form="formatted", action="write")
    DO i = 2, 30
        WRITE(output_file, '(I0, ", ", ES12.4, ", ", ES12.4)') i, err(i), err_lapack(i)
    END DO
    CLOSE(output_file)

END PROGRAM poisson_1element