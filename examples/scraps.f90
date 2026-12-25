
PROGRAM main
    IMPLICIT NONE
    INTEGER, PARAMETER :: dp = KIND(1.0D0)

    INTEGER                                 :: output_file = 1
    INTEGER, DIMENSION(:), ALLOCATABLE      :: y_mesh
    INTEGER                                 :: i, N, max_iter, j, ele
    REAL(dp)                                :: temp
    REAL(dp), DIMENSION(:), ALLOCATABLE     :: y_roots, y_weights, result, du, exact
    REAL(dp), DIMENSION(:), ALLOCATABLE     :: u, f, b, u_lapack
    REAL(dp)                                :: tol
    REAL(dp), DIMENSION(:,:), ALLOCATABLE   :: d_matrix, A
    REAL(dp), PARAMETER                     :: PI = 4.0_dp*ATAN(1.0_dp)
    REAL(dp), DIMENSION(2:30)               :: err, err_lapack
    REAL(dp), DIMENSION(:,:), ALLOCATABLE   :: WD
    REAL(dp), DIMENSION(:,:), ALLOCATABLE   :: a_global
    REAL(dp), DIMENSION(:), ALLOCATABLE     :: b_global
    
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

END PROGRAM main


