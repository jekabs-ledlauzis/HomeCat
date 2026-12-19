
program main
    integer, parameter :: dp = 8
    integer :: output_file = 1
    real(dp) :: result(10)
    integer :: y_mesh(10)
    character(len=100) :: result_line = ''
    
    ! This is a comment line; it is ignored by the compiler
    !print *, 'Hello, World!'
    do i = 1, 10 
        result(i) = real(i, dp) / 20.0_dp
        y_mesh(i) = i
    end do

    open(newunit=output_file, file="output.txt", status="replace", form="formatted", action="write")
    
    !write(output_file, *) size(result)
    do i = 1, size(result)
        !result_line = char(y_mesh(i)) // ",\n"! // trim(adjustl(char(result(i))))
        write(output_file, '(I0, F6.3)') y_mesh(i), result(i)
    end do

    close(output_file)

end program main
