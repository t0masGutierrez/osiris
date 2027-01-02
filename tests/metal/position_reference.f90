! Single precision position update from advance_deposit_3d, before current deposition.
subroutine position_reference(n,x,p,y,shift) bind(c)
  use iso_c_binding
  implicit none
  integer(c_int), value :: n
  real(c_float), intent(in) :: x(3,n), p(3,n)
  real(c_float), intent(out) :: y(3,n)
  integer(c_int), intent(out) :: shift(3,n)
  real(c_float) :: rgamma(1024), v
  integer :: first, i, k, np, j

  do first = 1, n, 1024
    np = min(n-first+1, 1024)
    do i = 1, np
      j = first+i-1
      rgamma(i) = 1.0_c_float / sqrt(((1.0_c_float + p(1,j)**2) + p(2,j)**2) + p(3,j)**2)
    enddo
    do i = 1, np
      j = first+i-1
      do k = 1, 3
        v = x(k,j) + (p(k,j) * rgamma(i)) * 0.375_c_float
        y(k,j) = v
        shift(k,j) = merge(1,0,v >= 0.5_c_float) - merge(1,0,v < -0.5_c_float)
      enddo
    enddo
  enddo
end subroutine
