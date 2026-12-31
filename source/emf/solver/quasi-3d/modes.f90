! Experimental vacuum solver. Component order and positions follow
! dbdt_cyl_2d_yee and dedt_cyl_2d_yee in ../os-emf-solver-yee.f03.
module m_cylindrical_modes
  use iso_fortran_env, only: dp => real64
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: advance_vacuum, field_at_angle

  integer, parameter :: z = 1, r = 2, theta = 3
  complex(dp), parameter :: ii = (0.0_dp, 1.0_dp)
contains
  ! One component at one grid point. Positive modes include both signs.
  pure real(dp) function field_at_angle(coefficient, angle) result(value)
    complex(dp), intent(in) :: coefficient(0:)
    real(dp), intent(in) :: angle
    integer :: m

    value = 0
    do m = 0, ubound(coefficient,1)
      value = value + real(coefficient(m) * exp(ii*m*angle), dp)
    end do
  end function

  ! E and B are simultaneous before and after each step. Each array
  ! has shape (3,nz,nr+1). The wall is at radius (nr+1/2)*dr.
  subroutine advance_vacuum(e, b, m, dz, dr, dt)
    complex(dp), intent(inout) :: e(:,0:,0:), b(:,0:,0:)
    integer, intent(in) :: m
    real(dp), intent(in) :: dz, dr, dt
    integer :: nr

    nr = ubound(e,3)
    if (any(shape(e) /= shape(b)) .or. size(e,1) /= 3 .or. size(e,2) < 1 .or. nr < 2) &
      error stop 'invalid cylindrical field shape'
    if (m < 0 .or. .not. all(ieee_is_finite([dz, dr, dt])) .or. min(dz,dr,dt) <= 0) &
      error stop 'invalid cylindrical mode or step'
    ! Conservative step restriction for this experiment, including
    ! the angular derivative m/r at the innermost half cell.
    if (dt/dz + (2.0_dp + m)*dt/dr > 0.9_dp) error stop 'reduce the cylindrical time step'

    ! Perfect conductor. Set tangential E and normal B to zero.
    e(z,:,nr) = 0
    e(theta,:,nr) = 0
    b(r,:,nr) = 0
    if (m > 0) b(z,:,0) = 0

    call magnetic_step(e, b, m, dz, dr, dt/2)
    call electric_step(e, b, m, dz, dr, dt)
    call magnetic_step(e, b, m, dz, dr, dt/2)
  end subroutine

  ! Faraday's law. The angular derivative of a mode is i*m.
  subroutine magnetic_step(e, b, m, dz, dr, dt)
    complex(dp), intent(in) :: e(:,0:,0:)
    complex(dp), intent(inout) :: b(:,0:,0:)
    integer, intent(in) :: m
    real(dp), intent(in) :: dz, dr, dt
    integer :: i, ip, j, nz, nr
    real(dp) :: outer, inner
    complex(dp) :: im

    nz = size(e,2)
    nr = ubound(e,3)
    im = ii*m
    do j = 1, nr
      outer = j + 0.5_dp
      inner = j - 0.5_dp
      do i = 0, nz-1
        ip = modulo(i+1,nz)
        b(z,i,j) = b(z,i,j) + dt/(j*dr) * &
          (im*e(r,i,j) - outer*e(theta,i,j) + inner*e(theta,i,j-1))
        b(theta,i,j) = b(theta,i,j) + dt/dr * (e(z,i,j)-e(z,i,j-1)) &
                                      - dt/dz * (e(r,ip,j)-e(r,i,j))
        b(r,i,j-1) = b(r,i,j-1) + dt/dz * (e(theta,ip,j-1)-e(theta,i,j-1)) &
                                  - dt/(inner*dr) * im*e(z,i,j-1)
      end do
    end do

    ! Circulation around the first half cell gives the factor 4.
    if (m == 0) b(z,:,0) = b(z,:,0) - 4*dt/dr * e(theta,:,0)
    ! At the axis a smooth transverse vector has only mode one.
    b(theta,:,0) = 0
    if (m == 1) b(theta,:,0) = ii*b(r,:,0)
  end subroutine

  ! Ampere's law with no current. Periodic differences along z.
  subroutine electric_step(e, b, m, dz, dr, dt)
    complex(dp), intent(inout) :: e(:,0:,0:)
    complex(dp), intent(in) :: b(:,0:,0:)
    integer, intent(in) :: m
    real(dp), intent(in) :: dz, dr, dt
    integer :: i, prev, j, nz
    complex(dp) :: im

    nz = size(e,2)
    im = ii*m
    do j = 0, ubound(e,3)-1
      do i = 0, nz-1
        prev = modulo(i-1,nz)
        e(z,i,j) = e(z,i,j) + dt/((j+0.5_dp)*dr) * &
          ((j+1)*b(theta,i,j+1) - j*b(theta,i,j) - im*b(r,i,j))
        e(theta,i,j) = e(theta,i,j) + dt/dz * (b(r,i,j)-b(r,prev,j)) &
                                      - dt/dr * (b(z,i,j+1)-b(z,i,j))
        e(r,i,j+1) = e(r,i,j+1) + dt/((j+1)*dr) * im*b(z,i,j+1) &
                                  - dt/dz * (b(theta,i,j+1)-b(theta,prev,j+1))
      end do
    end do

    e(r,:,0) = 0
    if (m == 1) e(r,:,0) = -ii*e(theta,:,0)
  end subroutine
end module
