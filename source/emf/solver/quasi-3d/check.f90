program check_modes
  use iso_fortran_env, only: dp => real64
  use ieee_arithmetic, only: ieee_is_finite
  use m_cylindrical_modes
  implicit none
  real(dp), parameter :: pi = acos(-1.0_dp)
  complex(dp), parameter :: ii = (0.0_dp, 1.0_dp)
  complex(dp) :: coefficient(0:2), e0(3,1,3), b0(3,1,3)
  real(dp) :: angle, expected, coarse, fine
  integer :: m, n

  if (command_argument_count() > 0) then
    e0 = 0
    b0 = 0
    call advance_vacuum(e0, b0, 2, 1.0_dp, 1.0_dp, 1.0_dp)
    stop
  end if

  coefficient = [2.0_dp+0*ii, 3.0_dp-ii, 2*ii]
  do n = 0, 12
    angle = n*pi/6
    expected = 2 + 3*cos(angle) + sin(angle) - 2*sin(2*angle)
    if (abs(field_at_angle(coefficient,angle)-expected) > 1.e-13_dp) error stop 'reconstruction'
  end do

  print '(a)', 'mode    relative error (24)    relative error (48)    ratio'
  do m = 0, 2
    call check_axis(m)
    call wave_error(m, 24, coarse)
    call wave_error(m, 48, fine)
    print '(i3,2es23.6,f10.4)', m, coarse, fine, coarse/fine
    if (.not. all(ieee_is_finite([coarse,fine])) .or. fine > 0.005_dp) error stop 'wave error'
    if (coarse/fine < 3.7_dp .or. coarse/fine > 4.3_dp) error stop 'convergence'
  end do
contains
  ! Local solutions with no z dependence. One step cannot carry a
  ! disturbance from the conducting wall to the first two radial points.
  subroutine check_axis(mode)
    integer, intent(in) :: mode
    real(dp), parameter :: dr = 0.125_dp, dt = dr/8
    complex(dp) :: e(3,0:0,0:4), b(3,0:0,0:4), exact_e(3), exact_b(3)
    real(dp) :: r, half, slope, half_slope
    integer :: j

    e = 0
    b = 0
    do j = 0, 4
      if (mode == 0) then
        ! E_theta = B_theta = r gives dEz/dt = 2 and dBz/dt = -2.
        e(3,0,j) = (j+0.5_dp)*dr
        b(3,0,j) = j*dr
      else
        ! Ez = Bz = r**m times exp(i*m*theta) is harmonic in the
        ! transverse plane. Only the transverse fields change with time.
        e(1,0,j) = ((j+0.5_dp)*dr)**mode
        b(1,0,j) = (j*dr)**mode
      end if
    end do

    call advance_vacuum(e, b, mode, dr, dr, dt)
    do j = 0, 1
      r = j*dr
      half = r + dr/2
      if (mode == 0) then
        exact_e = [2*dt, 0.0_dp, half]
        exact_b = [-2*dt, 0.0_dp, r]
      else
        slope = merge(1.0_dp, 2*r, mode==1)
        half_slope = merge(1.0_dp, 2*half, mode==1)
        exact_e = [cmplx(half**mode,kind=dp), ii*dt*slope, cmplx(-dt*half_slope,kind=dp)]
        exact_b = [cmplx(r**mode,kind=dp), -ii*dt*half_slope, cmplx(dt*slope,kind=dp)]
      end if
      if (any(abs(e(:,0,j)-exact_e) > 1.e-13_dp)) error stop 'electric field near axis'
      if (any(abs(b(:,0,j)-exact_b) > 1.e-13_dp)) error stop 'magnetic field near axis'
    end do
  end subroutine

  subroutine wave_error(mode, nr, error)
    integer, intent(in) :: mode, nr
    real(dp), intent(out) :: error
    complex(dp) :: e(3,0:2*nr-1,0:nr), b(3,0:2*nr-1,0:nr)
    complex(dp) :: exact_e(3,0:2*nr-1,0:nr), exact_b(3,0:2*nr-1,0:nr)
    real(dp) :: dr, dz, dt, norm
    integer :: step

    dr = 1/(nr+0.5_dp)
    dz = 1.0_dp/nr
    dt = dz/8
    call wave(mode, dr, dz, 0.0_dp, e, b)
    do step = 1, 4*nr
      call advance_vacuum(e, b, mode, dz, dr, dt)
    end do
    call wave(mode, dr, dz, 0.5_dp, exact_e, exact_b)
    norm = sum(abs(exact_e)**2) + sum(abs(exact_b)**2)
    error = sqrt((sum(abs(e-exact_e)**2) + sum(abs(b-exact_b)**2))/norm)
  end subroutine

  ! Superpose two independent travelling waves in a conducting cylinder.
  ! TM has Ez = J_m(a*r)*exp(i*(k*z-w*t)) and Bz = 0.
  ! TE exchanges E and B with a sign change and uses J'_m(a) = 0.
  subroutine wave(mode, dr, dz, t, e, b)
    integer, intent(in) :: mode
    real(dp), intent(in) :: dr, dz, t
    complex(dp), intent(out) :: e(:,0:,0:), b(:,0:,0:)
    real(dp), parameter :: tm(0:2) = [2.404825557695773_dp, 3.831705970207512_dp, 5.135622301840683_dp]
    real(dp), parameter :: te(0:2) = [3.831705970207512_dp, 1.841183781340659_dp, 3.054236928227140_dp]
    real(dp), parameter :: k = pi
    real(dp) :: a, w, f, deriv, angular, radius, offset
    complex(dp) :: phase, half
    integer :: i, j, pol, grid

    e = 0
    b = 0
    half = exp(ii*k*dz/2)
    do pol = 1, 2
      a = merge(tm(mode),te(mode),pol==1)
      w = sqrt(k*k+a*a)
      do j = 0, ubound(e,3)
        do grid = 0, 1
          offset = grid*0.5_dp
          radius = (j+offset)*dr
          f = bessel_jn(mode,a*radius)
          angular = 0
          if (j+grid > 0) then
            angular = mode*f/radius
          else if (mode == 1) then
            angular = a/2
          end if
          deriv = angular - a*bessel_jn(mode+1,a*radius)
          do i = 0, ubound(e,2)
            phase = exp(ii*(k*i*dz-w*t))
            if (pol == 1) then
              if (grid == 0) then
                e(2,i,j) = e(2,i,j) + ii*k*deriv*phase/a**2
                b(3,i,j) = b(3,i,j) + ii*w*deriv*phase*half/a**2
              else
                e(1,i,j) = f*phase*half
                e(3,i,j) = e(3,i,j) - k*angular*phase/a**2
                b(2,i,j) = b(2,i,j) + w*angular*phase*half/a**2
              end if
            else
              if (grid == 0) then
                b(1,i,j) = f*phase
                e(2,i,j) = e(2,i,j) - w*angular*phase/a**2
                b(3,i,j) = b(3,i,j) - k*angular*phase*half/a**2
              else
                e(3,i,j) = e(3,i,j) - ii*w*deriv*phase/a**2
                b(2,i,j) = b(2,i,j) + ii*k*deriv*phase*half/a**2
              end if
            end if
          end do
        end do
      end do
    end do
    if (mode == 0) then
      e = real(e,dp)
      b = real(b,dp)
    end if
  end subroutine
end program
