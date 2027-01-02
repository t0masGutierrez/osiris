! Check the transverse current directly. The 2D divergence omits J3.
program current_boundary
  use m_current_boundary
  use m_parameters
  use m_vdf_define
  implicit none
  type(t_vdf) :: jay
  allocate(jay%f2(3,1:1,-1:5))
  jay%f2 = 0
  jay%f2(3,1,-1:3) = [1,2,0,4,8]
  call spec_bc_2d(jay, 2, p_lower, p_cubic)
  if (any(jay%f2(3,1,1:3) /= [0,6,9])) error stop 'incorrect transverse current at lower wall'
  deallocate(jay%f2)
end program
