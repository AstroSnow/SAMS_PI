! PIP's collisional n-level rate coefficients (get_col_ion_coeff) on a temperature grid, at n_e = 1 m^-3:
! excitation, de-excitation, ionisation scale as n_e, three-body recombination as n_e^2, so these are the
! coefficients. Output: logT then colrat(a,b) [a -> b], a,b = 1..6, row-major.
program pip0d
  use globalvar, only: ix, jx, kx, n_levels, colrat, Nexcite, flag_rad
  use PIP_rot, only: get_col_ion_coeff, expintread
  implicit none
  double precision :: T(1,1,1), ne(1,1,1), gi(1,1,1), gr(1,1,1), lt
  integer :: it, a, b
  ix = 1; jx = 1; kx = 1; n_levels = 5; flag_rad = 0
  allocate(colrat(1,1,1,6,6), Nexcite(1,1,1,6)); Nexcite = 1.d0/6.d0
  call expintread
  open(20, file='pip_colrat.txt', status='replace')
  do it = 0, 800
     lt = 3.6d0 + 0.002d0*it
     T = 10.d0**lt; ne = 1.d0
     call get_col_ion_coeff(T, ne, gi, gr)
     write(20, '(f10.5,36es24.15)') lt, ((colrat(1,1,1,a,b), b=1,6), a=1,6)
  end do
  close(20)
end program pip0d
