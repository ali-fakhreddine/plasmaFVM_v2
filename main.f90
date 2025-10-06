!=======================================================================
!  File       : main.f90
!  Author     : Ali Fakhreddine
!  Created    : 14-07-2025
!  Description: Main driver program that sets up parameters, allocates
!               and initializes data structures, and advances the
!               simulation time loop.
!=======================================================================
program main
  ! Use associations
  use m_varspace
  use m_precision
  use m_constants
  use m_grid
  use m_dataio
  use m_init
  use m_solver
  implicit none
  integer(ii) :: iter, save_iter, bc_option, iter_max
  real(dp) :: t, t_final, n0
  real(dp) :: sigma, delta_n0, urf

  ! -------------------------
  ! Grid input parameters
  ! -------------------------
  Lx = 3d-3; Ly = 1d-3
  nx = 128; ny = 10; nz = 1
  ! -------------------------
  call allocate_variables
  call initialize_variables
  ! -------------------------
  ! Sim. input parameters
  ! -------------------------
  save_iter = 1000
  input_ne = 1.0d17
  input_ni = 1.0d17
  n0 = 1.0d17
  iter_max = 300000!150000
  t  = 0.0_dp
  dt = 4d-10
  t_final = iter_max*dt

  Ts = 0.0_dp
!!$  diff_e = 0.04!mu_e * kB * Ts/qe for T = 9282
!!$  diff_i = 0.04!mu_i * kB * Ts/qi

!!$  diff_e = 0.065!mu_e * kB * Ts/qe for T = 15000
!!$  diff_i = 0.065!mu_i * kB * Ts/qi


  diff_e = 0.021!mu_e * kB * Ts/qe for T = 15000
  diff_i = 0.021!mu_i * kB * Ts/qi

  phi_L = 1.0_dp
  phi_R = -1.0_dp
  phi_T = 0.0_dp
  phi_B = 0.0_dp
  urf = 0.7_dp

  sigma = 0.0001_dp
  delta_n0 = 0.02_dp
  ! -------------------------
  call create_grid
  call initialize_species_uniform(ne, ni, n0)

  !bc_option = 1 --> all Dirichlet
  !bc_option = 2 --> left/right Dirichlet, top/bottom Neumann
  !bc_option = 3 --> left/right Neumann, top/bottom Dirichlet
  !bc_option = 4 --> all Neumann

  bc_option = 2
  call initialize_field(bc_option, phi, phi_L, phi_R)
  call compute_rhs(ne, ni, rhs)
  call solve_poisson_SOR(phi, rhs, 1d-6, 5000, urf)
  call compute_gradient(Ex, Ey, -phi)
  call compute_face_velocities
  call write_solution_vtk('result_'//trim(filenostr(0))//'.vtk')

  iter = 1
  do while (t < t_final)

     call advance_conserved_quantity_upwind(ne, ue_f, ve_f)

     call advance_conserved_quantity_upwind(ni, ui_f, vi_f)

!!$     call advance_conserved_quantity_MUSCL_reconstruction(ne, ue_f, ve_f)
!!$
!!$     call advance_conserved_quantity_MUSCL_reconstruction(ni, ui_f, vi_f)

     call compute_rhs(ne,ni,rhs)

     call solve_poisson_SOR(phi, rhs, 1d-6, 5000, urf)

     call compute_gradient(Ex, Ey, -phi)

     call compute_face_velocities


     if(mod(iter,save_iter) .eq. 0) then
        call write_solution_vtk('result_'//trim(filenostr(iter))//'.vtk')
     endif

     t = t + dt
     iter = iter + 1
     print*, 'Simulation at t =', t, ', Time iterations:', iter
  end do

  print*, '--------------------------------------------------------'
  print*, 'Simulation complete at t =', t
  print*, '--------------------------------------------------------'

contains
  function filenostr(i) result(str)
    implicit none
    integer(ii), intent(in) :: i
    character(len=10) :: str
    write(str, '(i10.10)') i
  end function filenostr

end program main
