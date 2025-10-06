!=======================================================================
!  File       : m_solver.f90
!  Author     : Ali Fakhreddine
!  Created    : 16-07-2025
!  Description: Defines general numerical solver routines for field and
!               variable operations within the simulation framework.
!=======================================================================
module m_solver
  ! Use associations
  use m_precision
  use m_varspace
  use m_constants
  implicit none

contains

  pure function minmod(a,b) result(mm)
    implicit none
    real(dp), intent(in) :: a,b
    real(dp) :: mm

    if (a*b .le. 0.0_dp) then
       mm = 0.0_dp
    else
       mm = sign(1.0_dp,a) * min(abs(a), abs(b))
    endif
  end function minmod

  subroutine compute_rhs(s1, s2, rhsVal)
    implicit none
    integer(ii) :: i, j
    real(dp), intent(in) :: s1(0:nx+1,0:ny+1), s2(0:nx+1,0:ny+1)
    real(dp), intent(inout) :: rhsVal(0:nx+1,0:ny+1)
    do j = 0, ny+1
       do i = 0, nx+1
          rhsVal(i,j) = -charge*(s2(i,j) - s1(i,j))
          rhsVal(i,j) = rhsVal(i,j)/eps0
       enddo
    enddo

  end subroutine compute_rhs

  subroutine compute_face_velocities
    implicit none
    integer(ii) :: i, j
    real(dp) :: n_face

    ! Face velocities in the x-direction
    n_face = 0.0_dp
    do j = 1, ny
       do i = 0, nx
          ! Drift contribution
          ue_f(i,j) = mu_e * Ex(i,j)
          ui_f(i,j) = mu_i * Ex(i,j)

          ! Diffusion contribution
          n_face = 0.5_dp*(ne(i+1,j) + ne(i,j))
          ue_f(i,j) = ue_f(i,j) - diff_e * (ne(i+1,j)-ne(i,j)) / (dx * max(n_face,1.0e-16_dp))
          n_face = 0.5_dp*(ni(i+1,j) + ni(i,j))
          ui_f(i,j) = ui_f(i,j) - diff_i * (ni(i+1,j)-ni(i,j)) / (dx * max(n_face,1.0e-16_dp))

       enddo
    enddo

    ! Face velocities in the y-direction
    n_face = 0.0_dp
    do j = 0, ny
       do i = 1, nx
          ! Drift contribution
          ve_f(i,j) = mu_e * Ey(i,j)
          vi_f(i,j) = mu_i * Ey(i,j)

          ! Diffusion contribution
          n_face = 0.5_dp*(ne(i,j+1) + ne(i,j))
          ve_f(i,j) = ve_f(i,j) - diff_e * (ne(i,j+1)-ne(i,j)) / (dy * max(n_face,1.0e-16_dp))
          n_face = 0.5_dp*(ni(i,j+1) + ni(i,j))
          vi_f(i,j) = vi_f(i,j) - diff_i * (ni(i,j+1)-ni(i,j)) / (dy * max(n_face,1.0e-16_dp))
       enddo
    enddo
  end subroutine compute_face_velocities

  subroutine advance_conserved_quantity_upwind(cq, u_f, v_f)
    implicit none
    integer(ii) :: i, j
    real(dp), intent(inout) :: cq(0:nx+1,0:ny+1) ! cq = conserved quantity
    real(dp), intent(inout) :: u_f(0:nx,1:ny), v_f(1:nx,0:ny) ! face velocities
    real(dp) :: factor

    factor = dt/(dx * dy)
    F_flux = 0.0_dp
    G_flux = 0.0_dp

    ! F(i+1/2) = u(i+1/2) * n(upwind) * dy
    ! F(i-1/2) = u(i-1/2) * n(upwind) * dy
    ! G(j+1/2) = v(j+1/2) * n(upwind) * dx
    ! G(j+1/2) = v(j-1/2) * n(upwind) * dx

    do j = 1, ny
       do i = 0, nx
          if(u_f(i,j) .ge. 0) then
             F_flux(i,j) = cq(i,j) * u_f(i,j) * dy
          else
             F_flux(i,j) = cq(i+1,j) * u_f(i,j) * dy
          endif

          if(i .eq. 0 .or. i .eq. nx) F_flux(i,j) = 0.0_dp
       enddo
    enddo

    do j = 0, ny
       do i = 1, nx
          if(v_f(i,j) .ge. 0) then
             G_flux(i,j) = cq(i,j) * v_f(i,j) * dx
          else
             G_flux(i,j) = cq(i,j+1) * v_f(i,j) * dx
          endif
          if(j .eq. 0 .or. j .eq. ny) G_flux(i,j) = 0.0_dp
       enddo
    enddo

    do j = 1, ny
       do i = 1, nx
          cq(i,j) = cq(i,j) - factor * &
               (F_flux(i,j) - F_flux(i-1,j) + G_flux(i,j) - G_flux(i,j-1)) ! divergence 
       enddo
    enddo

    ! Update boundaries 
    do i = 0, nx+1
       cq(i,0) = cq(i,1)
       cq(i,ny+1) = cq(i,ny)
    end do
    do j = 0, ny+1
       cq(0,j) = cq(1,j)
       cq(nx+1,j) = cq(nx,j)
    end do

  end subroutine advance_conserved_quantity_upwind

  subroutine advance_conserved_quantity_MUSCL_reconstruction(cq, u_f, v_f)
    implicit none
    integer(ii) :: i, j
    real(dp), intent(inout) :: cq(0:nx+1,0:ny+1) ! cq = conserved quantity
    real(dp), intent(inout) :: u_f(0:nx,1:ny), v_f(1:nx,0:ny) ! face velocities
    real(dp) :: factor, dcq_L, dcq_R, cq_L, cq_R, slope

    factor = dt/(dx * dy)
    F_flux = 0.0_dp
    G_flux = 0.0_dp
    slope  = 0.0_dp
    dcq_L  = 0.0_dp; dcq_R = 0.0_dp
    cq_L   = 0.0_dp; cq_R = 0.0_dp

    do j = 1, ny
       do i = 0, nx

          ! Fall back to upwind at the boundaries
          if(i .eq. 0 .or. i .eq. nx) then
             cq_L = cq(i,j)
             cq_R = cq(i+1,j)

             if (u_f(i,j) .ge. 0.0_dp) then
                F_flux(i,j) = cq_L * u_f(i,j) * dy
             else
                F_flux(i,j) = cq_R * u_f(i,j) * dy
             endif
          else

             ! Reconstucting left state
             dcq_L = cq(i,j) - cq(i-1,j)
             dcq_R = cq(i+1,j) - cq(i,j)
             slope = minmod(dcq_L, dcq_R)
             cq_L = cq(i,j) + 0.5 * slope

             !Reconstructing right state
             dcq_L = cq(i+1,j) - cq(i,j)
             dcq_R = cq(i+2,j) - cq(i+1,j)
             slope = minmod(dcq_L, dcq_R)
             cq_R = cq(i+1,j) - 0.5 * slope

             ! Upwind flux using reconstructed states
             if (u_f(i,j) .ge. 0.0_dp) then
                F_flux(i,j) = cq_L * u_f(i,j) * dy
             else
                F_flux(i,j) = cq_R * u_f(i,j) * dy
             endif
          endif

          ! To mimic closed box
          if(i .eq. 0 .or. i .eq. nx) F_flux(i,j) = 0.0_dp

       enddo
    enddo

    do j = 0, ny
       do i = 1, nx

          ! Fall back to upwind at the boundaries
          if(j .eq. 0 .or. j .eq. ny) then
             cq_L = cq(i,j)
             cq_R = cq(i,j+1)

             if (v_f(i,j) .ge. 0.0_dp) then
                G_flux(i,j) = cq_L * v_f(i,j) * dx
             else
                G_flux(i,j) = cq_R * v_f(i,j) * dx
             endif
          else

             ! Reconstucting left state
             dcq_L = cq(i,j) - cq(i,j-1)
             dcq_R = cq(i,j+1) - cq(i,j)
             slope = minmod(dcq_L, dcq_R)
             cq_L = cq(i,j) + 0.5 * slope

             !Reconstructing right state
             dcq_L = cq(i,j+1) - cq(i,j)
             dcq_R = cq(i,j+2) - cq(i,j+1)
             slope = minmod(dcq_L, dcq_R)
             cq_R = cq(i,j+1) - 0.5 * slope

             ! Upwind flux using reconstructed states
             if (v_f(i,j) .ge. 0.0_dp) then
                G_flux(i,j) = cq_L * v_f(i,j) * dx
             else
                G_flux(i,j) = cq_R * v_f(i,j) * dx
             endif
          endif

       enddo
    enddo

    do j = 1, ny
       do i = 1, nx
          cq(i,j) = cq(i,j) - factor * &
               (F_flux(i,j) - F_flux(i-1,j) + G_flux(i,j) - G_flux(i,j-1)) ! divergence 
       enddo
    enddo

    ! Update boundaries 
    do i = 0, nx+1
       cq(i,0) = cq(i,1)
       cq(i,ny+1) = cq(i,ny)
    end do
    do j = 0, ny+1
       cq(0,j) = cq(1,j)
       cq(nx+1,j) = cq(nx,j)
    end do

  end subroutine advance_conserved_quantity_MUSCL_reconstruction

  subroutine solve_poisson_SOR(f, rhsVal, tol, max_iter, omega)
    implicit none
    real(dp), intent(inout) :: f(0:nx+1,0:ny+1)
    real(dp), intent(in)    :: rhsVal(0:nx+1,0:ny+1)
    real(dp), intent(in)    :: tol, omega
    integer(ii), intent(in) :: max_iter
    integer(ii) :: i, j, iter
    real(dp) :: dx2, dy2, denom, f_old, frac
    real(dp) :: diff, max_diff

    dx2   = dx*dx
    dy2   = dy*dy
    denom = 2.0*(dx2 + dy2)
    frac    = omega/denom

    do iter = 1, max_iter

       max_diff = 0.0_dp

       ! Single lexicographic sweep
       do j = 1, ny
          do i = 1, nx
             f_old    = f(i,j)
             f(i,j) = (1.0-omega)*f_old + frac * ( &
                  (f(i+1,j) + f(i-1,j))*dy2 + &
                  (f(i,j+1) + f(i,j-1))*dx2 - &
                  dx2*dy2*rhsVal(i,j) )
             diff = abs(f(i,j) - f_old)
             if (diff > max_diff) max_diff = diff
          end do
       end do

       ! left/right 
       f(0,    1:ny) = phi_L
       f(nx+1, 1:ny) = phi_R
       ! top/bottom
       do i = 0, nx+1
          f(i,0) = f(i,1)
          f(i,ny+1) = f(i,  ny)
       end do

       if (max_diff < tol) exit
    end do
    print*, '-----------------------------------------------------------------------------'
    print*, 'Poisson SOR: iterations =', iter, 'residual =', max_diff
  end subroutine solve_poisson_SOR

  subroutine compute_gradient(fx, fy, f)
    implicit none
    integer(ii) :: i, j
    real(dp), intent(inout) :: fx(0:nx,1:ny), fy(1:nx,0:ny)
    real(dp), intent(in) :: f(0:nx+1,0:ny+1)

    do j = 1, ny
       do i = 0, nx
          fx(i,j) = (f(i+1,j) - f(i,j))/dx
       end do
    end do

    do j = 0, ny
       do i = 1, nx
          fy(i,j) = (f(i,j+1) - f(i,j))/dy
       end do
    end do

  end subroutine compute_gradient

  subroutine compute_velocity
    implicit none
    integer(ii) :: i, j
    !===============================
    ! Interior: compute center velocities from E-field
    !===============================
    do j = 1, ny
       do i = 1, nx

          ! Drift contribution
          ue(i,j) = mu_e * 0.5_dp * (Ex(i,j) + Ex(i-1,j))
          ve(i,j) = mu_e * 0.5_dp * (Ey(i,j) + Ey(i,j-1))
          ui(i,j) = mu_i * 0.5_dp * (Ex(i,j) + Ex(i-1,j))
          vi(i,j) = mu_i * 0.5_dp * (Ey(i,j) + Ey(i,j-1))

       end do
    end do

    call apply_symmetry_bc_velocity(ue, ve)
    call apply_symmetry_bc_velocity(ui, vi)

  end subroutine compute_velocity

  subroutine apply_symmetry_bc_velocity(u, v)
    implicit none
    real(dp), intent(inout) :: u(0:nx+1, 0:ny+1)
    real(dp), intent(inout) :: v(0:nx+1, 0:ny+1)
    integer :: i, j

    ! Left and right boundaries
    do j = 1, ny
       u(0,j)     = 0.0_dp
       u(nx+1,j)  = 0.0_dp
       v(0,j)     = v(1,j)
       v(nx+1,j)  = v(nx,j)
    end do

    ! Bottom and top boundaries
    do i = 1, nx
       v(i,0)     = 0.0_dp                ! normal
       v(i,ny+1)  = 0.0_dp
       u(i,0)     = u(i,1)                ! tangential
       u(i,ny+1)  = u(i,ny)
    end do

    ! Corner extrapolation
    u(0,0)       = 0.0_dp
    u(0,ny+1)    = 0.0_dp
    u(nx+1,0)    = 0.0_dp
    u(nx+1,ny+1) = 0.0_dp

    v(0,0)       = v(1,1)
    v(0,ny+1)    = v(1,ny)
    v(nx+1,0)    = v(nx,1)
    v(nx+1,ny+1) = v(nx,ny)
  end subroutine apply_symmetry_bc_velocity

end module m_solver
