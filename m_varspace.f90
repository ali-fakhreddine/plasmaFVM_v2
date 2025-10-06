!=======================================================================
!  File       : m_varspace.f90
!  Author     : Ali Fakhreddine
!  Created    : 14-07-2025
!  Description: Provides variable-space definitions and management
!               routines for grid/field arrays.
!=======================================================================
module m_varspace
  ! Use associations
  use m_precision
  implicit none

  public
  ! Grid variables
  integer(ii) :: nx, ny, nz
  real(dp) :: Lx, Ly, Lz, dx, dy, dz, dt
  real(dp), allocatable :: xc(:), yc(:), zc(:)  ! Cell-center grid coordinates
  real(dp), allocatable :: xf(:), yf(:), zf(:)  ! Cell-face grid coordinates

  ! Field variables
  real(dp) :: input_ne, input_ni, Ts
  real(dp) :: phi_L, phi_R, phi_T, phi_B
  real(dp) :: diff_e, diff_i
  real(dp), allocatable :: phi(:,:), rhs(:,:)
  real(dp), allocatable :: ue(:,:), ve(:,:), ne(:,:)
  real(dp), allocatable :: ui(:,:), vi(:,:), ni(:,:)
  real(dp), allocatable :: Ex(:,:), Ey(:,:)

  real(dp), allocatable :: ue_f(:,:), ve_f(:,:), ui_f(:,:), vi_f(:,:)
  real(dp), allocatable :: F_flux(:,:), G_flux(:,:)

contains

  subroutine allocate_variables
    implicit none

    ! Allocate grid metrics
    allocate(xc(1:nx),yc(1:ny),zc(1:nz))
    allocate(xf(0:nx),yf(0:ny),zf(0:nz))

    ! Allocate cell-centered variables
    allocate(ne(0:nx+1,0:ny+1),ni(0:nx+1,0:ny+1))
    allocate(phi(0:nx+1,0:ny+1), rhs(0:nx+1,0:ny+1))
    allocate(ue(0:nx+1,0:ny+1), ve(0:nx+1,0:ny+1))
    allocate(ui(0:nx+1,0:ny+1), vi(0:nx+1,0:ny+1))

    ! Allocate face-centered (flux) variables
    allocate(F_flux(0:nx,1:ny))
    allocate(ue_f(0:nx,1:ny))
    allocate(ui_f(0:nx,1:ny))

    allocate(G_flux(1:nx,0:ny))
    allocate(ve_f(1:nx,0:ny))
    allocate(vi_f(1:nx,0:ny))

    allocate(Ex(0:nx,1:ny))
    allocate(Ey(1:nx,0:ny))
  end subroutine allocate_variables

  subroutine initialize_variables
    implicit none

    dt = 0.0_dp
    xc = 0.0_dp; yc = 0.0_dp; zc = 0.0_dp
    xf = 0.0_dp; yf = 0.0_dp; zf = 0.0_dp

    Ts = 0.0_dp
    input_ne = 0.0_dp
    input_ni = 0.0_dp

    phi = 0.0_dp; rhs = 0.0_dp
    Ex = 0.0_dp; Ey = 0.0_dp

    F_flux = 0.0_dp
    G_flux = 0.0_dp
    ue = 0.0_dp
    ve = 0.0_dp
    ui = 0.0_dp
    vi = 0.0_dp
    ue_f = 0.0_dp
    ui_f = 0.0_dp
    ve_f = 0.0_dp
    vi_f = 0.0_dp

  end subroutine initialize_variables

end module m_varspace
