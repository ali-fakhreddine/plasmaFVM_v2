!=======================================================================
!  File       : m_dataio.f90
!  Author     : Ali Fakhreddine
!  Created    : 14-07-2025
!  Description: I/O routines for writing simulation data and grid
!               geometry in VTK format + directory management.
!=======================================================================
module m_dataio
  ! Use associations
  use m_precision
  use m_grid
  implicit none

contains

  subroutine write_point_data(unit)
    implicit none
    integer(ii), intent(in) :: unit
    integer(ii) :: npts

    ! Total number of vertices for 2D structured grid (with ghosts)
    npts = (nx+2)*(ny+2)

    write(unit,'(A,I0)') 'POINT_DATA ', npts
    ! Write registered fields below
    call write_scalar(unit, 'ne', ne)
    call write_scalar(unit, 'ni', ni)
    call write_scalar(unit, 'phi', phi)
  end subroutine write_point_data
  
  subroutine ensure_output_dir()
    implicit none
    logical(ll) :: data_dir_exists
    logical(ll) :: grid_dir_exists
    logical(ll) :: restart_dir_exists

    data_dir_exists = .FALSE.
    inquire(file='data_files', exist=data_dir_exists)
    if (.not. data_dir_exists) then
       call execute_command_line('mkdir -p data_files')
    end if

    grid_dir_exists = .FALSE.
    inquire(file='grid_files', exist=grid_dir_exists)
    if (.not. grid_dir_exists) then
       call execute_command_line('mkdir -p grid_files')
    end if

    restart_dir_exists = .FALSE.
    inquire(file='restart_files', exist=restart_dir_exists)
    if (.not. restart_dir_exists) then
       call execute_command_line('mkdir -p restart_files')
    end if

  end subroutine ensure_output_dir

  subroutine write_vtk_header(unit, title)
    implicit none
    integer(ii), intent(in) :: unit
    character(len=*), intent(in) :: title
    integer(ii) :: npts

    npts = (nx+2)*(ny+2)

    write(unit,'(A)') '# vtk DataFile Version 3.0'
    write(unit,'(A)') trim(title)
    write(unit,'(A)') 'ASCII'
    write(unit,'(A)') 'DATASET STRUCTURED_GRID'
    write(unit,'(A,I0,1X,I0,1X,I0)') 'DIMENSIONS ', nx+2, ny+2, 1
    write(unit,'(A,I0,1X,A)') 'POINTS ', npts, ' double'
  end subroutine write_vtk_header

  subroutine write_grid_points(unit)
    implicit none
    integer(ii), intent(in) :: unit
    integer(ii) :: i, j

    ! Write (nx+2)*(ny+2) vertices of grid including ghosts
    do j = 0, ny+1
       do i = 0, nx+1
          write(unit,'(3F14.6)') (i-0.5_dp)*dx, (j-0.5_dp)*dy, 0.0_dp
       end do
    end do
  end subroutine write_grid_points

  subroutine write_scalar(unit, name, field)
    implicit none
    integer(ii), intent(in) :: unit
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: field(0:nx+1,0:ny+1)
    integer(ii) :: i, j

    write(unit,'(A,1X,A,1X,A)') 'SCALARS', trim(name), 'double'
    write(unit,'(A)') 'LOOKUP_TABLE default'
    do j = 0, ny+1
       do i = 0, nx+1
          write(unit,'(E14.6E3)') field(i,j)
       end do
    end do
  end subroutine write_scalar

  subroutine write_solution_vtk(name)
    implicit none
    character(len=*), intent(in) :: name
    integer(ii) :: unit
    character(len=256) :: path

    call ensure_output_dir()
    path = trim('data_files/'//name)
    open(newunit=unit, file=path, status='replace', action='write', form='formatted')
    call write_vtk_header(unit, 'Solution data with ghosts')
    call write_grid_points(unit)
    call write_point_data(unit)
    close(unit)
  end subroutine write_solution_vtk

end module m_dataio
