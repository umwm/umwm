module umwm_grid
! Horizontal grid geometry, masks, remapping, and partition metadata.

#ifdef MPI
use mpi
#endif

use umwm_config, only: config_type
use umwm_constants, only: dr, pi, r_earth, twopi
use umwm_spectrum, only: spectrum_type

implicit none

private
public :: grid_type, input_grid_problem

real, parameter :: corner_tolerance = 1e-3 ! [deg] of the corners of an input file

type :: grid_type
  integer :: mm = 0
  integer :: nm = 0
  integer :: im = 0
  integer :: imm = 0

  integer :: istart = 0
  integer :: iend = 0
  integer :: iistart = 0
  integer :: iiend = 0

  integer :: first_col_len = 0
  integer :: last_col_len = 0
  integer :: ilen = 0
  integer :: im_mod = 0
  character :: remap_dir = 'v'

  integer, allocatable :: iw(:), ie(:), is(:), in(:)
  integer, allocatable :: iiw(:), iie(:), iis(:), iin(:)
  integer, allocatable :: i_exchange_indices(:)
  integer, allocatable :: mi(:), ni(:)
  integer, allocatable :: ii(:,:), mask(:,:), nproc_out(:,:)

  integer, allocatable :: istart_all(:), iend_all(:), ilen_all(:)
  integer, allocatable :: iistart_all(:), iiend_all(:)

  real, allocatable :: cos_curv(:), sin_curv(:) ! of the grid rotation, at all cells
  real, allocatable :: cth_curv(:,:), sth_curv(:,:) ! cell centers
  real, allocatable :: cth_e(:,:), cth_w(:,:), sth_n(:,:), sth_s(:,:) ! face normals

  real, allocatable :: ar_2d(:,:), curv(:,:)
  real, allocatable :: d_2d(:,:), dlon(:,:), dlat(:,:)
  real, allocatable :: dx_2d(:,:), dy_2d(:,:)
  real, allocatable :: lat(:,:), lon(:,:), x(:,:), y(:,:)

  real, allocatable :: ar(:), d(:), dx(:), dy(:)
  real, allocatable :: dxn(:), dxs(:), dyw(:), dye(:)
  real, allocatable :: oneovar(:), oneovdx(:), oneovdy(:)
  real, allocatable :: kappa_x(:), kappa_y(:) ! geodesic curvature of the parallels [1/m]

contains
  procedure :: initialize
  procedure :: initialize_direction_projection
  procedure :: advection_time_step
  procedure :: to_grid_frame
  procedure :: print_diagnostics
  procedure :: finalize
  procedure :: remap_i2mn
  procedure :: remap_mn2i
  procedure, private :: allocate_native
  procedure, private :: define_grid
  procedure, private :: define_masks
  procedure, private :: partition
  procedure, private :: allocate_remapped
  procedure, private :: remap
end type grid_type

contains

subroutine initialize(self, config, stat)
  class(grid_type), intent(inout) :: self
  type(config_type), intent(in) :: config
  integer, intent(out), optional :: stat

  if (present(stat)) stat = 0
  call self % allocate_native(config)
  call self % define_grid(config)
  call self % define_masks(config)
  ! East is undefined at a geographic pole. Check the full mask on every
  ! rank before partitioning, allowing poles in the inactive boundary rows.
  if (any(self % mask == 1 .and. abs(self % lat) >= 90.)) then
    if (.not. present(stat)) error stop 'umwm: active grid latitudes must be strictly between -90 and 90 degrees'
    stat = 1
    call self % finalize()
    return
  end if
  call self % partition(config)
  call self % allocate_remapped()
  call self % remap(config)

end subroutine initialize


subroutine print_diagnostics(self)
  use umwm_env, only: nproc
#ifdef MPI
  use umwm_env, only: mpisize
#endif

  class(grid_type), intent(in) :: self
#ifdef MPI
  integer :: nn
#endif

  if (nproc /= 0) return

  write(*,fmt=101) 'umwm: grid: dx min/max/mean [m]:     ', &
                  minval(self % dx_2d), maxval(self % dx_2d), &
                  sum(self % dx_2d) / (self % mm * self % nm)
  write(*,fmt=101) 'umwm: grid: dy min/max/mean [m]:     ', &
                  minval(self % dy_2d), maxval(self % dy_2d), &
                  sum(self % dy_2d) / (self % mm * self % nm)
  write(*,fmt=101) 'umwm: grid: area min/max/mean [m^2]: ', &
                  minval(self % ar_2d), maxval(self % ar_2d), &
                  sum(self % ar_2d) / (self % mm * self % nm)

  write(unit=*,fmt=302) self % imm
  write(unit=*,fmt=303) self % imm - self % im, &
                        float(self % imm - self % im) / float(self % imm) * 100.
  write(unit=*,fmt=304) self % im, float(self % im) / float(self % imm) * 100.
  write(unit=*,fmt=305) minval(self % d_2d, self % mask == 1)
  write(unit=*,fmt=306) maxval(self % d_2d, self % mask == 1)

#ifdef MPI
  if (allocated(self % ilen_all)) then
    write(*,fmt='(a)') 'umwm: partition: tiling summary:'
    write(*,fmt='(a)') '+---------+------------+----------------+----------------+'
    write(*,fmt='(a)') '|  nproc  |    ilen    |     istart     |      iend      |'
    write(*,fmt='(a)') '+---------+------------+----------------+----------------+'
    do nn = 0, mpisize - 1
      write(*,fmt=307) nn, self % ilen_all(nn), self % istart_all(nn), self % iend_all(nn)
    end do

    write(*,fmt='(a)') '+---------+------------+----------------+----------------+'
  end if

  if (allocated(self % iistart_all)) then
    write(*,fmt='(a)') 'umwm: remap: tiling with halo summary:'
    write(*,fmt='(a)') '+---------+------------+----------------+----------------+'
    write(*,fmt='(a)') '|  nproc  |   iilen    |    iistart     |     iiend      |'
    write(*,fmt='(a)') '+---------+------------+----------------+----------------+'
    do nn = 0, mpisize - 1
      write(*,fmt=310) nn, self % iiend_all(nn) - self % iistart_all(nn) + 1, &
                        self % iistart_all(nn), self % iiend_all(nn)
    end do

    write(*,fmt='(a)') '+---------+------------+----------------+----------------+'
  end if
#endif

  101 format(a,3(f15.2,1x))
  302 format('umwm: masks: total number of grid points: ',i9)
  303 format('umwm: masks: number of land points:       ',i9,', ',f5.1,'%')
  304 format('umwm: masks: number of sea points:        ',i9,', ',f5.1,'%')
  305 format('umwm: masks: shallowest point:            ',f9.3,' meters')
  306 format('umwm: masks: deepest point:               ',f9.3,' meters')
#ifdef MPI
  307 format('| ',i7,' | ',i10,' | ',2(i14,' | '))
  310 format('| ',i7,' | ',i10,' | ',2(i14,' | '))
#endif

end subroutine print_diagnostics


subroutine allocate_native(self, config)
  class(grid_type), intent(inout) :: self
  type(config_type), intent(in) :: config

  self % mm = config % mm
  self % nm = config % nm

  allocate(self % ar_2d(self % mm,self % nm))
  allocate(self % curv(self % mm,self % nm))
  allocate(self % d_2d(self % mm,self % nm), self % dx_2d(self % mm,self % nm), &
           self % dy_2d(self % mm,self % nm))
  allocate(self % dlon(self % mm,self % nm), self % dlat(self % mm,self % nm))
  allocate(self % ii(self % mm,self % nm))
  allocate(self % lat(self % mm,self % nm), self % lon(self % mm,self % nm))
  allocate(self % x(self % mm,self % nm), self % y(self % mm,self % nm))
  allocate(self % mask(self % mm,self % nm))
  allocate(self % nproc_out(self % mm,self % nm))
  self % nproc_out = 0

end subroutine allocate_native


subroutine allocate_remapped(self)
  class(grid_type), intent(inout) :: self

  allocate(self % iw(self % imm), self % ie(self % imm), &
           self % is(self % imm), self % in(self % imm))
  allocate(self % iiw(self % imm), self % iie(self % imm), &
           self % iis(self % imm), self % iin(self % imm))
  allocate(self % mi(self % imm), self % ni(self % imm))
  allocate(self % cos_curv(self % imm), self % sin_curv(self % imm))

  allocate(self % ar(self % istart:self % iend))
  allocate(self % d(self % imm), self % dx(self % imm), self % dy(self % imm))
  allocate(self % dxs(self % istart:self % iend), self % dxn(self % istart:self % iend))
  allocate(self % dyw(self % istart:self % iend), self % dye(self % istart:self % iend))
  allocate(self % oneovar(self % istart:self % iend), &
           self % oneovdx(self % istart:self % iend), &
           self % oneovdy(self % istart:self % iend))
  allocate(self % kappa_x(self % istart:self % iend), self % kappa_y(self % istart:self % iend))

end subroutine allocate_remapped


subroutine define_grid(self, config)
! Defines grid spacing and grid cell areas.
  use netcdf
  use umwm_env, only: nproc
  use umwm_util, only: distance_haversine, raiseexception

  class(grid_type), intent(inout) :: self
  type(config_type), intent(in) :: config
  logical :: loniscontinuous ! not initialized in the declaration, which would save it

  integer :: m, n
  integer :: ncid, varid, stat
  character(:), allocatable :: grid_path

  real, allocatable :: abscoslat(:,:), lon_tmp(:,:), rotx(:,:), roty(:,:)
  real, allocatable :: rlon(:,:), rlat(:,:)

  if (config % gridfromfile .or. config % lonlat_grid()) then

  if (config % gridfromfile) then

    grid_path = config % input_path('umwm.gridtopo')
    stat = nf90_open(grid_path, nf90_nowrite, ncid)

    if (stat /= 0) then

      if (nproc == 0) then
        call raiseexception('warning', 'grid', config % input_path('umwm.gridtopo') &
                            // ' not found; trying ' // config % input_path('umwm.grid'))
      end if

      grid_path = config % input_path('umwm.grid')
      stat = nf90_open(grid_path, nf90_nowrite, ncid)

      if (stat /= 0) then

        if (nproc == 0) then
          call raiseexception('abort', 'grid', config % input_path('umwm.grid') &
                              // ' not found. make sure input files are in place')
        end if

        stop

      end if

    end if

    call check_input_size(ncid, grid_path, 'lon', self % mm, self % nm)
    call grid_nc_check(nf90_inq_varid(ncid, 'lon', varid))
    call grid_nc_check(nf90_get_var(ncid, varid, self % lon))
    call grid_nc_check(nf90_inq_varid(ncid, 'lat', varid))
    call grid_nc_check(nf90_get_var(ncid, varid, self % lat))
    call grid_nc_check(nf90_close(ncid))

  else

    ! a regular lon-lat grid from the namelist, as made by umwm_gridgen:
    ! longitudes in [-180, 180), latitudes increasing with n
    do n = 1, self % nm
      do m = 1, self % mm
        self % lon(m,n) = modulo(config % lon0 + (m - 1) * config % dlon + 180., 360.) - 180.
        self % lat(m,n) = config % lat0 + (n - 1) * config % dlat
      end do
    end do

  end if

    allocate(abscoslat(self % mm,self % nm), lon_tmp(self % mm,self % nm), &
             rotx(self % mm,self % nm), roty(self % mm,self % nm))
    allocate(rlon(self % mm,self % nm), rlat(self % mm,self % nm))

    ! figure out if longitude field is continuous:
    loniscontinuous = .not. (minval(self % lon) < -175 .and. maxval(self % lon) > 175)

    lon_tmp = self % lon

    ! store original lon array before modifying:
    if (.not. loniscontinuous) where(self % lon < 0) self % lon = self % lon + 360

    do n = 1, self % nm
      do m = 2, self % mm - 1
        self % dlon(m,n) = 0.5 * (self % lon(m+1,n) - self % lon(m-1,n))
      end do
    end do

    self % dlon(1,:) = 2 * self % dlon(2,:) - self % dlon(3,:)
    self % dlon(self % mm,:) = 2 * self % dlon(self % mm-1,:) - self % dlon(self % mm-2,:)

    do n = 2, self % nm - 1
      do m = 1, self % mm
        self % dlat(m,n) = 0.5 * (self % lat(m,n+1) - self % lat(m,n-1))
      end do
    end do
    self % dlat(:,1) = 2 * self % dlat(:,2) - self % dlat(:,3)
    self % dlat(:,self % nm) = 2 * self % dlat(:,self % nm-1) - self % dlat(:,self % nm-2)

    abscoslat = abs(cos(dr * self % lat))

    ! revert to original lon array:
    self % lon = lon_tmp

    rlon = self % lon * twopi / 360.
    rlat = self % lat * twopi / 360.

    ! the edges of the cells are midway in longitude along the shorter arc,
    ! also across the dateline
    do n = 1, self % nm
      do m = 2, self % mm - 1
        self % dx_2d(m,n) = r_earth * distance_haversine(lon_midpoint(rlon(m-1,n), rlon(m  ,n)), &
                                                         lon_midpoint(rlon(m  ,n), rlon(m+1,n)), &
                                                         0.5 * (rlat(m-1,n) + rlat(m  ,n)), &
                                                         0.5 * (rlat(m  ,n) + rlat(m+1,n)))
      end do
    end do

    self % dx_2d(1,:) = 2 * self % dx_2d(2,:) - self % dx_2d(3,:)
    self % dx_2d(self % mm,:) = 2 * self % dx_2d(self % mm-1,:) - self % dx_2d(self % mm-2,:)

    do n = 2, self % nm - 1
      do m = 1, self % mm
        self % dy_2d(m,n) = r_earth * distance_haversine(lon_midpoint(rlon(m,n-1), rlon(m,n  )), &
                                                         lon_midpoint(rlon(m,n  ), rlon(m,n+1)), &
                                                         0.5 * (rlat(m,n-1) + rlat(m,n  )), &
                                                         0.5 * (rlat(m,n  ) + rlat(m,n+1)))
      end do
    end do

    self % dy_2d(:,1) = 2 * self % dy_2d(:,2) - self % dy_2d(:,3)
    self % dy_2d(:,self % nm) = 2 * self % dy_2d(:,self % nm-1) - self % dy_2d(:,self % nm-2)

    ! Grid rotation: the angle of east anti-clockwise from the grid x axis
    ! at the cell centers, which projects the wave directions, anti-clockwise
    ! from east, onto the grid axes. It is zero on a lon-lat grid, whose x
    ! lines are the parallels. The turning of the waves along great circles
    ! relative to east is in the refraction (kappa_x and kappa_y).
    self % curv = 0
    do n = 1, self % nm
      do m = 2, self % mm - 1
        self % curv(m,n) = grid_rotation(rlon(m-1,n), rlat(m-1,n), rlat(m,n), &
                                         rlon(m+1,n), rlat(m+1,n))
      end do
    end do

    if (config % isglobal) then
      m = self % mm
      self % curv(1,:) = grid_rotation(rlon(m,:), rlat(m,:), rlat(1,:), rlon(2,:), rlat(2,:))
      self % curv(m,:) = grid_rotation(rlon(m-1,:), rlat(m-1,:), rlat(m,:), rlon(1,:), rlat(1,:))
    else
      self % curv(1,:) = self % curv(2,:)
      self % curv(self % mm,:) = self % curv(self % mm-1,:)
    end if

    deallocate(abscoslat, lon_tmp, rotx, roty, rlon, rlat)

  else ! use constant value from namelist

    self % dx_2d = config % delx
    self % dy_2d = config % dely

    self % curv = 0

    self % lon = 0
    self % lat = 0
    self % dlon = 0
    self % dlat = 0

    self % x(1,:) = 0
    do m = 2, self % mm
      self % x(m,:) = self % x(m-1,:) + 0.5 * (self % dx_2d(m-1,:) + self % dx_2d(m,:))
    end do

    self % y(:,1) = 0
    do n = 2, self % nm
      self % y(:,n) = self % y(:,n-1) + 0.5 * (self % dy_2d(:,n-1) + self % dy_2d(:,n))
    end do

  end if

  if (config % topofromfile) then ! read depth field from file

    call grid_nc_check(nf90_open(config % input_path('umwm.gridtopo'), nf90_nowrite, ncid))
    call check_input_size(ncid, config % input_path('umwm.gridtopo'), 'z', self % mm, self % nm)
    call grid_nc_check(nf90_inq_varid(ncid, 'z', varid))
    call grid_nc_check(nf90_get_var(ncid, varid, self % d_2d))
    call grid_nc_check(nf90_close(ncid))

  else ! use constant value from namelist

    self % d_2d = config % dpt

  end if

  ! compute cell areas and reciprocals:
  self % ar_2d = self % dx_2d * self % dy_2d

end subroutine define_grid


subroutine define_masks(self, config)
! Defines landmasks.

  class(grid_type), intent(inout) :: self
  type(config_type), intent(in) :: config

  ! set masks:
  if (config % topofromfile) then

    ! set initial seamask everywhere:
    self % mask = 1

    ! set up boundary points:
    self % mask(:,1) = 0
    self % mask(:,self % nm) = 0

    ! close e and w edges if limited area:
    if (.not. config % isglobal) then
      self % mask(1,:) = 0
      self % mask(self % mm,:) = 0
    end if

    ! set land mask where depth is non-negative, and then set depth to dmin:
    where(self % d_2d >= 0)
      self % mask = 0
      self % d_2d = config % dmin
    endwhere

    ! make depths positive and limit to dmin:
    self % d_2d = abs(self % d_2d)
    where(self % d_2d < config % dmin) self % d_2d = config % dmin

  else

    ! set initial mask everywhere:
    self % mask = 1

    ! set up boundary points
    self % mask(:,1) = 0
    self % mask(:,self % nm) = 0

    ! close e and w edges if limited area:
    if (.not. config % isglobal) then
      self % mask(1,:) = 0
      self % mask(self % mm,:) = 0
    end if

    where(self % mask == 0) self % d_2d = config % dmin

  end if

  ! calculate the upper index for 1-d arrays:
  self % im = count(self % mask == 1)
  self % imm = self % mm * self % nm

end subroutine define_masks


subroutine partition(self, config)
! Partitions the domain for parallel computation.
#ifdef MPI
  use umwm_env, only: mpisize, nproc
#endif

  class(grid_type), intent(inout) :: self
  type(config_type), intent(in) :: config

#ifdef MPI
  integer :: ierr, nn
#ifdef ESMF
  integer :: i, m, n
#endif
#endif

  if (config % isglobal) continue

#ifndef MPI
  self % istart = 1
  self % iend = self % im
  self % iistart = self % istart
  self % iiend = self % iend
  self % ilen = self % iend - self % istart + 1
#else

  allocate(self % istart_all(0:mpisize-1), self % iend_all(0:mpisize-1), &
           self % ilen_all(0:mpisize-1))

  ! find out what is the length of my part:
  self % im_mod = mod(self % im, mpisize)
  if (self % im_mod == 0) then
    self % ilen = self % im / mpisize
    self % istart = nproc * self % ilen + 1
    self % iend = self % istart + self % ilen - 1
  else
    self % ilen = floor(float(self % im) / float(mpisize))
    self % istart = nproc * self % ilen + 1
    self % iend = self % istart + self % ilen - 1
    do nn = 1, self % im_mod
      if (nproc == nn - 1) self % ilen = self % ilen + 1
    end do
  end if

  ! adjust start/end boundaries:
  if (nproc < self % im_mod) then
    if (nproc == 0) then
      self % iend = self % iend + 1
    else
      self % istart = self % istart + nproc
      self % iend = self % iend + nproc + 1
    end if
  else
    self % istart = self % istart + self % im_mod
    self % iend = self % istart + self % ilen - 1
  end if

  ! Which direction for remapping? (matters only in parallel or global mode)
  if (self % mm >= self % nm) then
    self % remap_dir = 'v'
  else
    self % remap_dir = 'h'
  end if

  if (config % isglobal) self % remap_dir = 'v'

  ! The code below adjusts the start and end indices of each tile
  ! because currently ESMF DEBlockList accepts only regular rectangular
  ! domains.

#ifdef ESMF
  if (self % remap_dir == 'h') then ! row-major remapping

    ! adjust ends first:
    i = 0
    outer1: do n = 1, self % nm
      inner1: do m = 1, self % mm
        if (self % mask(m,n) == 1) i = i + 1
        if (i == self % iend .and. m /= self % mm) then
          self % iend = self % iend + count(self % mask(m+1:self % mm,n) == 1)
          exit outer1
        end if
      end do inner1
    end do outer1

    ! now adjust beginnings (all but proc 0):
    if (nproc /= 0) then
      i = 0
      outer2: do n = 1, self % nm
        inner2: do m = 1, self % mm
          if (self % mask(m,n) == 1) i = i + 1
          if (i == self % istart .and. m /= 1 .and. count(self % mask(1:m-1,n) == 1) > 0) then
            self % istart = self % istart + count(self % mask(m:self % mm,n) == 1)
            exit outer2
          end if
        end do inner2
      end do outer2
    end if

  else if (self % remap_dir == 'v') then ! column-major remapping

    ! adjust ends first:
    i = 0
    outer3: do m = 1, self % mm
      inner3: do n = 1, self % nm
        if (self % mask(m,n) == 1) i = i + 1
        if (i == self % iend .and. n /= self % nm) then
          self % iend = self % iend + count(self % mask(m,n+1:self % nm) == 1)
          exit outer3
        end if
      end do inner3
    end do outer3

    ! now adjust beginnings (all but proc 0):
    if (nproc /= 0) then
      i = 0
      outer4: do m = 1, self % mm
        inner4: do n = 1, self % nm
          if (self % mask(m,n) == 1) i = i + 1
          if (i == self % istart .and. n /= 1 .and. count(self % mask(m,1:n-1) == 1) > 0) then
            self % istart = self % istart + count(self % mask(m,n:self % nm) == 1)
            exit outer4
          end if
        end do inner4
      end do outer4
    end if

  end if

  ! adjust tile length:
  self % ilen = self % iend - self % istart + 1

#endif

  ! gather tile mpisize information to root process:
  call mpi_gather(self % istart, 1, MPI_INTEGER, self % istart_all, 1, MPI_INTEGER, &
                  0, MPI_COMM_WORLD, ierr)
  call mpi_gather(self % iend, 1, MPI_INTEGER, self % iend_all, 1, MPI_INTEGER, &
                  0, MPI_COMM_WORLD, ierr)
  call mpi_gather(self % ilen, 1, MPI_INTEGER, self % ilen_all, 1, MPI_INTEGER, &
                  0, MPI_COMM_WORLD, ierr)

#endif

end subroutine partition


subroutine remap(self, config)
! Remaps two-dimensional arrays into one-dimensional arrays while leaving
! out land points, assigns neighboring points, and builds halo metadata.
#ifdef MPI
  use umwm_env, only: mpisize, nproc
#endif

  class(grid_type), intent(inout) :: self
  type(config_type), intent(in) :: config
  integer :: i, m, n

#ifdef MPI
  integer :: ierr, nn
  integer :: counter, itemp
  integer, dimension(:), allocatable :: n_exchange_indices
  logical :: narrow
#endif

  ! in serial mode this does not matter, but we must pick one:
#ifndef MPI
  self % remap_dir = 'v'
#endif

  ! first construct (m,n)->(i) transformation:
  self % ii = 0
  i = 0
  if (self % remap_dir == 'h') then ! column-major

    ! sea points:
    do n = 1, self % nm
      do m = 1, self % mm
        if (self % mask(m,n) == 1) then
          i = i + 1
          self % ii(m,n) = i
          self % dx(i) = self % dx_2d(m,n)
          self % dy(i) = self % dy_2d(m,n)
          self % d(i) = self % d_2d(m,n)
        end if
      end do
    end do

    ! land points:
    do n = 1, self % nm
      do m = 1, self % mm
        if (self % mask(m,n) == 0) then
          i = i + 1
          self % ii(m,n) = i
          self % dx(i) = self % dx_2d(m,n)
          self % dy(i) = self % dy_2d(m,n)
          self % d(i) = self % d_2d(m,n)
        end if
      end do
    end do

  else if (self % remap_dir == 'v') then ! row-major

    ! sea points:
    do m = 1, self % mm
      do n = 1, self % nm
        if (self % mask(m,n) == 1) then
          i = i + 1
          self % ii(m,n) = i
          self % dx(i) = self % dx_2d(m,n)
          self % dy(i) = self % dy_2d(m,n)
          self % d(i) = self % d_2d(m,n)
        end if
      end do
    end do

    ! land points:
    do m = 1, self % mm
      do n = 1, self % nm
        if (self % mask(m,n) == 0) then
          i = i + 1
          self % ii(m,n) = i
          self % dx(i) = self % dx_2d(m,n)
          self % dy(i) = self % dy_2d(m,n)
          self % d(i) = self % d_2d(m,n)
        end if
      end do
    end do

  else

    stop 'umwm: remap: error - remap_dir must be ''h'' or ''v'''

  end if

  ! now construct (i)->(m,n) transformation:
  self % mi = 0
  self % ni = 0
  do n = 1, self % nm
    do m = 1, self % mm
      i = self % ii(m,n)
      self % mi(i) = m
      self % ni(i) = n
    end do
  end do

  ! the grid rotation at all cells, for the vectors (see to_grid_frame):
  do i = 1, self % imm
    self % cos_curv(i) = cos(self % curv(self % mi(i), self % ni(i)))
    self % sin_curv(i) = sin(self % curv(self % mi(i), self % ni(i)))
  end do

  ! neighboring point indices for advection and refraction:
  self % is = 0
  self % in = 0
  self % iw = 0
  self % ie = 0
  do n = 2, self % nm - 1
    do m = 2, self % mm - 1
      i = self % ii(m,n)
      self % is(i) = self % ii(m,n-1)
      self % in(i) = self % ii(m,n+1)
      self % iw(i) = self % ii(m-1,n)
      self % ie(i) = self % ii(m+1,n)
    end do
  end do

  ! adjust periodic boundary:
  if (config % isglobal) then
    do n = 2, self % nm - 1

      self % is(self % ii(1,n)) = self % ii(1,n-1)
      self % in(self % ii(1,n)) = self % ii(1,n+1)
      self % iw(self % ii(1,n)) = self % ii(self % mm,n)
      self % ie(self % ii(1,n)) = self % ii(2,n)

      self % is(self % ii(self % mm,n)) = self % ii(self % mm,n-1)
      self % in(self % ii(self % mm,n)) = self % ii(self % mm,n+1)
      self % iw(self % ii(self % mm,n)) = self % ii(self % mm-1,n)
      self % ie(self % ii(self % mm,n)) = self % ii(1,n)

    end do
  end if

  ! true indices:
  ! (is,in,iw,ie will be aliased for land points)
  self % iis = self % is
  self % iin = self % in
  self % iiw = self % iw
  self % iie = self % ie

  ! cell edges in x and y:
  do i = self % istart, self % iend
    self % dxn(i) = 0.5 * (self % dx(i) + self % dx(self % iin(i)))
    self % dxs(i) = 0.5 * (self % dx(i) + self % dx(self % iis(i)))
    self % dye(i) = 0.5 * (self % dy(i) + self % dy(self % iie(i)))
    self % dyw(i) = 0.5 * (self % dy(i) + self % dy(self % iiw(i)))
  end do

#ifdef MPI
  if (mpisize == 1) then ! one tile without halo, as in serial mode

    self % iistart = self % istart
    self % iiend = self % iend

  else if (nproc == 0) then ! root process

    self % iistart = self % istart
    itemp = self % iend

    do
      if (self % remap_dir == 'h') self % iiend = self % in(itemp)
      if (self % remap_dir == 'v') self % iiend = self % ie(itemp)
      if (self % iiend > self % im) then
        itemp = itemp - 1
        cycle
      else
        exit
      end if
    end do

  else if (nproc == mpisize - 1) then

    itemp = self % istart
    self % iiend = self % iend

    do
      if (self % remap_dir == 'h') self % iistart = self % is(itemp)
      if (self % remap_dir == 'v') self % iistart = self % iw(itemp)
      if (self % iistart > self % im) then
        itemp = itemp + 1
        cycle
      else
        exit
      end if
    end do

  else

    itemp = self % istart

    do
      if (self % remap_dir == 'h') self % iistart = self % is(itemp)
      if (self % remap_dir == 'v') self % iistart = self % iw(itemp)
      if (self % iistart > self % im) then
        itemp = itemp + 1
        cycle
      else
        exit
      end if
    end do

    itemp = self % iend

    do
      if (self % remap_dir == 'h') self % iiend = self % in(itemp)
      if (self % remap_dir == 'v') self % iiend = self % ie(itemp)
      if (self % iiend > self % im) then
        itemp = itemp - 1
        cycle
      else
        exit
      end if
    end do

  end if

  if (config % isglobal .and. mpisize > 1) then

    allocate(n_exchange_indices(0))

    self % first_col_len = 0
    do n = 2, self % nm - 1
      if (self % mask(1,n) == 1 .and. self % mask(self % mm,n) == 1) then
        n_exchange_indices = [n_exchange_indices, n]
        self % first_col_len = self % first_col_len + 1
      end if
    end do
    self % last_col_len = self % first_col_len

    allocate(self % i_exchange_indices(self % first_col_len))

    ! find west neighbor indices on first processor
    if (nproc == 0) then

      do n = 1, self % first_col_len
        self % i_exchange_indices(n) = self % ii(1,n_exchange_indices(n))
      end do

      self % iistart = self % iistart - self % last_col_len

      counter = 0
      m = 1
      do n = 2, self % nm - 1
        if (self % mask(m,n) == 1) then
          i = self % ii(m,n)
          if (self % mask(self % mi(self % iw(i)), self % ni(self % iw(i))) == 0) then
            self % iw(i) = self % iistart - 1
          else
            self % iw(i) = self % iistart + counter
            counter = counter + 1
          end if
        end if
      end do

    end if

    ! find east neighbor indices on last processor
    if (nproc == mpisize - 1) then

      do n = 1, self % first_col_len
        self % i_exchange_indices(n) = self % ii(self % mm,n_exchange_indices(n))
      end do

      self % iiend = self % iiend + self % first_col_len

      counter = 1
      m = self % mm
      do n = 2, self % nm - 1
        if (self % mask(m,n) == 1) then
          i = self % ii(m,n)
          if (self % mask(self % mi(self % ie(i)), self % ni(self % ie(i))) == 0) then
            self % ie(i) = self % iistart - 1
          else
            self % ie(i) = self % iend + counter
            counter = counter + 1
          end if
        end if
      end do

    end if

    deallocate(n_exchange_indices)

  end if
#endif

#ifndef MPI
  self % iistart = self % istart
  self % iiend = self % iend
#endif

#ifdef MPI
  ! distribute iistart and iiend to everyone:
  allocate(self % iistart_all(0:mpisize-1), self % iiend_all(0:mpisize-1))
  call mpi_allgather(self % iistart, 1, MPI_INTEGER, self % iistart_all, 1, &
                     MPI_INTEGER, MPI_COMM_WORLD, ierr)
  call mpi_allgather(self % iiend, 1, MPI_INTEGER, self % iiend_all, 1, &
                     MPI_INTEGER, MPI_COMM_WORLD, ierr)

  ! the halo of each tile must lie within its neighbor tiles, so that no
  ! tile sends cells that it receives in the same exchange:
  narrow = .false.
  if (nproc < mpisize - 1) narrow = self % iistart_all(nproc+1) < self % istart
  if (nproc > 0) narrow = narrow .or. self % iiend_all(nproc-1) > self % iend
  if (config % isglobal .and. mpisize > 1 .and. (nproc == 0 .or. nproc == mpisize - 1)) &
    narrow = narrow .or. any(self % i_exchange_indices < self % istart &
                             .or. self % i_exchange_indices > self % iend)
  if (narrow) error stop 'umwm: remap: error: a tile is narrower than the halo of ' &
                         // 'its neighbors; use fewer processes'
#endif

  ! treat land points for halo-adjacent arrays: neighbors on land, whose
  ! true indices are beyond the sea points, and neighbors outside the tile
  ! and its halo. Land is told by the true index because the halo of the
  ! last tile of a global domain extends beyond im, over land indices.
  do i = self % istart, self % iend
    if (self % iis(i) > self % im .or. self % is(i) < self % iistart .or. self % is(i) > self % iiend) &
      self % is(i) = self % iistart - 1
    if (self % iin(i) > self % im .or. self % in(i) < self % iistart .or. self % in(i) > self % iiend) &
      self % in(i) = self % iistart - 1
    if (self % iie(i) > self % im .or. self % ie(i) < self % iistart .or. self % ie(i) > self % iiend) &
      self % ie(i) = self % iistart - 1
    if (self % iiw(i) > self % im .or. self % iw(i) < self % iistart .or. self % iw(i) > self % iiend) &
      self % iw(i) = self % iistart - 1
  end do

#ifdef MPI
  ! create the domain partitioning field for output:
  if (nproc == 0) then
    self % nproc_out = -1
    do n = 1, self % nm
      do m = 1, self % mm
        do nn = 0, mpisize - 1
          if (self % ii(m,n) >= self % istart_all(nn) .and. self % ii(m,n) <= self % iend_all(nn)) then
            self % nproc_out(m,n) = nn
            exit
          end if
        end do
      end do
    end do
  end if
#endif

  ! compute grid cell areas and reciprocals:
  self % ar = self % dx(self % istart:self % iend) * self % dy(self % istart:self % iend)
  self % oneovdx = 1. / self % dx(self % istart:self % iend)
  self % oneovdy = 1. / self % dy(self % istart:self % iend)
  self % oneovar = 1. / self % ar

  ! The geodesic curvature of the parallels, tan(lat)/R, along the grid x
  ! and y axes: the waves travel along great circles, which turn relative
  ! to east (see great_circle_rotation_rate). On a lon-lat grid, tan(lat)/R
  ! and zero; on a Cartesian grid, zero.
  do i = self % istart, self % iend
    m = self % mi(i)
    n = self % ni(i)
    self % kappa_x(i) = tan(dr * self % lat(m,n)) / r_earth * cos(self % curv(m,n))
    self % kappa_y(i) = tan(dr * self % lat(m,n)) / r_earth * sin(self % curv(m,n))
  end do

end subroutine remap


subroutine initialize_direction_projection(self, spectrum)
  class(grid_type), intent(inout) :: self
  type(spectrum_type), intent(in) :: spectrum

  integer :: i, ie, iw, in, is
  real :: th(spectrum % num_directions)

  if (allocated(self % cth_curv)) deallocate(self % cth_curv)
  if (allocated(self % sth_curv)) deallocate(self % sth_curv)
  if (allocated(self % cth_e)) deallocate(self % cth_e, self % cth_w, self % sth_n, self % sth_s)

  allocate(self % cth_curv(spectrum % num_directions,self % istart:self % iend))
  allocate(self % sth_curv(spectrum % num_directions,self % istart:self % iend))

  allocate(self % cth_e, self % cth_w, self % sth_n, self % sth_s, mold=self % cth_curv)

  ! Refraction uses the grid frame at the center. For propagation average
  ! the projections (not the angles) on each face. True neighbor indices
  ! give both sides the same geometry across tile and periodic boundaries.
  th = real(spectrum % direction)
  do i = self % istart, self % iend
    ! On an open face only the active cell has a defined direction.
    ie = merge(self % iie(i), i, self % iie(i) <= self % im)
    iw = merge(self % iiw(i), i, self % iiw(i) <= self % im)
    in = merge(self % iin(i), i, self % iin(i) <= self % im)
    is = merge(self % iis(i), i, self % iis(i) <= self % im)
    self % cth_curv(:,i) = cos(th + self % curv(self % mi(i), self % ni(i)))
    self % sth_curv(:,i) = sin(th + self % curv(self % mi(i), self % ni(i)))
    self % cth_e(:,i) = 0.5 * (self % cth_curv(:,i) + cos(th + self % curv(self % mi(ie), self % ni(ie))))
    self % cth_w(:,i) = 0.5 * (self % cth_curv(:,i) + cos(th + self % curv(self % mi(iw), self % ni(iw))))
    self % sth_n(:,i) = 0.5 * (self % sth_curv(:,i) + sin(th + self % curv(self % mi(in), self % ni(in))))
    self % sth_s(:,i) = 0.5 * (self % sth_curv(:,i) + sin(th + self % curv(self % mi(is), self % ni(is))))
  end do

end subroutine initialize_direction_projection


pure real function advection_time_step(self, max_cg, dth) result(dt)
  ! Propagation and great-circle turning draw from the same spectrum.
  ! Bound their combined outgoing fraction per unit distance, including
  ! both faces of an axis when the normal velocity changes sign.
  class(grid_type), intent(in) :: self
  real, intent(in) :: max_cg, dth
  real :: spatial, turning, outflow
  integer :: i

  outflow = 0
  do i = self % istart, self % iend
    spatial = self % oneovar(i) * maxval( &
        max(self % cth_e(:,i), 0.) * self % dye(i) - min(self % cth_w(:,i), 0.) * self % dyw(i) &
      + max(self % sth_n(:,i), 0.) * self % dxn(i) - min(self % sth_s(:,i), 0.) * self % dxs(i))
    ! As in refraction_outflow, use the larger of the one-face rate
    ! and the bound on divergence through both directional faces.
    turning = hypot(self % kappa_x(i), self % kappa_y(i)) * max(1., 1. / dth)
    outflow = max(outflow, spatial + turning)
  end do
  dt = 0.98 / (max_cg * outflow)
end function advection_time_step


subroutine to_grid_frame(self, u, v, u_grid, v_grid)
  ! Projects the vectors of eastward and northward components u and v at
  ! all cells onto the grid x and y axes, which the grid rotation turns from
  ! east and north: the winds, the currents, and the directions of the
  ! waves are relative to east, and the advection is along the grid axes.
  ! They are the same on a lon-lat or Cartesian grid.
  class(grid_type), intent(in) :: self
  real, intent(in) :: u(self % imm), v(self % imm)
  real, intent(out) :: u_grid(self % imm), v_grid(self % imm)
  call rotate(self % imm, self % cos_curv, self % sin_curv, u, v, u_grid, v_grid)
end subroutine to_grid_frame


subroutine rotate(n, cos_angle, sin_angle, u, v, u_rotated, v_rotated)
  ! Rotates the vectors (u, v) anti-clockwise by the angles of the given
  ! cosines and sines; on the GPU in the GPU build.
  integer, intent(in) :: n
  real, intent(in) :: cos_angle(n), sin_angle(n), u(n), v(n)
  real, intent(out) :: u_rotated(n), v_rotated(n)
  integer :: i
  !$acc parallel loop
  do i = 1, n
    u_rotated(i) = cos_angle(i) * u(i) - sin_angle(i) * v(i)
    v_rotated(i) = sin_angle(i) * u(i) + cos_angle(i) * v(i)
  end do
end subroutine rotate


pure function remap_i2mn(self, field_i) result(field_mn)
! Remaps an (i) indexed array to (m,n).
  class(grid_type), intent(in) :: self
  real, dimension(self % imm), intent(in) :: field_i
  real, dimension(self % mm,self % nm) :: field_mn

  integer :: m, n

  do n = 1, self % nm
    do m = 1, self % mm
      field_mn(m,n) = field_i(self % ii(m,n))
    end do
  end do

end function remap_i2mn


pure function remap_mn2i(self, field_mn) result(field_i)
! Remaps an (m,n) indexed array to (i).
  class(grid_type), intent(in) :: self
  real, dimension(self % mm,self % nm), intent(in) :: field_mn
  real, dimension(self % imm) :: field_i

  integer :: m, n

  do n = 1, self % nm
    do m = 1, self % mm
      field_i(self % ii(m,n)) = field_mn(m,n)
    end do
  end do

end function remap_mn2i


subroutine finalize(self)
  class(grid_type), intent(inout) :: self

  if (allocated(self % iw)) deallocate(self % iw, self % ie, self % is, self % in)
  if (allocated(self % iiw)) deallocate(self % iiw, self % iie, self % iis, self % iin)
  if (allocated(self % i_exchange_indices)) deallocate(self % i_exchange_indices)
  if (allocated(self % mi)) deallocate(self % mi, self % ni)
  if (allocated(self % cos_curv)) deallocate(self % cos_curv, self % sin_curv)
  if (allocated(self % ii)) deallocate(self % ii)
  if (allocated(self % mask)) deallocate(self % mask)
  if (allocated(self % nproc_out)) deallocate(self % nproc_out)
  if (allocated(self % istart_all)) deallocate(self % istart_all, self % iend_all, self % ilen_all)
  if (allocated(self % iistart_all)) deallocate(self % iistart_all, self % iiend_all)
  if (allocated(self % cth_curv)) deallocate(self % cth_curv)
  if (allocated(self % sth_curv)) deallocate(self % sth_curv)
  if (allocated(self % cth_e)) deallocate(self % cth_e, self % cth_w, self % sth_n, self % sth_s)
  if (allocated(self % ar_2d)) deallocate(self % ar_2d)
  if (allocated(self % curv)) deallocate(self % curv)
  if (allocated(self % d_2d)) deallocate(self % d_2d, self % dlon, self % dlat, self % dx_2d, self % dy_2d)
  if (allocated(self % lat)) deallocate(self % lat, self % lon)
  if (allocated(self % x)) deallocate(self % x, self % y)
  if (allocated(self % ar)) deallocate(self % ar)
  if (allocated(self % d)) deallocate(self % d, self % dx, self % dy)
  if (allocated(self % dxn)) deallocate(self % dxn, self % dxs, self % dyw, self % dye)
  if (allocated(self % kappa_x)) deallocate(self % kappa_x, self % kappa_y)
  if (allocated(self % oneovar)) deallocate(self % oneovar, self % oneovdx, self % oneovdy)

end subroutine finalize


pure elemental real function grid_rotation(lon_w, lat_w, lat_c, lon_e, lat_e) result(res)
! The angle [rad] of east anti-clockwise from the grid x axis at a cell of
! latitude lat_c, from the direction of the x grid line between its west
! and east neighbors at (lon_w, lat_w) and (lon_e, lat_e) [rad], by centered
! differences in the tangent plane of the cell, along the shorter arc also
! across the dateline. Zero on a lon-lat grid.
  real, intent(in) :: lon_w, lat_w, lat_c, lon_e, lat_e
  real :: dlon
  dlon = modulo(lon_e - lon_w + pi, twopi) - pi
  res = -atan2(lat_e - lat_w, dlon * cos(lat_c))
end function grid_rotation


pure elemental real function lon_midpoint(a, b) result(res)
! The longitude midway between longitudes a and b [rad], along the shorter
! arc between them; across the dateline it is off by 2 pi, to which the
! distance_haversine is periodic.
  real, intent(in) :: a, b
  res = 0.5 * (a + b)
  if (abs(b - a) > pi) res = res + pi
end function lon_midpoint


function input_grid_problem(config, path) result(problem)
  ! Why the input file path is not for the grid of the configuration: its
  ! fields are not of mm x nm cells, or, if it has lon and lat, those of its
  ! first and last cells are not those of the grid, when the grid is a
  ! longitude-latitude grid, made from the namelist or read from its grid
  ! file. Empty if it is for the grid as far as these tell, and if it
  ! cannot be opened, which its reader reports.
  use netcdf, only: nf90_close, nf90_noerr, nf90_nowrite, nf90_open
  use umwm_util, only: input_size_problem

  type(config_type), intent(in) :: config
  character(*), intent(in) :: path
  character(:), allocatable :: problem
  character(4), parameter :: fields(10) = [character(4) :: 'lon', 'lat', 'z', 'uw', 'vw', &
                                           'uc', 'vc', 'fice', 'rhoa', 'rhow']
  real :: expected(2,2), found(2,2) ! (lon and lat, first and last cell)
  integer :: ncid, n, stat

  problem = ''
  if (nf90_open(path, nf90_nowrite, ncid) /= nf90_noerr) return

  do n = 1, size(fields) + 10
    if (n <= size(fields)) then
      problem = input_size_problem(ncid, trim(fields(n)), config % mm, config % nm)
    else
      problem = input_size_problem(ncid, 'phs' // achar(iachar('0') + n - size(fields) - 1), &
                                   config % mm, config % nm)
    end if
    if (len(problem) > 0) exit
  end do

  if (len(problem) == 0) then
    if (grid_corners(config, path, expected)) then
      if (file_corners(ncid, config % mm, config % nm, found)) then
        if (any(abs(modulo(found(1,:) - expected(1,:) + 180., 360.) - 180.) > corner_tolerance) &
            .or. any(abs(found(2,:) - expected(2,:)) > corner_tolerance)) then
          problem = 'its first and last cells are at ' // coordinates(found(:,1)) // ' and ' &
                    // coordinates(found(:,2)) // ', but those of the grid are at ' &
                    // coordinates(expected(:,1)) // ' and ' // coordinates(expected(:,2))
        end if
      end if
    end if
  end if

  stat = nf90_close(ncid)

contains

  function coordinates(point) result(text)
    real, intent(in) :: point(2)
    character(:), allocatable :: text
    character(16) :: lon, lat
    write(lon, '(f12.3)') point(1)
    write(lat, '(f12.3)') point(2)
    text = '(' // trim(adjustl(lon)) // ', ' // trim(adjustl(lat)) // ')'
  end function coordinates

end function input_grid_problem


logical function grid_corners(config, path, corners) result(known)
  ! The longitude and latitude of the first and last cells, corners(:,1)
  ! and corners(:,2), of the grid of the configuration: made from lon0,
  ! lat0, dlon and dlat, or read from its grid file, umwm.gridtopo or else
  ! umwm.grid, unless path is that file. .false. for a Cartesian grid, or a
  ! grid file that cannot be read.
  use netcdf, only: nf90_close, nf90_noerr, nf90_nowrite, nf90_open

  type(config_type), intent(in) :: config
  character(*), intent(in) :: path
  real, intent(out) :: corners(2,2)
  character(:), allocatable :: grid_file
  logical :: exists
  integer :: ncid, stat

  known = .false.
  corners = 0
  if (config % lonlat_grid()) then
    corners(1,1) = modulo(config % lon0 + 180., 360.) - 180.
    corners(2,1) = config % lat0
    corners(1,2) = modulo(config % lon0 + (config % mm - 1) * config % dlon + 180., 360.) - 180.
    corners(2,2) = config % lat0 + (config % nm - 1) * config % dlat
    known = .true.
  else if (config % gridfromfile) then
    grid_file = config % input_path('umwm.gridtopo')
    inquire(file=grid_file, exist=exists)
    if (.not. exists) grid_file = config % input_path('umwm.grid')
    if (grid_file == path) return
    if (nf90_open(grid_file, nf90_nowrite, ncid) /= nf90_noerr) return
    known = file_corners(ncid, config % mm, config % nm, corners)
    stat = nf90_close(ncid)
  end if

end function grid_corners


logical function file_corners(ncid, mm, nm, corners) result(found)
  ! The longitude and latitude of the first and last cells of the open
  ! input file ncid, of mm x nm cells, corners(:,1) and corners(:,2); .false.
  ! if it has no lon and lat of at least two dimensions.
  use netcdf, only: nf90_get_var, nf90_inq_varid, nf90_inquire_variable, nf90_noerr

  integer, intent(in) :: ncid, mm, nm
  real, intent(out) :: corners(2,2)
  character(3), parameter :: names(2) = ['lon', 'lat']
  integer :: varid, ndims, k
  integer, allocatable :: start(:)

  found = .false.
  corners = 0
  do k = 1, 2
    if (nf90_inq_varid(ncid, names(k), varid) /= nf90_noerr) return
    if (nf90_inquire_variable(ncid, varid, ndims=ndims) /= nf90_noerr) return
    if (ndims < 2) return
    allocate(start(ndims))
    start = 1
    if (nf90_get_var(ncid, varid, corners(k,1), start=start) /= nf90_noerr) return
    start(1:2) = [mm, nm]
    if (nf90_get_var(ncid, varid, corners(k,2), start=start) /= nf90_noerr) return
    deallocate(start)
  end do
  found = .true.

end function file_corners


subroutine check_input_size(ncid, path, name, mm, nm)
  ! Stops with an error if the field name of the input file path, open as
  ! ncid, is not on a grid of mm x nm cells: the file is for another grid.
  use iso_fortran_env, only: output_unit
  use umwm_env, only: nproc
  use umwm_util, only: input_size_problem, raiseexception

  integer, intent(in) :: ncid, mm, nm
  character(*), intent(in) :: path, name
  character(:), allocatable :: problem

  problem = input_size_problem(ncid, name, mm, nm)
  if (len(problem) == 0) return
  if (nproc == 0) call raiseexception('abort', 'grid', path // ': ' // problem &
                                      // '; the file is for another grid')
  flush(output_unit)
  error stop 1

end subroutine check_input_size


subroutine grid_nc_check(stat)
  use netcdf

  integer, intent(in) :: stat

  if (stat /= nf90_noerr) then
    write(*,*) 'error in netcdf i/o'
    write(*,*) trim(nf90_strerror(stat))
    stop
  end if

end subroutine grid_nc_check

end module umwm_grid
