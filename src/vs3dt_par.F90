!> Parallel layer of VS3DT.
!! The grid is split in x and y only; every process owns whole vertical columns, so
!! ponding, evapotranspiration and the vertical line solves never cross a process.
!! Compile with -DNO_MPI for a serial (or OpenMP only) program without an MPI library.
module vs3dt_par
#ifndef NO_MPI
  use mpi_f08
#endif
  use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
  implicit none
  private
  public :: dp, par_init, par_end, par_decomp, exch, gsum, gmax, gmin, gsumv, gather3, offsets, stop_all, wtime, par_sync, exchv, vor_global, gi
  integer, public :: me = 0, np = 1          !< rank, number of processes
  integer, public :: px = 1, py = 1          !< process grid
  integer, public :: ipx = 0, ipy = 0        !< position in the process grid
  integer, public :: i0 = 0, j0 = 0          !< global index = local index + i0 (j0)
  logical, public :: vor = .false.           !< Voronoi grid: a(k,i,1), columns 1 to nx, columns of other processes after that
  integer, public :: nxu = 0, jl = 0, ju = 0 !< bounds of the cell arrays, a(0:nz+1,0:nxu,jl:ju)
  !> Exchange lists of a Voronoi grid level: process, columns to send, first column to receive
  type, public :: xlist
    integer :: nn = 0, nu = 0
    integer, allocatable :: rk(:), sp(:), si(:), rp(:)
  end type
  type(xlist) :: xl0
  integer, allocatable :: gord(:)            ! grid number of the columns, process after process
  integer, allocatable :: ri(:,:)            ! i0,nx,j0,ny of every rank
  integer :: nw = -1, ne = -1, ns = -1, nn = -1
#ifndef NO_MPI
  type(MPI_Comm) :: comm, crow, ccol
#endif
contains
  subroutine par_init()
#ifndef NO_MPI
    integer :: prov
    call MPI_Init_thread(MPI_THREAD_FUNNELED, prov)
    comm = MPI_COMM_WORLD
    call MPI_Comm_rank(comm, me); call MPI_Comm_size(comm, np)
#endif
  end subroutine

  subroutine par_end()
#ifndef NO_MPI
    call MPI_Finalize()
#endif
  end subroutine

  subroutine par_sync()
#ifndef NO_MPI
    call MPI_Barrier(comm)
#endif
  end subroutine

  subroutine stop_all(msg)
    character(*), intent(in) :: msg
    write(error_unit,'(a,i0,2a)') ' VS3DT stopped (process ', me, '): ', trim(msg)
    flush(error_unit)
#ifndef NO_MPI
    call MPI_Abort(comm, 1)
#endif
    error stop 1
  end subroutine

  real(dp) function wtime()
#ifndef NO_MPI
    wtime = MPI_Wtime()
#else
    integer(8) :: c, r
    call system_clock(c, r); wtime = real(c,dp)/real(r,dp)
#endif
  end function

  !> Choose the process grid with the shortest interfaces and give each rank its block.
  subroutine par_decomp(gnx, gny, nx, ny)
    integer, intent(in) :: gnx, gny
    integer, intent(out) :: nx, ny
    integer :: a, b, r
    real(dp) :: cost, best
    best = huge(1.0_dp); px = 0
    do a = 1, np
      if (mod(np,a) /= 0) cycle
      b = np/a
      if (a > gnx .or. b > gny) cycle
      cost = real(a-1,dp)*gny + real(b-1,dp)*gnx
      if (cost < best) then; best = cost; px = a; py = b; end if
    end do
    if (px == 0) call stop_all('too many processes for this grid (each needs at least one column)')
    allocate(ri(4,0:np-1))
    do r = 0, np-1
      call block(gnx, px, mod(r,px), ri(1,r), ri(2,r))
      call block(gny, py, r/px,      ri(3,r), ri(4,r))
    end do
    ipx = mod(me,px); ipy = me/px
    i0 = ri(1,me); nx = ri(2,me); j0 = ri(3,me); ny = ri(4,me)
    nxu = nx+1; jl = 0; ju = ny+1
    if (ipx > 0)    nw = me-1
    if (ipx < px-1) ne = me+1
    if (ipy > 0)    ns = me-px
    if (ipy < py-1) nn = me+px
#ifndef NO_MPI
    call MPI_Comm_split(comm, ipy, ipx, crow)
    call MPI_Comm_split(comm, ipx, ipy, ccol)
#endif
  contains
    subroutine block(n, p, q, off, cnt)
      integer, intent(in) :: n, p, q
      integer, intent(out) :: off, cnt
      cnt = n/p; off = q*cnt + min(q, mod(n,p))
      if (q < mod(n,p)) cnt = cnt+1
    end subroutine
  end subroutine

  !> Same for a Voronoi grid, whose partition is made in vs3dt_vor
  subroutine vor_global(ord, off, nx, nu, x)
    integer, intent(in) :: ord(:), off(0:), nx, nu
    type(xlist), intent(in) :: x
    integer :: r
    vor = .true.; gord = ord; xl0 = x; px = np; py = 1; ipx = me; i0 = off(me); j0 = 0; nxu = nu; jl = 1; ju = 1
    allocate(ri(4,0:np-1))
    do r = 0, np-1; ri(:,r) = [off(r), off(r+1)-off(r), 0, 1]; end do
    if (ri(2,me) /= nx) call stop_all('partition error')
  end subroutine

  pure integer function gi(i)                              !< grid number of local column i
    integer, intent(in) :: i
    gi = i+i0; if (vor) gi = gord(i+i0)
  end function

  !> Global offsets of a block of nx by ny columns (used on the coarse multigrid levels).
  subroutine offsets(nx, ny, io, jo)
    integer, intent(in) :: nx, ny
    integer, intent(out) :: io, jo
    io = 0; jo = 0
#ifndef NO_MPI
    call MPI_Exscan(nx, io, 1, MPI_INTEGER, MPI_SUM, crow); if (ipx == 0) io = 0
    call MPI_Exscan(ny, jo, 1, MPI_INTEGER, MPI_SUM, ccol); if (ipy == 0) jo = 0
#endif
  end subroutine

  !> Fill the border cells that belong to other processes
  subroutine exch(a, nz, nx, ny)
    integer, intent(in) :: nz, nx, ny
    real(dp), intent(inout) :: a(*)
    if (np == 1) return
    if (vor) then; call exchv(a, nz, xl0); else; call exch3(a, nz, nx, ny); end if
  end subroutine

  subroutine exchv(a, nz, x)
    integer, intent(in) :: nz
    type(xlist), intent(in) :: x
    real(dp), intent(inout) :: a(0:nz+1,0:x%nu)
#ifndef NO_MPI
    real(dp) :: sb(nz,max(1,size(x%si))), rb(nz,x%rp(1):max(x%rp(1),x%nu))
    type(MPI_Request) :: q(2*max(1,x%nn))
    integer :: m, n, p
    if (np == 1) return
    n = 0
    do p = 1, size(x%si); sb(:,p) = a(1:nz,x%si(p)); end do
    do m = 1, x%nn
      n = n+1; call MPI_Irecv(rb(1,x%rp(m)), nz*(x%rp(m+1)-x%rp(m)), MPI_DOUBLE_PRECISION, x%rk(m), 5, comm, q(n))
      n = n+1; call MPI_Isend(sb(1,x%sp(m)), nz*(x%sp(m+1)-x%sp(m)), MPI_DOUBLE_PRECISION, x%rk(m), 5, comm, q(n))
    end do
    call MPI_Waitall(n, q, MPI_STATUSES_IGNORE)
    do p = x%rp(1), x%rp(x%nn+1)-1; a(1:nz,p) = rb(:,p); end do
#endif
  end subroutine

  !> Rectangular grid: corners included (x first, then y with the x halo).
  subroutine exch3(a, nz, nx, ny)
    integer, intent(in) :: nz, nx, ny
    real(dp), intent(inout) :: a(0:nz+1,0:nx+1,0:ny+1)
#ifndef NO_MPI
    real(dp) :: s1(nz,ny), s2(nz,ny), r1(nz,ny), r2(nz,ny)
    real(dp) :: t1(nz,0:nx+1), t2(nz,0:nx+1), u1(nz,0:nx+1), u2(nz,0:nx+1)
    type(MPI_Request) :: q(4)
    integer :: m
    if (np == 1) return
    if (px > 1) then
      m = 0
      if (nw >= 0) then
        s1 = a(1:nz,1,1:ny)
        m = m+1; call MPI_Irecv(r1, nz*ny, MPI_DOUBLE_PRECISION, nw, 1, comm, q(m))
        m = m+1; call MPI_Isend(s1, nz*ny, MPI_DOUBLE_PRECISION, nw, 2, comm, q(m))
      end if
      if (ne >= 0) then
        s2 = a(1:nz,nx,1:ny)
        m = m+1; call MPI_Irecv(r2, nz*ny, MPI_DOUBLE_PRECISION, ne, 2, comm, q(m))
        m = m+1; call MPI_Isend(s2, nz*ny, MPI_DOUBLE_PRECISION, ne, 1, comm, q(m))
      end if
      call MPI_Waitall(m, q, MPI_STATUSES_IGNORE)
      if (nw >= 0) a(1:nz,0,1:ny) = r1
      if (ne >= 0) a(1:nz,nx+1,1:ny) = r2
    end if
    if (py > 1) then
      m = 0
      if (ns >= 0) then
        t1 = a(1:nz,:,1)
        m = m+1; call MPI_Irecv(u1, nz*(nx+2), MPI_DOUBLE_PRECISION, ns, 3, comm, q(m))
        m = m+1; call MPI_Isend(t1, nz*(nx+2), MPI_DOUBLE_PRECISION, ns, 4, comm, q(m))
      end if
      if (nn >= 0) then
        t2 = a(1:nz,:,ny)
        m = m+1; call MPI_Irecv(u2, nz*(nx+2), MPI_DOUBLE_PRECISION, nn, 4, comm, q(m))
        m = m+1; call MPI_Isend(t2, nz*(nx+2), MPI_DOUBLE_PRECISION, nn, 3, comm, q(m))
      end if
      call MPI_Waitall(m, q, MPI_STATUSES_IGNORE)
      if (ns >= 0) a(1:nz,:,0) = u1
      if (nn >= 0) a(1:nz,:,ny+1) = u2
    end if
#endif
  end subroutine

  real(dp) function gsum(x)
    real(dp), intent(in) :: x
    gsum = x
#ifndef NO_MPI
    if (np > 1) call MPI_Allreduce(x, gsum, 1, MPI_DOUBLE_PRECISION, MPI_SUM, comm)
#endif
  end function

  subroutine gsumv(x)
    real(dp), intent(inout) :: x(:)
#ifndef NO_MPI
    real(dp) :: y(size(x))
    if (np == 1) return
    call MPI_Allreduce(x, y, size(x), MPI_DOUBLE_PRECISION, MPI_SUM, comm); x = y
#endif
  end subroutine

  real(dp) function gmax(x)
    real(dp), intent(in) :: x
    gmax = x
#ifndef NO_MPI
    if (np > 1) call MPI_Allreduce(x, gmax, 1, MPI_DOUBLE_PRECISION, MPI_MAX, comm)
#endif
  end function

  real(dp) function gmin(x)
    real(dp), intent(in) :: x
    gmin = -gmax(-x)
  end function

  !> Collect a cell array on process 0 as g(i,j,k).
  subroutine gather3(a, nz, nx, ny, g)
    integer, intent(in) :: nz, nx, ny
    real(dp), intent(in) :: a(0:nz+1,0:nxu,jl:ju)
    real(dp), intent(out) :: g(:,:,:)
    integer :: k, i, j
#ifndef NO_MPI
    integer :: r
    real(dp), allocatable :: b(:,:,:)
#endif
    if (me == 0) then
      do j = 1, ny; do i = 1, nx; do k = 1, nz
        g(gi(i),j+j0,k) = a(k,i,j)
      end do; end do; end do
    end if
#ifndef NO_MPI
    if (np == 1) return
    if (me == 0) then
      do r = 1, np-1
        allocate(b(nz,ri(2,r),ri(4,r)))
        call MPI_Recv(b, size(b), MPI_DOUBLE_PRECISION, r, 9, comm, MPI_STATUS_IGNORE)
        do j = 1, ri(4,r); do i = 1, ri(2,r); do k = 1, nz
          if (vor) then; g(gord(i+ri(1,r)),1,k) = b(k,i,1); else; g(i+ri(1,r),j+ri(3,r),k) = b(k,i,j); end if
        end do; end do; end do
        deallocate(b)
      end do
    else
      b = a(1:nz,1:nx,1:ny)
      call MPI_Send(b, size(b), MPI_DOUBLE_PRECISION, 0, 9, comm)
    end if
#endif
  end subroutine
end module
