!> Parallel Krylov solvers for the seven-point equations (replaces SIP, subroutines VSSIP and SLVSIP).
!!   accelerators:     conjugate gradients (symmetric Picard systems), BiCGSTAB (Newton and transport)
!!   preconditioners:  1 multigrid - vertical line smoothing, red-black ordering of the columns and
!!                       semicoarsening in x and y (same family as ParFlow's PFMG)
!!                     2 incomplete LU without fill, on each process (as in the MODFLOW 6 IMS solver)
!!                     3 one symmetric sweep of vertical line relaxation
!! On a Voronoi grid each column has any number of neighbours. The coefficients of the sides are then o(k,p), where p
!! runs over the neighbours of a column; line smoothing goes colour by colour and multigrid joins blocks of columns.
module vs3dt_linsol
  use vs3dt_par
  use vs3dt_vor, only: hier, nhier
  implicit none
  private
  public :: lsys, level, ls_new, ls_setup, ls_solve
  type level
    integer :: nx=0, ny=0, ic=1, jc=1, off=0, nu=0, jl=0, ju=0, h=0   ! h = level of a Voronoi grid
    real(dp), allocatable :: o(:,:)
    real(dp), allocatable, dimension(:,:,:) :: w, e, s, n, t, b, d   ! matrix (W,E,S,N,top,bottom,diagonal)
    real(dp), allocatable, dimension(:,:,:) :: x, f, r, pi, cu
  end type
  type lsys
    integer :: nz=0, nlev=0, prec=1, ncoarse=4
    logical :: built=.false.
    type(level), allocatable :: l(:)
    real(dp), allocatable, dimension(:,:,:) :: r, r0, p, v, s, t, y, z, di
  end type
contains
  subroutine alev(q, nz, nx, ny, lev)
    type(level), intent(inout) :: q
    integer, intent(in) :: nz, nx, ny, lev
    integer :: io, jo
    q%nx = nx; q%ny = ny; q%nu = nx+1; q%jl = 0; q%ju = ny+1
    if (vor) then
      q%h = lev; q%nu = hier(lev)%nu; q%jl = 1; q%ju = 1; allocate(q%o(nz,size(hier(lev)%ja)), source=0.0_dp)
    else
      call a3(q%w); call a3(q%e); call a3(q%s); call a3(q%n)
    end if
    call a3(q%t); call a3(q%b); call a3(q%d)
    call a3(q%x); call a3(q%f); call a3(q%r); call a3(q%pi); call a3(q%cu)
    if (.not. vor) then; call offsets(nx, ny, io, jo); q%off = io+jo; end if
  contains
    subroutine a3(a)
      real(dp), allocatable, intent(inout) :: a(:,:,:)
      allocate(a(0:nz+1,0:q%nu,q%jl:q%ju), source=0.0_dp)
    end subroutine
  end subroutine

  subroutine ls_new(a, nz, nx, ny, prec)
    type(lsys), intent(inout) :: a
    integer, intent(in) :: nz, nx, ny, prec
    a%nz = nz; a%prec = prec; a%nlev = 1
    allocate(a%l(40)); call alev(a%l(1), nz, nx, ny, 1)
    allocate(a%r(0:nz+1,0:a%l(1)%nu,a%l(1)%jl:a%l(1)%ju), source=0.0_dp)
    a%r0 = a%r; a%p = a%r; a%v = a%r; a%s = a%r; a%t = a%r; a%y = a%r; a%z = a%r; a%di = a%r
  end subroutine

  !> Prepare the preconditioner for the matrix stored in a%l(1).
  subroutine ls_setup(a)
    type(lsys), intent(inout) :: a
    integer :: m
    if (a%prec == 1) then
      if (.not. a%built) call plan(a)
      do m = 1, a%nlev-1
        if (vor) then; call coarsen_v(a%l(m), a%l(m+1), a%nz); else; call coarsen(a%l(m), a%l(m+1), a%nz); end if
      end do
    end if
    if (a%prec == 2) then
      if (vor) then; call ilu_v(a%l(1), a%di, a%nz); else; call ilu(a%l(1), a%di, a%nz); end if
    else
      do m = 1, a%nlev; call factor(a%l(m), a%nz); end do
    end if
    a%built = .true.
  end subroutine

  !> Choose the coarsening once, from the strength of the x and y couplings.
  subroutine plan(a)
    type(lsys), intent(inout) :: a
    real(dp) :: g(2), mx, my
    integer :: m, nx, ny
    if (vor) then                                          ! the levels were made with the mesh
      do m = 2, nhier; call alev(a%l(m), a%nz, hier(m)%n, 1, m); end do
      a%nlev = nhier; a%ncoarse = 1; if (np > 1) a%ncoarse = 2+ceiling(sqrt(real(np)))
      return
    end if
    do m = 1, size(a%l)-1
      associate (q => a%l(m))
        nx = q%nx; ny = q%ny
        mx = gmax(real(nx,dp)); my = gmax(real(ny,dp))
        if (mx <= 1 .and. my <= 1) exit
        g(1) = -sum(q%w(1:a%nz,1:nx,1:ny)); g(2) = -sum(q%s(1:a%nz,1:nx,1:ny)); call gsumv(g)
        q%ic = 1; q%jc = 1
        if (mx > 1 .and. (my <= 1 .or. g(1) > 0.2_dp*g(2))) q%ic = 2
        if (my > 1 .and. (mx <= 1 .or. g(2) > 0.2_dp*g(1))) q%jc = 2
        call alev(a%l(m+1), a%nz, (nx+q%ic-1)/q%ic, (ny+q%jc-1)/q%jc, m+1)
        a%nlev = m+1
        call coarsen(q, a%l(m+1), a%nz)
      end associate
    end do
    a%ncoarse = 1; if (np > 1) a%ncoarse = 2+max(px,py)
  end subroutine

  !> Sum the fine equations over blocks of columns; couplings across a coarsened direction are
  !! halved because the distance between block centres doubles.
  subroutine coarsen(f, q, nz)
    type(level), intent(in) :: f
    type(level), intent(inout) :: q
    integer, intent(in) :: nz
    integer :: i, j, k, ii, jj
    real(dp) :: sx, sy, dd
    sx = 1.0_dp/f%ic; sy = 1.0_dp/f%jc
    q%w = 0; q%e = 0; q%s = 0; q%n = 0; q%t = 0; q%b = 0; q%d = 0
    !$omp parallel do private(i,j,k,ii,jj,dd) if (f%nx*f%ny*nz > 20000)
    do jj = 1, q%ny
      do j = (jj-1)*f%jc+1, min(jj*f%jc, f%ny)
        do i = 1, f%nx
          ii = (i-1)/f%ic+1
          do k = 1, nz
            dd = f%d(k,i,j)
            if (mod(i-1,f%ic) == 0) then
              q%w(k,ii,jj) = q%w(k,ii,jj)+sx*f%w(k,i,j); dd = dd+(1-sx)*f%w(k,i,j)
            else; dd = dd+f%w(k,i,j); end if
            if (mod(i,f%ic) == 0 .or. i == f%nx) then
              q%e(k,ii,jj) = q%e(k,ii,jj)+sx*f%e(k,i,j); dd = dd+(1-sx)*f%e(k,i,j)
            else; dd = dd+f%e(k,i,j); end if
            if (mod(j-1,f%jc) == 0) then
              q%s(k,ii,jj) = q%s(k,ii,jj)+sy*f%s(k,i,j); dd = dd+(1-sy)*f%s(k,i,j)
            else; dd = dd+f%s(k,i,j); end if
            if (mod(j,f%jc) == 0 .or. j == f%ny) then
              q%n(k,ii,jj) = q%n(k,ii,jj)+sy*f%n(k,i,j); dd = dd+(1-sy)*f%n(k,i,j)
            else; dd = dd+f%n(k,i,j); end if
            q%t(k,ii,jj) = q%t(k,ii,jj)+f%t(k,i,j)
            q%b(k,ii,jj) = q%b(k,ii,jj)+f%b(k,i,j)
            q%d(k,ii,jj) = q%d(k,ii,jj)+dd
          end do
        end do
      end do
    end do
  end subroutine

  !> Blocks of columns of a Voronoi grid; the couplings between blocks are reduced as the distance between centres grows
  subroutine coarsen_v(f, q, nz)
    type(level), intent(in) :: f
    type(level), intent(inout) :: q
    integer, intent(in) :: nz
    integer :: i, ii, m, p, c
    real(dp) :: s
    q%o = 0; q%t = 0; q%b = 0; q%d = 0
    associate (g => hier(f%h))
      s = g%s
      !$omp parallel do private(ii,i,m,p,c) if (f%nx*nz > 20000)
      do ii = 1, q%nx; do m = g%mp(ii), g%mp(ii+1)-1
        i = g%ml(m)
        q%t(:,ii,1) = q%t(:,ii,1)+f%t(:,i,1); q%b(:,ii,1) = q%b(:,ii,1)+f%b(:,i,1); q%d(:,ii,1) = q%d(:,ii,1)+f%d(:,i,1)
        do p = g%ia(i), g%ia(i+1)-1
          c = g%cp(p)
          if (c == 0) then
            q%d(1:nz,ii,1) = q%d(1:nz,ii,1)+f%o(:,p)
          else
            q%o(:,c) = q%o(:,c)+s*f%o(:,p); q%d(1:nz,ii,1) = q%d(1:nz,ii,1)+(1-s)*f%o(:,p)
          end if
        end do
      end do; end do
    end associate
  end subroutine

  subroutine relax_v(q, nz, down)                          ! line smoothing, colour by colour and back when down is false
    type(level), intent(inout) :: q
    integer, intent(in) :: nz
    logical, intent(in) :: down
    integer :: c, cc, i, k, m, p, j
    real(dp) :: r(nz), y
    associate (g => hier(q%h))
      do cc = 1, g%nc
        c = cc; if (.not. down) c = g%nc+1-cc
        call exchv(q%x, nz, g%xl)
        !$omp parallel do private(m,i,k,p,j,r,y) if (q%nx*nz > 20000)
        do m = g%cptr(c), g%cptr(c+1)-1
          i = g%clist(m); r = q%f(1:nz,i,1)
          do p = g%ia(i), g%ia(i+1)-1
            j = g%ja(p); do k = 1, nz; r(k) = r(k)-q%o(k,p)*q%x(k,j,1); end do
          end do
          y = 0
          do k = 1, nz; y = (r(k)-q%t(k,i,1)*y)*q%pi(k,i,1); q%x(k,i,1) = y; end do
          do k = nz-1, 1, -1; q%x(k,i,1) = q%x(k,i,1)-q%cu(k,i,1)*q%x(k+1,i,1); end do
        end do
      end do
    end associate
  end subroutine

  subroutine smooth(q, nz, down)
    type(level), intent(inout) :: q
    integer, intent(in) :: nz
    logical, intent(in) :: down
    if (vor) then; call relax_v(q, nz, down)
    else; call relax(q, nz, merge(0,1,down)); call relax(q, nz, merge(1,0,down)); end if
  end subroutine

  subroutine factor(q, nz)                                 ! Thomas factors of every column
    type(level), intent(inout) :: q
    integer, intent(in) :: nz
    integer :: i, j, k
    real(dp) :: g
    !$omp parallel do collapse(2) private(i,k,g) if (q%nx*q%ny*nz > 20000)
    do j = 1, q%ny; do i = 1, q%nx
      do k = 1, nz
        g = q%d(k,i,j)-q%t(k,i,j)*q%cu(k-1,i,j)
        if (abs(g) < tiny(1.0_dp)*1.0e10_dp) g = 1
        q%pi(k,i,j) = 1/g; q%cu(k,i,j) = q%b(k,i,j)*q%pi(k,i,j)
      end do
    end do; end do
  end subroutine

  subroutine relax(q, nz, col)                             ! exact solve of the columns of one colour
    type(level), intent(inout) :: q
    integer, intent(in) :: nz, col
    integer :: i, j, k, i1
    real(dp) :: y
    call exch(q%x, nz, q%nx, q%ny)
    !$omp parallel do private(i,k,i1,y) if (q%nx*q%ny*nz > 20000)
    do j = 1, q%ny
      i1 = 1+mod(1+j+q%off+col, 2)
      do i = i1, q%nx, 2
        y = 0
        do k = 1, nz
          y = (q%f(k,i,j)-q%w(k,i,j)*q%x(k,i-1,j)-q%e(k,i,j)*q%x(k,i+1,j) &
              -q%s(k,i,j)*q%x(k,i,j-1)-q%n(k,i,j)*q%x(k,i,j+1)-q%t(k,i,j)*y)*q%pi(k,i,j)
          q%x(k,i,j) = y
        end do
        do k = nz-1, 1, -1
          q%x(k,i,j) = q%x(k,i,j)-q%cu(k,i,j)*q%x(k+1,i,j)
        end do
      end do
    end do
  end subroutine

  subroutine mult(q, nz, x, y)
    type(level), intent(in) :: q
    integer, intent(in) :: nz
    real(dp), intent(inout) :: x(0:nz+1,0:q%nu,q%jl:q%ju)
    real(dp), intent(inout) :: y(0:nz+1,0:q%nu,q%jl:q%ju)
    integer :: i, j, k, p
    if (vor) then
      associate (g => hier(q%h))
        call exchv(x, nz, g%xl)
        !$omp parallel do private(i,k,p,j) if (q%nx*nz > 20000)
        do i = 1, q%nx
          do k = 1, nz; y(k,i,1) = q%d(k,i,1)*x(k,i,1)+q%t(k,i,1)*x(k-1,i,1)+q%b(k,i,1)*x(k+1,i,1); end do
          do p = g%ia(i), g%ia(i+1)-1
            j = g%ja(p); do k = 1, nz; y(k,i,1) = y(k,i,1)+q%o(k,p)*x(k,j,1); end do
          end do
        end do
      end associate
      return
    end if
    call exch(x, nz, q%nx, q%ny)
    !$omp parallel do collapse(2) private(i,k) if (q%nx*q%ny*nz > 20000)
    do j = 1, q%ny; do i = 1, q%nx; do k = 1, nz
      y(k,i,j) = q%d(k,i,j)*x(k,i,j)+q%t(k,i,j)*x(k-1,i,j)+q%b(k,i,j)*x(k+1,i,j)+q%w(k,i,j)*x(k,i-1,j) &
                +q%e(k,i,j)*x(k,i+1,j)+q%s(k,i,j)*x(k,i,j-1)+q%n(k,i,j)*x(k,i,j+1)
    end do; end do; end do
  end subroutine

  subroutine vcycle(a, b, z)
    type(lsys), intent(inout) :: a
    real(dp), intent(in) :: b(0:,0:,a%l(1)%jl:)
    real(dp), intent(inout) :: z(0:,0:,a%l(1)%jl:)
    integer :: m, i, j, k, ii, jj, nz
    nz = a%nz
    a%l(1)%f = b
    do m = 1, a%nlev-1
      associate (q => a%l(m), g => a%l(m+1))
        q%x = 0; call smooth(q, nz, .true.)
        call mult(q, nz, q%x, q%r)
        g%f = 0
        if (vor) then
          !$omp parallel do private(ii,j,i) if (q%nx*nz > 20000)
          do ii = 1, g%nx; do j = hier(m)%mp(ii), hier(m)%mp(ii+1)-1
            i = hier(m)%ml(j); g%f(1:nz,ii,1) = g%f(1:nz,ii,1)+q%f(1:nz,i,1)-q%r(1:nz,i,1)
          end do; end do
          cycle
        end if
        !$omp parallel do private(i,j,k,ii) if (q%nx*q%ny*nz > 20000)
        do jj = 1, g%ny; do j = (jj-1)*q%jc+1, min(jj*q%jc, q%ny); do i = 1, q%nx
          ii = (i-1)/q%ic+1
          do k = 1, nz; g%f(k,ii,jj) = g%f(k,ii,jj)+q%f(k,i,j)-q%r(k,i,j); end do
        end do; end do; end do
      end associate
    end do
    associate (q => a%l(a%nlev))
      q%x = 0
      do i = 1, a%ncoarse
        call smooth(q, nz, .true.); call smooth(q, nz, .false.)
      end do
    end associate
    do m = a%nlev-1, 1, -1
      associate (q => a%l(m), g => a%l(m+1))
        if (vor) then
          do i = 1, q%nx; q%x(1:nz,i,1) = q%x(1:nz,i,1)+g%x(1:nz,hier(m)%ag(i),1); end do
          call smooth(q, nz, .false.); cycle
        end if
        !$omp parallel do private(i,k,ii,jj) if (q%nx*q%ny*nz > 20000)
        do j = 1, q%ny; do i = 1, q%nx
          ii = (i-1)/q%ic+1; jj = (j-1)/q%jc+1
          do k = 1, nz; q%x(k,i,j) = q%x(k,i,j)+g%x(k,ii,jj); end do
        end do; end do
        call smooth(q, nz, .false.)
      end associate
    end do
    z = a%l(1)%x
  end subroutine

  subroutine ilu(q, di, nz)
    type(level), intent(in) :: q
    integer, intent(in) :: nz
    real(dp), intent(inout) :: di(0:nz+1,0:q%nu,q%jl:q%ju)
    integer :: i, j, k
    real(dp) :: g
    di = 0
    do j = 1, q%ny; do i = 1, q%nx; do k = 1, nz
      g = q%d(k,i,j)
      if (k > 1) g = g-q%t(k,i,j)*q%b(k-1,i,j)*di(k-1,i,j)
      if (i > 1) g = g-q%w(k,i,j)*q%e(k,i-1,j)*di(k,i-1,j)
      if (j > 1) g = g-q%s(k,i,j)*q%n(k,i,j-1)*di(k,i,j-1)
      if (abs(g) < 1.0e-3_dp*abs(q%d(k,i,j))) g = q%d(k,i,j)
      di(k,i,j) = 1/g
    end do; end do; end do
  end subroutine

  subroutine ilusolve(q, di, nz, b, z)
    type(level), intent(in) :: q
    integer, intent(in) :: nz
    real(dp), intent(in) :: di(0:nz+1,0:q%nu,q%jl:q%ju), b(0:nz+1,0:q%nu,q%jl:q%ju)
    real(dp), intent(inout) :: z(0:nz+1,0:q%nu,q%jl:q%ju)
    integer :: i, j, k
    z = 0                                                  ! halo stays zero: block Jacobi between processes
    do j = 1, q%ny; do i = 1, q%nx; do k = 1, nz
      z(k,i,j) = (b(k,i,j)-q%t(k,i,j)*z(k-1,i,j)-q%w(k,i,j)*z(k,i-1,j)-q%s(k,i,j)*z(k,i,j-1))*di(k,i,j)
    end do; end do; end do
    do j = q%ny, 1, -1; do i = q%nx, 1, -1; do k = nz, 1, -1
      z(k,i,j) = z(k,i,j)-di(k,i,j)*(q%b(k,i,j)*z(k+1,i,j)+q%e(k,i,j)*z(k,i+1,j)+q%n(k,i,j)*z(k,i,j+1))
    end do; end do; end do
  end subroutine

  subroutine ilu_v(q, di, nz)                              ! incomplete factors with a changed diagonal only (DILU)
    type(level), intent(in) :: q
    integer, intent(in) :: nz
    real(dp), intent(inout) :: di(0:nz+1,0:q%nu,q%jl:q%ju)
    integer :: i, j, k, p, r
    real(dp) :: g(nz), t
    di = 0
    associate (v => hier(q%h))
      do i = 1, q%nx
        g = q%d(1:nz,i,1)
        do p = v%ia(i), v%ia(i+1)-1
          j = v%ja(p); r = v%rp(p); if (j < i .and. r > 0) g = g-q%o(:,p)*q%o(:,r)*di(1:nz,j,1)
        end do
        do k = 1, nz
          t = g(k); if (k > 1) t = t-q%t(k,i,1)*q%b(k-1,i,1)*di(k-1,i,1)
          if (abs(t) < 1.0e-3_dp*abs(q%d(k,i,1))) t = q%d(k,i,1)
          di(k,i,1) = 1/t
        end do
      end do
    end associate
  end subroutine

  subroutine ilusolve_v(q, di, nz, b, z)
    type(level), intent(in) :: q
    integer, intent(in) :: nz
    real(dp), intent(in) :: di(0:nz+1,0:q%nu,q%jl:q%ju), b(0:nz+1,0:q%nu,q%jl:q%ju)
    real(dp), intent(inout) :: z(0:nz+1,0:q%nu,q%jl:q%ju)
    integer :: i, j, k, p
    real(dp) :: g(nz)
    z = 0
    associate (v => hier(q%h))
      do i = 1, q%nx
        g = b(1:nz,i,1)
        do p = v%ia(i), v%ia(i+1)-1; j = v%ja(p); if (j < i) g = g-q%o(:,p)*z(1:nz,j,1); end do
        do k = 1, nz; z(k,i,1) = (g(k)-q%t(k,i,1)*z(k-1,i,1))*di(k,i,1); end do
      end do
      do i = q%nx, 1, -1
        g = 0
        do p = v%ia(i), v%ia(i+1)-1; j = v%ja(p); if (j > i .and. j <= q%nx) g = g+q%o(:,p)*z(1:nz,j,1); end do
        do k = nz, 1, -1; z(k,i,1) = z(k,i,1)-di(k,i,1)*(q%b(k,i,1)*z(k+1,i,1)+g(k)); end do
      end do
    end associate
  end subroutine

  subroutine precond(a, b, z)
    type(lsys), intent(inout) :: a
    real(dp), intent(in) :: b(0:,0:,a%l(1)%jl:)
    real(dp), intent(inout) :: z(0:,0:,a%l(1)%jl:)
    if (a%prec == 2) then
      if (vor) then; call ilusolve_v(a%l(1), a%di, a%nz, b, z); else; call ilusolve(a%l(1), a%di, a%nz, b, z); end if
    else
      call vcycle(a, b, z)
    end if
  end subroutine

  real(dp) function dot(x, y, nz, nx, ny)
    integer, intent(in) :: nz, nx, ny
    real(dp), intent(in) :: x(0:nz+1,0:nxu,jl:ju), y(0:nz+1,0:nxu,jl:ju)
    integer :: i, j, k
    real(dp) :: s
    s = 0
    !$omp parallel do collapse(2) private(i,k) reduction(+:s) if (nx*ny*nz > 20000)
    do j = 1, ny; do i = 1, nx
      !$omp simd reduction(+:s)
      do k = 1, nz; s = s+x(k,i,j)*y(k,i,j); end do
    end do; end do
    dot = gsum(s)
  end function

  !> Solve A x = b from x = 0. rel is the required reduction of the residual norm.
  subroutine ls_solve(a, b, x, sym, rel, itmax, its, ok)
    type(lsys), intent(inout) :: a
    real(dp), intent(in) :: b(0:,0:,a%l(1)%jl:)
    real(dp), intent(inout) :: x(0:,0:,a%l(1)%jl:)
    logical, intent(in) :: sym
    real(dp), intent(in) :: rel
    integer, intent(in) :: itmax
    integer, intent(out) :: its
    logical, intent(out) :: ok
    real(dp) :: rho, rho1, al, om, be, bn, rn, tt
    integer :: nz, nx, ny
    nz = a%nz; nx = a%l(1)%nx; ny = a%l(1)%ny
    x = 0; its = 0; ok = .true.
    a%r = b; bn = sqrt(dot(a%r,a%r,nz,nx,ny))
    if (bn == 0) return
    if (bn /= bn) then; ok = .false.; return; end if
    associate (q => a%l(1), r => a%r, p => a%p, v => a%v, s => a%s, t => a%t, y => a%y, z => a%z, r0 => a%r0)
      if (sym) then
        rho1 = 1
        do its = 1, itmax
          call precond(a, r, z)
          rho = dot(r,z,nz,nx,ny)
          if (its == 1) then; p = z; else; p = z+(rho/rho1)*p; end if
          call mult(q, nz, p, v)
          tt = dot(p,v,nz,nx,ny); if (tt == 0) exit
          al = rho/tt; x = x+al*p; r = r-al*v; rho1 = rho
          rn = sqrt(dot(r,r,nz,nx,ny)); if (rn <= rel*bn) return
          if (rn /= rn) exit
        end do
      else
        r0 = r; rho1 = 1; al = 1; om = 1; p = 0; v = 0
        do its = 1, itmax
          rho = dot(r0,r,nz,nx,ny)
          if (rho == 0 .or. om == 0) then                  ! restart after a breakdown
            r0 = r; rho = dot(r,r,nz,nx,ny); p = 0; v = 0; al = 1; om = 1; rho1 = 1
          end if
          be = (rho/rho1)*(al/om)
          p = r+be*(p-om*v)
          call precond(a, p, y); call mult(q, nz, y, v)
          tt = dot(r0,v,nz,nx,ny); if (tt == 0) exit
          al = rho/tt; s = r-al*v
          rn = sqrt(dot(s,s,nz,nx,ny))
          if (rn <= rel*bn) then; x = x+al*y; return; end if
          call precond(a, s, z); call mult(q, nz, z, t)
          tt = dot(t,t,nz,nx,ny); if (tt == 0) exit
          om = dot(t,s,nz,nx,ny)/tt
          x = x+al*y+om*z; r = s-om*t; rho1 = rho
          rn = sqrt(dot(r,r,nz,nx,ny)); if (rn <= rel*bn) return
          if (rn /= rn) exit
        end do
      end if
    end associate
    ok = .false.
  end subroutine
end module
