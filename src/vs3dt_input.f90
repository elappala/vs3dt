!> Input (replaces SETUP and VSREAD and the reading part of VSTMER).
!! Scalars come from Fortran namelists; boundary records follow each &period group.
module vs3dt_input
  use vs3dt_par
  use vs3dt_data
  use vs3dt_soil
  use vs3dt_vor
  implicit none
  private
  public :: read_input, read_period, period_t, tout, ntout, vtk, binout, each_period
  type period_t
    real(dp) :: tper=0, dt0=0, tmlt=1.2_dp, dtmax=1.0e30_dp, dtmin=0, tred=0.25_dp, dsmax=1.0e30_dp, sterr=0
  end type
  integer, parameter :: mxt=5000
  real(dp), parameter :: unset=-1.0e35_dp, pi=acos(-1.0_dp)
  real(dp) :: tout(mxt)=huge(1.0_dp)
  logical :: each_period=.true.                             ! save the fields at the end of every period too
  integer :: ntout=0
  logical :: vtk=.true., binout=.true.
  integer :: uper=0, u=0, ios=0
  character(400) :: dir='', msg=''
  logical :: supply_water=.false.                           ! each line of supply_file ends with the number of its water in water_conc
  character(200) :: applications_file='', harvest_file=''
contains
  subroutine nmlerr(grp)
    character(*), intent(in) :: grp
    if (ios > 0) call stop_all('error in input group &'//grp//': '//trim(msg))
  end subroutine

  function path(f) result(p)                               ! file names are relative to the input file
    character(*), intent(in) :: f
    character(800) :: p
    if (f(1:1) == '/') then; p = f; else; p = trim(dir)//f; end if
  end function

  subroutine lower(s)
    character(*), intent(inout) :: s
    integer :: i
    do i = 1, len(s)
      if (s(i:i) >= 'A' .and. s(i:i) <= 'Z') s(i:i) = achar(iachar(s(i:i))+32)
    end do
  end subroutine

  integer function pick(s, list, what)                     ! position of a keyword, counted from zero
    character(*), intent(in) :: s, list(0:), what
    do pick = 0, ubound(list,1)
      if (s == list(pick)) return
    end do
    call stop_all('unknown value "'//trim(s)//'" for '//what)
  end function

  !> Read a global array stored with i fastest, then j, then k. Text (list directed) or raw 8-byte reals (*.bin).
  subroutine readg(f, g)
    character(*), intent(in) :: f
    real(dp), intent(out) :: g(:,:,:)
    integer :: v
    logical :: bin
    bin = index(f,'.bin') > 0
    if (bin) then
      open(newunit=v, file=trim(path(f)), access='stream', form='unformatted', status='old', action='read', iostat=ios)
    else
      open(newunit=v, file=trim(path(f)), status='old', action='read', iostat=ios)
    end if
    if (ios /= 0) call stop_all('cannot open array file '//trim(path(f)))
    if (bin) then; read(v, iostat=ios) g; else; read(v,*,iostat=ios) g; end if
    if (ios /= 0) call stop_all('array file is too short or not numeric: '//trim(path(f)))
    close(v)
  end subroutine

  subroutine read3(f, a)
    character(*), intent(in) :: f
    real(dp), intent(inout) :: a(0:,0:,jl:)
    real(dp), allocatable :: g(:,:,:)
    integer :: k, i, j
    if (f == '') return
    allocate(g(gnx,gny,nz)); call readg(f, g)
    do j = 1, ny; do i = 1, nx; do k = 1, nz; a(k,i,j) = g(gi(i),j+j0,k); end do; end do; end do
  end subroutine

  subroutine read2(f, a)
    character(*), intent(in) :: f
    real(dp), intent(inout) :: a(:,:)
    real(dp), allocatable :: g(:,:,:)
    integer :: i, j
    if (f == '') return
    allocate(g(gnx,gny,1)); call readg(f, g)
    do j = 1, ny; do i = 1, nx; a(i,j) = g(gi(i),j+j0,1); end do; end do
  end subroutine

  subroutine check_groups()                                ! a misspelled group name would otherwise be skipped silently
    character(400) :: l
    character(30) :: w
    integer :: m
    character(12), parameter :: ok(14) = [character(12) :: 'simulation','grid','solver','soil','material','zone', &
        'soil_arrays','initial','et','output','period','table','surface','quality']
    do
      read(u,'(a)',iostat=ios) l; if (ios /= 0) exit
      l = adjustl(l); if (l(1:1) /= '&') cycle
      w = l(2:30); m = scan(w,' /,'); if (m > 0) w = w(:m-1)
      call lower(w)
      if (.not. any(ok == w)) call stop_all('unknown input group &'//trim(w))
    end do
    rewind(u)
  end subroutine

  subroutine read_input(file)
    character(*), intent(in) :: file
    real(dp) :: tstart
    integer :: m
    namelist /simulation/ title, lunit, tunit, munit, gnx, gny, nz, radial, tilt_x, tilt_y, transport, tmax, tstart
    m = index(file,'/',back=.true.); if (m > 0) dir = file(:m)
    base = file; if (index(file,'.',back=.true.) > m) base = file(:index(file,'.',back=.true.)-1)
    open(newunit=u, file=file, status='old', action='read', iostat=ios)
    if (ios /= 0) call stop_all('cannot open input file '//trim(file))
    call check_groups()
    tstart = 0
    read(u,nml=simulation,iostat=ios,iomsg=msg); call nmlerr('simulation')
    if (ios < 0) call stop_all('group &simulation is missing')
    time = tstart
    if (min(gnx,gny,nz) < 1 .or. max(gnx,gny,nz) > maxd) call stop_all('grid dimensions must be 1 to 20000')
    call read_solver()
    call read_grid()
    call read_soil()
    call conductances()
    call read_quality()
    call read_initial()
    call read_et_output(); call read_surface(); if (qual_on) call quality_events()
    if (npicard < 0) npicard = 2; if (nlsearch < 0) nlsearch = 8; if (iprec == 0) iprec = 1   ! without overland flow
    close(u)
    open(newunit=uper, file=file, status='old', action='read')               ! kept open for the stress periods
    allocate(bct(0:nz+1,0:nxu,jl:ju), cbt(0:nz+1,0:nxu,jl:ju), source=0)
    allocate(fixd(0:nz+1,0:nxu,jl:ju), isev(0:nz+1,0:nxu,jl:ju), isdr(0:nz+1,0:nxu,jl:ju), source=.false.)
    call new(bcv); call new(cbv); call new(qsrc); call new(dsrc); call new(qfix); call new(qsol); call new(qev); call new(qtr)
    if (.not. vor) then; call new(qx); call new(qy); end if
    call new(qz)
  end subroutine

  subroutine read_solver()
    character(20) :: method, precond, weighting, advection
    namelist /solver/ method, precond, weighting, npicard, maxit, hclose, rclose, lintol, linmax, dhmax, nlsearch, itgrow, &
                      advection, tweight, ctol, citmax
    method = 'newton'; precond = 'auto'; weighting = 'arithmetic'; advection = 'upstream'
    rewind(u); read(u,nml=solver,iostat=ios,iomsg=msg); call nmlerr('solver')
    call lower(method); call lower(precond); call lower(weighting); call lower(advection)
    newton = pick(method, [character(10) :: 'picard','newton'], 'method') == 1
    iprec = pick(precond, [character(10) :: 'auto','multigrid','ilu','line'], 'precond')   ! auto = 0
    iwt = pick(weighting, [character(10) :: 'geometric','upstream','arithmetic'], 'weighting')
    iadv = pick(advection, [character(10) :: 'central','upstream','tvd'], 'advection')
  end subroutine

  !> Grid geometry. Layers may follow the land surface (top_file) and vary in thickness (dz_file).
  subroutine read_grid()
    real(dp), allocatable :: dx(:), dy(:), dz(:), tp(:,:), a(:,:,:)
    real(dp) :: x0, y0, top
    character(200) :: top_file, dz_file, active_file, voronoi_file
    integer :: i, j
    namelist /grid/ dx, dy, dz, x0, y0, top, top_file, dz_file, active_file, voronoi_file
    allocate(dx(maxd), dy(maxd), dz(maxd)); dx = -1; dy = -1; dz = -1
    x0 = 0; y0 = 0; top = 0; top_file = ''; dz_file = ''; active_file = ''; voronoi_file = ''
    rewind(u); read(u,nml=grid,iostat=ios,iomsg=msg); call nmlerr('grid')
    if (voronoi_file /= '') then
      if (radial .or. gny > 1) call stop_all('a Voronoi grid cannot be radial, and gny must be 1')
      call vor_read(trim(path(voronoi_file)), i)
      if (gnx > 1 .and. gnx /= i) call stop_all('gnx is not the number of cells in voronoi_file')
      gnx = i; ny = 1; call vor_setup(gnx); nx = hier(1)%n
      if (dz_file /= '') dz = 1
      call fill(dz, nz, 'dz')
    else
    if (dy(1) < 0) dy(1) = 1
    call fill(dx, gnx, 'dx'); call fill(dy, gny, 'dy')
    if (dz_file /= '') dz = 1
    call fill(dz, nz, 'dz')
    if (radial .and. gny > 1) call stop_all('radial coordinates need gny = 1')
    allocate(gdx(gnx), gdy(gny), gx(0:gnx), gy(0:gny))
    gdx = dx(1:gnx); gdy = dy(1:gny); gx(0) = x0; gy(0) = y0
    do i = 1, gnx; gx(i) = gx(i-1)+gdx(i); end do
    do j = 1, gny; gy(j) = gy(j-1)+gdy(j); end do
    call par_decomp(gnx, gny, nx, ny)
    call spread_xy()
    end if
    allocate(tp(nx,ny), source=top); call read2(top_file, tp)
    allocate(a(0:nz+1,0:nxu,jl:ju), source=0.0_dp)
    do j = 1, ny; do i = 1, nx; a(1:nz,i,j) = dz(1:nz); end do; end do
    call read3(dz_file, a)
    call layers(tp, a)
    a = 0; a(1:nz,1:nx,1:ny) = 1; call read3(active_file, a); call exch(a, nz, nx, ny)
    allocate(act(0:nz+1,0:nxu,jl:ju)); act = a > 0.5_dp
    act(0,:,:) = .false.; act(nz+1,:,:) = .false.
  contains
    subroutine fill(d, m, what)
      real(dp), intent(inout) :: d(:)
      integer, intent(in) :: m
      character(*), intent(in) :: what
      if (m > 1) then; if (all(d(2:m) < 0)) d(2:m) = d(1); end if
      if (any(d(1:m) <= 0)) call stop_all('&grid '//what//': give one value or a positive value for every cell')
    end subroutine
  end subroutine

  subroutine spread_xy()
    integer :: i, j, g
    allocate(dx(0:nx+1), xc(0:nx+1), dy(0:ny+1), yc(0:ny+1))
    do i = 0, nx+1
      g = min(gnx,max(1,i+i0)); dx(i) = gdx(g); xc(i) = 0.5_dp*(gx(g-1)+gx(g))
      if (i+i0 < 1) xc(i) = xc(i)-dx(i)
      if (i+i0 > gnx) xc(i) = xc(i)+dx(i)
    end do
    do j = 0, ny+1
      g = min(gny,max(1,j+j0)); dy(j) = gdy(g); yc(j) = 0.5_dp*(gy(g-1)+gy(g))
      if (j+j0 < 1) yc(j) = yc(j)-dy(j)
      if (j+j0 > gny) yc(j) = yc(j)+dy(j)
    end do
  end subroutine

  !> Cell thickness, bottoms, elevations of the centres (tilted axes as in VS2DT) and volumes
  subroutine layers(tp, d)
    real(dp), intent(in) :: tp(:,:), d(0:,0:,jl:)
    real(dp) :: z, sx, sy, ct, y
    real(dp), allocatable :: t(:,:,:)
    integer :: i, j, k
    call new(dz); call new(elev); call new(zbot); call new(vol)
    allocate(az(0:nxu,jl:ju)); az = 0
    if (vor) then
      allocate(t(0:max(nz,3)+1,0:nxu,1), source=0.0_dp); allocate(xc(0:nxu), yv(0:nxu))
      do i = 1, nx; t(1,i,1) = cpx(gi(i)); t(2,i,1) = cpy(gi(i)); t(3,i,1) = car(gi(i)); end do
      call exch(t, max(nz,3), nx, ny); xc = t(1,:,1); yv = t(2,:,1)
    end if
    sx = sin(tilt_x*pi/180); sy = sin(tilt_y*pi/180); ct = sqrt(max(0.0_dp,1-sx**2-sy**2))
    do j = 1, ny; do i = 1, nx
      if (vor) then; az(i,j) = car(gi(i)); y = yv(i)
      else; az(i,j) = dx(i)*dy(j); y = yc(j); if (radial) az(i,j) = 2*pi*xc(i)*dx(i); end if
      z = tp(i,j); zbot(0,i,j) = z
      do k = 1, nz
        dz(k,i,j) = d(k,i,j)
        if (dz(k,i,j) <= 0) call stop_all('dz_file holds a thickness that is not positive')
        elev(k,i,j) = (z-0.5_dp*dz(k,i,j))*ct+xc(i)*sx+y*sy
        z = z-dz(k,i,j); zbot(k,i,j) = z; vol(k,i,j) = az(i,j)*dz(k,i,j)
      end do
    end do; end do
    call exch(dz, nz, nx, ny); call exch(elev, nz, nx, ny)
    if (vor) then; do i = 1, nxu; if (i > nx) az(i,1) = max(tiny(1.0_dp), t(3,i,1)); end do; end if
  end subroutine

  !> Material properties by class (VS2DT textural classes), by zone, or cell by cell from array files (POLARIS)
  subroutine read_soil()
    character(20) :: function, sorption
    character(200) :: material_file, ksat_file, ky_ratio_file, kz_ratio_file, ss_file, por_file, thr_file, alpha_file, n_file
    integer :: nmat, default_material, m, id, i, j, k, i1, i2, j1, j2, k1, k2
    real(dp) :: kx, ky_ratio, kz_ratio, ss, por, thr, alpha, n, p5, p6, al, ath, atv, dm, decay, rhob, s1, s2, s3
    real(dp) :: heads(maxtab), thetas(maxtab), krs(maxtab)
    real(dp), allocatable :: tmp(:,:,:)
    namelist /soil/ function, nmat, default_material, material_file, air_entry, vg_l, sorption
    namelist /material/ id, kx, ky_ratio, kz_ratio, ss, por, thr, alpha, n, p5, p6, al, ath, atv, dm, decay, rhob, s1, s2, s3
    namelist /table/ id, heads, thetas, krs
    namelist /zone/ id, i1, i2, j1, j2, k1, k2
    namelist /soil_arrays/ ksat_file, ky_ratio_file, kz_ratio_file, ss_file, por_file, thr_file, alpha_file, n_file
    function = 'vg'; nmat = 1; default_material = 1; material_file = ''; sorption = 'none'
    rewind(u); read(u,nml=soil,iostat=ios,iomsg=msg); call nmlerr('soil')
    call lower(function); call lower(sorption)
    ifun = pick(function, [character(10) :: 'bc','vg','haverkamp','table','rossinimmo','gardner'], 'function')
    isorp = pick(sorption, [character(10) :: 'none','freundlich','langmuir','mm','dd'], 'sorption')
    if (nmat > maxmat) call stop_all('nmat is above 1000')
    rewind(u)
    do m = 1, nmat
      id = m; kx = 1; ky_ratio = 1; kz_ratio = 1; ss = 0; por = 0.3_dp; thr = 0; alpha = 1; n = 2; p5 = 0; p6 = 0
      al = 0; ath = 0; atv = -1; dm = 0; decay = 0; rhob = 0; s1 = 0; s2 = 1; s3 = 1
      read(u,nml=material,iostat=ios,iomsg=msg); call nmlerr('material')
      if (ios < 0) call stop_all('fewer &material groups than nmat')
      if (id < 1 .or. id > maxmat) call stop_all('material id out of range')
      if (ifun == 1 .and. (alpha <= 0 .or. n <= 1)) call stop_all('van Genuchten alpha must be above 0 and n above 1')
      if ((ifun == 0 .or. ifun == 2) .and. alpha >= 0) call stop_all('alpha must be a negative pressure head for this function')
      mkx(id)=kx; mky(id)=ky_ratio; mkz(id)=kz_ratio; mss(id)=ss; mpor(id)=por; mthr(id)=thr; malp(id)=alpha; mvgn(id)=n
      mp5(id)=p5; mp6(id)=p6; mal(id)=al; math(id)=ath; matv(id)=atv; if (atv < 0) matv(id)=ath
      mdm(id)=dm; mlam(id)=decay; mrho(id)=rhob; ms1(id)=s1; ms2(id)=s2; ms3(id)=s3
      if (ifun == 4) call rn_setup(id)
    end do
    if (ifun == 3) then
      allocate(tabh(maxtab,maxmat), tabt(maxtab,maxmat), tabk(maxtab,maxmat), source=0.0_dp); rewind(u)
      do
        id = 1; heads = unset; thetas = 0; krs = 0
        read(u,nml=table,iostat=ios,iomsg=msg); call nmlerr('table'); if (ios < 0) exit
        ntab(id) = count(heads > unset); tabh(:,id) = heads; tabt(:,id) = thetas; tabk(:,id) = krs
        if (ntab(id) < 2) call stop_all('&table needs two or more points')
        if (any(heads(2:ntab(id)) >= heads(1:ntab(id)-1))) call stop_all('&table heads must decrease')
        mpor(id) = thetas(1); mthr(id) = thetas(ntab(id))
      end do
    end if
    allocate(tmp(0:nz+1,0:nxu,jl:ju)); tmp = default_material
    call read3(material_file, tmp)
    rewind(u)
    do
      id = 1; i1 = 1; i2 = gnx; j1 = 1; j2 = gny; k1 = 1; k2 = nz
      read(u,nml=zone,iostat=ios,iomsg=msg); call nmlerr('zone'); if (ios < 0) exit
      do j = max(1,j1-j0), min(ny,j2-j0); do i = 1, nx; do k = max(1,k1), min(nz,k2)
        if (gi(i) >= i1 .and. gi(i) <= i2) tmp(k,i,j) = id
      end do; end do; end do
    end do
    call exch(tmp, nz, nx, ny)
    act = act .and. nint(tmp) /= 0                          ! material 0 marks inactive cells
    allocate(mat(0:nz+1,0:nxu,jl:ju)); mat = max(1,min(maxmat,nint(tmp)))
    if (ifun == 3) then
      do m = 1, maxmat
        if (ntab(m) == 0 .and. any(act .and. mat == m)) call stop_all('a material in the grid has no &table')
      end do
    end if
    ksat_file=''; ky_ratio_file=''; kz_ratio_file=''; ss_file=''; por_file=''; thr_file=''; alpha_file=''; n_file=''
    rewind(u); read(u,nml=soil_arrays,iostat=ios,iomsg=msg); call nmlerr('soil_arrays')
    call cell_properties(ksat_file, ky_ratio_file, kz_ratio_file, ss_file, por_file, thr_file, alpha_file, n_file)
  end subroutine

  !> Spread the class values over the cells, then replace them where an array file is given
  subroutine cell_properties(fk, fy, fz, f1, f2, f3, f4, f5)
    character(*), intent(in) :: fk, fy, fz, f1, f2, f3, f4, f5
    real(dp) :: bad
    call one(ks, mkx, fk); call one(kyr, mky, fy); call one(kzr, mkz, fz)
    call one(ss, mss, f1); call one(por, mpor, f2); call one(thr, mthr, f3); call one(alp, malp, f4); call one(vgn, mvgn, f5)
    bad = count(act(1:nz,1:nx,1:ny) .and. (ks(1:nz,1:nx,1:ny) <= 0 .or. por(1:nz,1:nx,1:ny) <= thr(1:nz,1:nx,1:ny)))
    if (gsum(bad) > 0) call stop_all('active cells with conductivity <= 0 or porosity <= residual moisture content')
    if (ifun == 1) then
      if (any(act(1:nz,1:nx,1:ny) .and. (vgn(1:nz,1:nx,1:ny) <= 1 .or. alp(1:nz,1:nx,1:ny) <= 0))) &
        call stop_all('van Genuchten alpha must be above 0 and n above 1 in every active cell')
    end if
  contains
    subroutine one(a, v, f)
      real(dp), allocatable, intent(inout) :: a(:,:,:)
      real(dp), intent(in) :: v(:)
      character(*), intent(in) :: f
      integer :: i, j, k
      call new(a)
      do j = 1, ny; do i = 1, nx; do k = 1, nz; a(k,i,j) = v(mat(k,i,j)); end do; end do; end do
      call read3(f, a); call exch(a, nz, nx, ny)
    end subroutine
  end subroutine

  !> Harmonic means of saturated conductivity and grid spacing (VSHCMP)
  subroutine conductances()
    integer :: i, j, k
    real(dp) :: tk, k1, k2
    call new(cgz)
    if (vor) then; call vor_conductances(); else
    call new(cgx); call new(cgy); call new(ax); call new(ay)
    do j = 1, ny; do i = 1, nx+1; do k = 1, nz
      if (.not. (act(k,i-1,j) .and. act(k,i,j))) cycle
      tk = 0.5_dp*(dz(k,i-1,j)+dz(k,i,j))
      ax(k,i,j) = tk*dy(j); if (radial) ax(k,i,j) = tk*2*pi*(xc(i)-0.5_dp*dx(i))
      cgx(k,i,j) = 2*ax(k,i,j)*ks(k,i-1,j)*ks(k,i,j)/(ks(k,i-1,j)*dx(i)+ks(k,i,j)*dx(i-1))
    end do; end do; end do
    do j = 1, ny+1; do i = 1, nx; do k = 1, nz
      if (.not. (act(k,i,j-1) .and. act(k,i,j))) cycle
      ay(k,i,j) = 0.5_dp*(dz(k,i,j-1)+dz(k,i,j))*dx(i)
      k1 = ks(k,i,j-1)*kyr(k,i,j-1); k2 = ks(k,i,j)*kyr(k,i,j)
      if (k1 > 0 .and. k2 > 0) cgy(k,i,j) = 2*ay(k,i,j)*k1*k2/(k1*dy(j)+k2*dy(j-1))
    end do; end do; end do
    end if
    do j = 1, ny; do i = 1, nx; do k = 2, nz
      if (.not. (act(k-1,i,j) .and. act(k,i,j))) cycle
      k1 = ks(k-1,i,j)*kzr(k-1,i,j); k2 = ks(k,i,j)*kzr(k,i,j)
      if (k1 > 0 .and. k2 > 0) cgz(k,i,j) = 2*az(i,j)*k1*k2/(k1*dz(k,i,j)+k2*dz(k-1,i,j))
    end do; end do; end do
    if (.not. vor) then; call exch(ax, nz, nx, ny); call exch(ay, nz, nx, ny); end if
  end subroutine

  !> Side faces of a Voronoi grid: harmonic means over the distances from the two points to the face
  subroutine vor_conductances()
    integer :: k, m, p, i, a, b
    real(dp) :: ka, kb, q
    allocate(cgf(nz,nface), af(nz,nface), qf(nz,nface), source=0.0_dp); call new(cgs)
    do m = 1, nface
      a = fa(m); b = fb(m)
      do k = 1, nz
        if (.not. (act(k,a,1) .and. act(k,b,1))) cycle
        af(k,m) = 0.5_dp*(dz(k,a,1)+dz(k,b,1))*fw(m)
        q = fnx(m)**2; ka = ks(k,a,1)*(q+(1-q)*kyr(k,a,1)); kb = ks(k,b,1)*(q+(1-q)*kyr(k,b,1))
        if (ka > 0 .and. kb > 0) cgf(k,m) = af(k,m)*ka*kb/(ka*db(m)+kb*da(m))
      end do
    end do
    do i = 1, nx; do p = hier(1)%ia(i), hier(1)%ia(i+1)-1; cgs(1:nz,i,1) = cgs(1:nz,i,1)+cgf(:,fc(p)); end do; end do
  end subroutine

  subroutine read_initial()
    character(20) :: kind
    character(200) :: head_file, theta_file, wt_file, conc_file, restart_file
    real(dp) :: value, water_table, wt_depth, hmin, conc, cp, r, dr
    real(dp), allocatable :: wt(:,:)
    integer :: i, j, k
    namelist /initial/ kind, value, water_table, wt_depth, wt_file, hmin, head_file, theta_file, conc, conc_file, restart_file
    kind = 'head'; value = 0; water_table = unset; wt_depth = unset; wt_file = ''; hmin = -1.0e30_dp
    head_file = ''; theta_file = ''; conc = 0; conc_file = ''; restart_file = ''
    rewind(u); read(u,nml=initial,iostat=ios,iomsg=msg); call nmlerr('initial')
    call lower(kind)
    call new(h); call new(hold); call new(th); call new(thold); call new(kr); call new(cap); call new(dkr)
    call new(c); call new(cold)
    h = value; c = conc
    select case (kind)
    case ('head'); call read3(head_file, h)
    case ('totalhead'); call read3(head_file, h); h = h-elev
    case ('theta')
      call read3(theta_file, h)
      do j = 1, ny; do i = 1, nx; do k = 1, nz
        if (act(k,i,j)) h(k,i,j) = head_of_theta(h(k,i,j), k, i, j)
      end do; end do; end do
    case ('watertable')                                    ! hydrostatic, not drier than hmin (VS2DT IREAD = 2)
      allocate(wt(nx,ny))
      if (wt_file /= '') then; call read2(wt_file, wt)
      else if (wt_depth > unset) then; wt = zbot(0,1:nx,1:ny)-wt_depth
      else if (water_table > unset) then; wt = water_table
      else; call stop_all('kind="watertable" needs water_table, wt_depth or wt_file')
      end if
      do j = 1, ny; do i = 1, nx; do k = 1, nz
        h(k,i,j) = max(hmin, wt(i,j)-elev(k,i,j))
      end do; end do; end do
    case ('restart'); call restart(restart_file)
    case default; call stop_all('unknown &initial kind "'//trim(kind)//'"')
    end select
    call read3(conc_file, c)
    where (.not. act); h = 0; c = 0; end where
    call exch(h, nz, nx, ny); call exch(c, nz, nx, ny)
    do j = jl, ju; do i = 0, nxu; do k = 1, nz
      if (act(k,i,j)) call soil(h(k,i,j), k, i, j, th(k,i,j), cp, r, dr)
    end do; end do; end do
  end subroutine

  subroutine restart(f)                                    ! last record of a VS3DT field file (*.vsb)
    character(*), intent(in) :: f
    integer :: v, n3(3), nv, m, nn(2), n
    character(8) :: tag, vn
    real(dp) :: t
    real(dp), allocatable :: e(:), g(:,:,:)
    open(newunit=v, file=trim(path(f)), access='stream', form='unformatted', status='old', action='read', iostat=ios)
    if (ios /= 0) call stop_all('cannot open restart file '//trim(path(f)))
    read(v) tag, n3
    if (tag /= merge('VS3DT002','VS3DT001',vor) .or. any(n3 /= [gnx,gny,nz])) call stop_all('restart file does not match this grid')
    m = gnx+gny+2+gnx*gny*(nz+1)
    if (vor) then; read(v) nn; m = 2*nn(1)+2*gnx+(gnx+1+nn(2)+1)/2+gnx*(nz+1); end if
    allocate(e(m), g(gnx,gny,nz)); read(v) e
    do
      read(v,iostat=ios) t, nv; if (ios /= 0) exit
      do m = 1, nv
        read(v,iostat=ios) vn, g; if (ios /= 0) call stop_all('restart file is cut short')
        if (vn == 'HEAD') call loc(h)
        if (vn == 'CONC') call loc(c)
        if (qual_on) then; do n = 1, nq; if (qon(n) .and. vn == upper(qname(n))) call loc(cq(n)%a); end do; end if
      end do
      time = t
    end do
    close(v)
  contains
    subroutine loc(a)
      real(dp), intent(inout) :: a(0:,0:,jl:)
      integer :: i, j, k
      do j = 1, ny; do i = 1, nx; do k = 1, nz; a(k,i,j) = g(gi(i),j+j0,k); end do; end do; end do
    end subroutine
  end subroutine

  subroutine read_et_output()
    integer :: m
    character(200) :: rtdep_file, pet_factor_file, pev_factor_file
    real(dp) :: x(2)
    namelist /et/ npv, etcyc, pev, sres, ha, pet, rtdep, rtbot, rttop, hroot, root_solute, rtdep_file, pet_factor_file, pev_factor_file
    namelist /output/ tout, obs, vtk, binout, each_period
    rtdep_file = ''; pet_factor_file = ''; pev_factor_file = ''
    rewind(u); read(u,nml=et,iostat=ios,iomsg=msg); call nmlerr('et')
    rootmap = rtdep_file /= ''
    allocate(rdxy(nx,ny), petf(nx,ny), pevf(nx,ny)); rdxy = 0; petf = 1; pevf = 1
    call read2(rtdep_file, rdxy); call read2(pet_factor_file, petf); call read2(pev_factor_file, pevf)
    x = [real(dp) :: count(rdxy < 0), count(petf < 0 .or. pevf < 0)]; call gsumv(x)
    if (x(1) > 0) call stop_all('rtdep_file holds a rooting depth below 0')
    if (x(2) > 0) call stop_all('pet_factor_file or pev_factor_file holds a value below 0')
    if (npv < 0 .or. npv > 500) call stop_all('npv must be 0 to 500')
    rewind(u); read(u,nml=output,iostat=ios,iomsg=msg); call nmlerr('output')
    ntout = count(tout < huge(1.0_dp)); nobs = count(obs(1,:) > 0)
    if (ntout > 1) then
      if (any(tout(2:ntout) <= tout(1:ntout-1))) call stop_all('tout must increase')
    end if
    do m = 1, nobs
      if (obs(1,m) > gnx .or. obs(2,m) < 1 .or. obs(2,m) > gny .or. obs(3,m) < 1 .or. obs(3,m) > nz) &
        call stop_all('an observation cell (i,j,k) is outside the grid')
    end do
  end subroutine

  !> Land surface: overland and channel flow, snow and canopy
  subroutine read_surface()
    character(200) :: manning_file, channel_width_file, hollow_file, outlet_width_file, precip_factor_file, temp_offset_file, canopy_file, &
      culvert_file, supply_file, gauge_area_file, cover_file, side_slope_file, bank_height_file
    character(20) :: wave, channel_shape
    real(dp) :: manning, channel_manning, channel_width, side_slope, bank_height, hollow_depth, outlet_slope, slope_min, canopy, snow_start, outlet(3,50), lm, ts, x(3)
    integer :: gauges(2,mxg), m, i, j
    namelist /surface/ overland, wave, manning, manning_file, channel_manning, channel_width, channel_width_file, bank_height, hollow_depth, &
      hollow_file, outlet, outlet_width_file, outlet_slope, slope_min, gauges, precip_factor_file, temp_offset_file, canopy, canopy_file, &
      melt_factor, t_snow, t_rain, t_melt, snow_start, culvert_file, supply_file, gauge_area_file, cover_file, channel_shape, side_slope, side_slope_file, bank_height_file
    allocate(rough(0:nxu,jl:ju), chw(0:nxu,jl:ju), chz(0:nxu,jl:ju), bank(0:nxu,jl:ju), hollow(0:nxu,jl:ju), source=0.0_dp)
    allocate(outw(nx,ny), pfac(nx,ny), toff(nx,ny), cancap(nx,ny), snow(nx,ny), can(nx,ny), rain(nx,ny), fsnow(nx,ny), qmelt(nx,ny), &
             qpr(nx,ny), ecan(nx,ny), dsnow(nx,ny), dcan(nx,ny), pstor(nx,ny), qout(nx,ny), source=0.0_dp)
    overland = .true.; wave = 'diffusive'; manning = 0.05_dp; manning_file = ''; channel_manning = 0.035_dp; channel_width = 0; channel_width_file = ''
    channel_shape = 'wide'; side_slope = 0; side_slope_file = ''; bank_height_file = ''
    bank_height = 1.0e30_dp; hollow_depth = 0; hollow_file = ''; outlet = -1; outlet_width_file = ''; outlet_slope = 0.001_dp; slope_min = 1.0e-5_dp
    gauges = 0; precip_factor_file = ''; temp_offset_file = ''; canopy = 0; canopy_file = ''; snow_start = 0; culvert_file = ''; supply_file = ''; gauge_area_file = ''; cover_file = ''
    rewind(u); read(u,nml=surface,iostat=ios,iomsg=msg); call nmlerr('surface')
    if (ios < 0) then; overland = .false.; pfac = 1; return; end if
    surf_on = .true.; call lower(wave); kinwave = pick(wave, [character(10) :: 'diffusive','kinematic'], 'wave') == 1
    call lower(channel_shape); trapez = pick(channel_shape, [character(10) :: 'wide','trapezoid'], 'channel_shape') == 1
    rough = manning; chw = channel_width; chz = side_slope; bank = bank_height; hollow = hollow_depth; pfac = 1; toff = 0; cancap = canopy; snow = snow_start
    call read2(manning_file, rough(1:,1:)); call read2(channel_width_file, chw(1:,1:)); call read2(hollow_file, hollow(1:,1:))
    call read2(side_slope_file, chz(1:,1:)); call read2(bank_height_file, bank(1:,1:))
    if (.not. trapez .and. any(chz /= 0)) call stop_all("side_slope needs channel_shape = 'trapezoid'")
    call read2(outlet_width_file, outw); call read2(precip_factor_file, pfac); call read2(temp_offset_file, toff); call read2(canopy_file, cancap)
    chn = channel_manning; outslope = outlet_slope; smin = slope_min
    select case (lunit); case ('m','M'); lm = 1; case ('cm'); lm = 0.01_dp; case ('ft'); lm = 0.3048_dp; case ('mm'); lm = 0.001_dp
    case default; lm = 0; end select
    select case (tunit); case ('s','sec'); ts = 1; case ('min'); ts = 60; case ('h','hr'); ts = 3600; case ('d','day'); ts = 86400; case ('yr'); ts = 86400*365.25_dp
    case default; ts = 0; end select
    if (overland) then
      if (lm*ts <= 0) call stop_all('&surface needs lunit m, cm, mm or ft and tunit s, min, h, d or yr')
      if (radial .or. tilt_x /= 0 .or. tilt_y /= 0) call stop_all('overland flow needs a grid that is not radial or tilted; use top_file for slopes')
      hunit = 0.1_dp/lm                                    ! 0.1 m in the units of the model
      if (npicard < 0) npicard = 0; if (nlsearch < 0) nlsearch = 3; if (iprec == 0) iprec = 2
      manc = ts*lm**(-1.0_dp/3)                            ! n is always in s/m^(1/3)
      culvg = 2*9.81_dp*ts*ts/lm; if (culvert_file /= '') call read_culverts(culvert_file)
      x = [real(dp) :: count(act(2:nz,1:nx,1:ny) .and. .not. spread(act(1,1:nx,1:ny),1,nz-1)), &
           count(act(1,1:nx,1:ny) .and. (rough(1:nx,1:ny) <= 0)), count(chw < 0 .or. hollow < 0 .or. chz < 0 .or. bank < 0)]; call gsumv(x)
      if (x(1) > 0) call stop_all('with overland flow the top layer must be active in every column that has active cells')
      if (x(2) > 0) call stop_all('Manning roughness must be above 0')
      if (x(3) > 0) call stop_all('the width, side slope or bank height of a channel, or hollow_file, holds a value below 0')
      if (chn <= 0 .or. outslope <= 0 .or. smin <= 0) call stop_all('channel_manning, outlet_slope and slope_min must be above 0')
    end if
    do m = 1, size(outlet,2)
      if (outlet(1,m) < 1) cycle
      if (outlet(1,m) > gnx .or. outlet(2,m) < 1 .or. outlet(2,m) > gny) call stop_all('an outlet (i, j, width) is outside the grid')
      do j = 1, ny; do i = 1, nx
        if (gi(i) == nint(outlet(1,m)) .and. j+j0 == nint(outlet(2,m))) then
          outw(i,j) = outlet(3,m); if (outw(i,j) <= 0) outw(i,j) = sqrt(az(i,j))
        end if
      end do; end do
    end do
    ngauge = count(gauges(1,:) > 0); gauge = gauges
    do m = 1, ngauge
      if (gauge(1,m) > gnx .or. gauge(2,m) < 1 .or. gauge(2,m) > gny) call stop_all('a gauge (i, j) is outside the grid')
    end do
    if (gauge_area_file /= '') call read_areas(gauge_area_file)
    if (supply_file /= '') call read_supply(supply_file)
    if (cover_file /= '') call read_cover(cover_file)
    x(1) = count(pfac < 0 .or. cancap < 0); call gsumv(x(1:1))
    if (x(1) > 0) call stop_all('precip_factor_file or canopy_file holds a value below 0')
  end subroutine

  !> Areas above the gauges, as one number for each column: the sum of 2**(m-1) over the gauges m that lie downstream of it
  subroutine read_areas(file)
    character(*), intent(in) :: file
    real(dp), allocatable :: t(:,:,:)
    real(dp) :: x(mxg)
    integer :: m
    if (ngauge > 50) call stop_all('gauge_area_file works with at most 50 gauges')
    allocate(t(0:nz+1,0:nxu,jl:ju), garea(0:nxu,jl:ju)); t = 0
    call read2(file, t(1,1:,1:)); if (any(t(1,1:nx,1:ny) < 0)) call stop_all('gauge_area_file holds a value below 0')
    call exch(t, nz, nx, ny); garea = nint(t(1,:,:), 8); x = 0
    do m = 1, ngauge; x(m) = count(btest(garea(1:nx,1:ny), m-1)); end do
    call gsumv(x); gwhole = x > 0
  end subroutine

  !> Culverts: the number of them, then for each the two columns (grid numbers, i+(j-1)*nx), width, height, coefficient, height of the road
  subroutine read_culverts(file)
    character(*), intent(in) :: file
    integer :: m, uc, n
    open(newunit=uc, file=path(file), status='old', action='read', iostat=ios)
    if (ios /= 0) call stop_all('cannot open culvert_file '//trim(file))
    read(uc,*,iostat=ios) n
    if (ios /= 0 .or. n < 0) call stop_all('the first line of culvert_file must hold the number of culverts')
    allocate(culv(2,n), culvert(4,n))
    do m = 1, n
      read(uc,*,iostat=ios) culv(:,m), culvert(:,m)
      if (ios /= 0) call stop_all('culvert_file: each line needs two columns, width, height, coefficient and height of the road')
      if (any(culv(:,m) < 1) .or. any(culv(:,m) > gnx*gny)) call stop_all('culvert_file: a column is outside the grid')
      if (any(culvert(1:3,m) <= 0) .or. culvert(4,m) < 0) call stop_all('culvert_file: width, height and coefficient must be above 0')
    end do
    close(uc); nculv = n
  end subroutine

  !> Water brought to columns or taken from them. First the number of lines, then for each: from, until, column (i+(j-1)*nx),
  !> layer (0 = the lowest active one), volume per time (above 0), kind: 1 irrigation, 2 discharge into the stream, 3 withdrawal
  subroutine read_supply(file)
    character(*), intent(in) :: file
    integer :: m, us, n, c, k, kind, i, j, w
    real(dp) :: t(2), q
    integer, allocatable :: li(:), lj(:)
    open(newunit=us, file=path(file), status='old', action='read', iostat=ios)
    if (ios /= 0) call stop_all('cannot open supply_file '//trim(file))
    read(us,*,iostat=ios) n
    if (ios /= 0 .or. n < 0) call stop_all('the first line of supply_file must hold the number of lines that follow')
    allocate(supc(4,n), supr(3,n), supq(n)); call local_columns(li, lj)
    allocate(qirr(nx,ny), qdis(nx,ny), rwd(nz,nx,ny), qwd(nz,nx,ny), source=0.0_dp)
    do m = 1, n
      if (supply_water) then; read(us,*,iostat=ios) t, c, k, q, kind, w; else; read(us,*,iostat=ios) t, c, k, q, kind; w = kind; end if
      if (ios /= 0) call stop_all('supply_file: each line needs from, until, column, layer, volume per time, kind'//merge(', water','       ',supply_water))
      if (w < 1 .or. w > size(water_conc,2)) call stop_all('supply_file: the number of the water must be 1 to 50')
      if (c < 1 .or. c > gnx*gny .or. k < 0 .or. k > nz) call stop_all('supply_file: a column or layer is outside the grid')
      if (q < 0 .or. kind < 1 .or. kind > 3) call stop_all('supply_file: the rate must not be below 0, and the kind must be 1, 2 or 3')
      if (li(c) == 0) cycle                                ! another process has this column
      i = li(c); j = lj(c)
      if (.not. any(act(:,i,j))) call stop_all('supply_file: a column has no active cell')
      if (kind == 3) then
        if (k == 0) then; do k = nz, 1, -1; if (act(k,i,j)) exit; end do; end if
        if (.not. act(k,i,j)) call stop_all('supply_file: a withdrawal is in a cell that is not active')
      else
        k = 1; if (.not. act(1,i,j)) call stop_all('supply_file: the top cell of a column is not active')
      end if
      nsup = nsup+1; supc(:,nsup) = [k, i, j, kind]; supr(:,nsup) = [t, q]; supq(nsup) = w
    end do
    close(us)
  end subroutine

  function upper(s) result(t)
    character(*), intent(in) :: s
    character(8) :: t
    integer :: i
    t = s; do i = 1, 8; if (t(i:i) >= 'a' .and. t(i:i) <= 'z') t(i:i) = achar(iachar(t(i:i))-32); end do
  end function

  !> Local numbers of the columns, by grid number i+(j-1)*nx; 0 = another process has the column
  subroutine local_columns(li, lj)
    integer, allocatable, intent(out) :: li(:), lj(:)
    integer :: i, j, c
    allocate(li(gnx*gny), lj(gnx*gny)); li = 0; lj = 0
    do j = 1, ny; do i = 1, nx; c = gi(i)+(j+j0-1)*gnx; li(c) = i; lj(c) = j; end do; end do
  end subroutine

  !> Opens a file of events and reads the number of its lines
  subroutine event_file(file, what, v, n)
    character(*), intent(in) :: file, what
    integer, intent(out) :: v, n
    open(newunit=v, file=path(file), status='old', action='read', iostat=ios)
    if (ios /= 0) call stop_all('cannot open '//what//' '//trim(file))
    read(v,*,iostat=ios) n
    if (ios /= 0 .or. n < 0) call stop_all('the first line of '//what//' must hold the number of lines that follow')
  end subroutine

  !> Cover that changes, as after a harvest: from, until, column, factor on the demand of the plants, factor on the evaporation from the soil
  subroutine read_cover(file)
    character(*), intent(in) :: file
    integer :: v, n, m, c
    integer, allocatable :: li(:), lj(:)
    real(dp) :: r(4)
    call event_file(file, 'cover_file', v, n); allocate(covc(2,n), covr(4,n)); call local_columns(li, lj)
    allocate(petf0, source=petf); allocate(pevf0, source=pevf)
    do m = 1, n
      read(v,*,iostat=ios) r(1:2), c, r(3:4)
      if (ios /= 0) call stop_all('cover_file: each line needs from, until, column, factor for the plants, factor for the soil')
      if (c < 1 .or. c > gnx*gny .or. r(3) < 0 .or. r(4) < 0) call stop_all('cover_file: a column is outside the grid or a factor is below 0')
      if (li(c) == 0) cycle
      ncover = ncover+1; covc(:,ncover) = [li(c), lj(c)]; covr(:,ncover) = r
    end do
    close(v)
  end subroutine

  !> Water quality: which constituents, their concentrations in what comes in, their rates, and the maps of the start and of the land
  subroutine read_quality()
    character(8) :: constituents(nq)
    character(200) :: do_file, no3_file, cl_file, bod_file, no3_land_file, cl_land_file, bod_land_file, plant_file, residue_file, sod_factor_file, f(nq), g(nq)
    real(dp) :: init_conc(nq), land(nq), plant_n, residue_n, lm, ts, x(3)
    integer :: s, m, i, j
    namelist /quality/ constituents, init_conc, ground_conc, rain_conc, water_conc, supply_water, land, uptake, uptake_max, do_file, no3_file, cl_file, bod_file, &
      no3_land_file, cl_land_file, bod_land_file, applications_file, harvest_file, plant_n, residue_n, plant_file, residue_file, temperature, k_bod_soil, &
      k_bod_water, v_settle, k_denit_soil, v_denit_water, soil_o2, k_air, sod, sod_factor_file, kl_min, reaeration, k_o2, k_inhibit, carbon_depth, carbon_deep, k_litter, k_mineral, leach_depth
    real(dp) :: temperature, sod
    constituents = ''; constituents(1:4) = [character(8) :: 'do','no3','cl','bod']; init_conc = 0; ground_conc = unset; land = 0; plant_n = 4; residue_n = 4
    do_file=''; no3_file=''; cl_file=''; bod_file=''; no3_land_file=''; cl_land_file=''; bod_land_file=''; plant_file=''; residue_file=''; sod_factor_file=''; temperature = q_temp; sod = sod20
    water_conc(1,:) = -1                                     ! oxygen below 0 = saturated
    rewind(u); read(u,nml=quality,iostat=ios,iomsg=msg); call nmlerr('quality'); if (ios < 0) return
    qual_on = .true.; q_temp = temperature; sod20 = sod
    do m = 1, nq
      call lower(constituents(m)); if (constituents(m) == '') cycle
      s = findloc(qname, constituents(m)(1:4), 1); if (s == 0 .or. len_trim(constituents(m)) > 4) call stop_all('unknown constituent "'//trim(constituents(m))//'": use do, no3, cl or bod')
      qon(s) = .true.
    end do
    select case (lunit); case ('m','M'); lm = 1; case ('cm'); lm = 0.01_dp; case ('ft'); lm = 0.3048_dp; case ('mm'); lm = 0.001_dp
    case default; lm = 0; end select
    select case (tunit); case ('s','sec'); ts = 1; case ('min'); ts = 60; case ('h','hr'); ts = 3600; case ('d','day'); ts = 86400; case ('yr'); ts = 86400*365.25_dp
    case default; ts = 0; end select
    if (lm*ts <= 0 .or. radial) call stop_all('&quality needs lunit m, cm, mm or ft, tunit s, min, h, d or yr, and a grid that is not radial')
    lenm = lm; timed = ts/86400
    where (ground_conc <= unset); ground_conc = init_conc; end where
    if (any(init_conc < 0) .or. any(rain_conc(2:) < 0) .or. any(water_conc(2:,:) < 0) .or. any(land < 0) .or. any(uptake < 0)) call stop_all('&quality holds a value below 0 (only do may be below 0 in rain_conc and water_conc: saturated)')
    if (min(k_bod_soil,k_bod_water,v_settle,k_denit_soil,v_denit_water,soil_o2,k_air,sod20,kl_min,reaeration,k_litter,k_mineral) < 0) call stop_all('&quality: a rate is below 0')
    if (min(k_o2,k_inhibit,carbon_depth) <= 0) call stop_all('&quality: k_o2, k_inhibit and carbon_depth must be above 0')
    f = [do_file, no3_file, cl_file, bod_file]; g = [character(200) :: '', no3_land_file, cl_land_file, bod_land_file]
    allocate(q_land(nq,nx,ny), plantn(nx,ny), residue(nx,ny))
    do s = 1, nq
      q_land(s,:,:) = land(s); if (g(s) /= '') then; plantn = 0; call read2(g(s), plantn); q_land(s,:,:) = plantn; end if
      if (.not. qon(s)) cycle
      call new(cq(s)%a); cq(s)%a = init_conc(s); call read3(f(s), cq(s)%a); where (.not. act); cq(s)%a = 0; end where
    end do
    plantn = plant_n; residue = residue_n; call read2(plant_file, plantn); call read2(residue_file, residue)
    allocate(sodm(nx,ny), source=1.0_dp); call read2(sod_factor_file, sodm); sodm = sod20*sodm
    x = [real(dp) :: count(q_land < 0), count(plantn < 0), count(residue < 0)+count(sodm < 0)]; call gsumv(x); if (any(x > 0)) call stop_all('&quality: a map of loads, of nitrogen or of sod_factor_file holds a value below 0')
    do j = 1, ny; do i = 1, nx                             ! nothing grows or is spread outside the active grid
      if (.not. any(act(:,i,j))) then; q_land(:,i,j) = 0; plantn(i,j) = 0; residue(i,j) = 0; end if
    end do; end do
    do j = 1, ny; plantn(:,j) = plantn(:,j)*az(1:nx,j)/lm; residue(:,j) = residue(:,j)*az(1:nx,j)/lm; end do     ! g/m2 to mass in the units of the model
  end subroutine

  !> What is spread on the land, and harvests
  subroutine quality_events()
    integer :: v, n, m, c, k, s, i, j, na, nh
    integer, allocatable :: li(:), lj(:)
    real(dp) :: r(3)
    call local_columns(li, lj); na = 0; nh = 0
    if (applications_file /= '') then
      call event_file(applications_file, 'applications_file', v, n); allocate(app_c(3,n), app_s(n), app_r(3,n))
      do m = 1, n
        read(v,*,iostat=ios) r(1:2), c, k, s, r(3)
        if (ios /= 0) call stop_all('applications_file: each line needs from, until, column, layer, constituent (1 do, 2 no3, 3 cl, 4 bod), g/day')
        if (c < 1 .or. c > gnx*gny .or. k < 1 .or. k > nz .or. s < 1 .or. s > nq .or. r(3) < 0) call stop_all('applications_file: a column, layer or constituent does not exist, or a rate is below 0')
        if (li(c) == 0) cycle
        i = li(c); j = lj(c); if (.not. act(k,i,j)) call stop_all('applications_file: a cell is not active')
        na = na+1; app_c(:,na) = [k, i, j]; app_s(na) = s; app_r(:,na) = r
      end do
      close(v); app_c = app_c(:,1:na); app_s = app_s(1:na); app_r = app_r(:,1:na)
    else; allocate(app_c(3,0), app_s(0), app_r(3,0)); end if
    if (harvest_file /= '') then
      call event_file(harvest_file, 'harvest_file', v, n); allocate(hvc(2,n), hvt(n), hvf(2,n))
      do m = 1, n
        read(v,*,iostat=ios) r(1), c, r(2:3)
        if (ios /= 0) call stop_all('harvest_file: each line needs time, column, share of the nitrogen taken away, share left as residue')
        if (c < 1 .or. c > gnx*gny .or. min(r(2),r(3)) < 0 .or. r(2)+r(3) > 1) call stop_all('harvest_file: a column is outside the grid, or the shares are not between 0 and 1')
        if (li(c) == 0) cycle
        nh = nh+1; hvc(:,nh) = [li(c), lj(c)]; hvt(nh) = r(1); hvf(:,nh) = r(2:3)
      end do
      close(v); hvc = hvc(:,1:nh); hvt = hvt(1:nh); hvf = hvf(:,1:nh)
    else; allocate(hvc(2,0), hvt(0), hvf(2,0)); end if
  end subroutine

  !> Next stress (recharge) period: &period, then boundary records up to a line that says END.
  subroutine read_period(p, more)
    type(period_t), intent(out) :: p
    logical, intent(out) :: more
    real(dp) :: tper, dt0, tmlt, dtmax, dtmin, tred, dsmax, sterr
    logical :: evap, plants, clear
    integer :: i, j, k
    real(dp), allocatable :: t(:,:,:)
    namelist /period/ tper, dt0, tmlt, dtmax, dtmin, tred, dsmax, sterr, pond, evap, plants, clear, pev_now, pet_now, &
                      precip_now, temp_now, canopy, canopy_now, water_temp
    real(dp) :: pev_now, pet_now, precip_now, temp_now, canopy_now, water_temp
    logical :: canopy
    more = .false.
    tper = -1; dt0 = 0; tmlt = 1.2_dp; dtmax = 1.0e30_dp; dtmin = 0; tred = 0.25_dp; dsmax = 1.0e30_dp; sterr = 0
    evap = bcit; plants = etsim; clear = .false.; pev_now = -1; pet_now = -1; precip_now = -1; temp_now = -999; canopy = .true.; canopy_now = 1; water_temp = -999
    read(uper,nml=period,iostat=ios,iomsg=msg); call nmlerr('period')
    if (ios < 0 .or. tper < 0) return
    more = .true.
    bcit = evap; etsim = plants; ppev = pev_now; ppet = pet_now
    if ((bcit .or. etsim) .and. npv < 1) call stop_all('evap or plants is on but &et is missing')
    if (dt0 <= 0) dt0 = tper/100
    if (dtmin <= 0) dtmin = 1.0e-8_dp*tper
    p = period_t(tper, dt0, tmlt, dtmax, dtmin, tred, dsmax, sterr)
    if (clear) then; bct = 0; cbt = 0; bcv = 0; cbv = 0; isev = .false.; isdr = .false.; end if
    pnow = precip_now; tnow = temp_now; canopy_on = canopy; cannow = canopy_now; wtemp = water_temp
    if (pnow >= 0 .and. .not. surf_on) call stop_all('precip_now needs the group &surface')
    call records(uper)
    if (pnow >= 0) then                                    ! rain falls on every column; a top cell without a boundary gets the ponding limit
      where (act(1,1:nx,1:ny) .and. bct(1,1:nx,1:ny) == bt_none); bct(1,1:nx,1:ny) = bt_flux; bcv(1,1:nx,1:ny) = 0; end where
    end if
    do j = 1, ny; do i = 1, nx; do k = 1, nz
      if (.not. act(k,i,j)) then; bct(k,i,j) = 0; isev(k,i,j) = .false.; isdr(k,i,j) = .false.; end if
      select case (bct(k,i,j))
      case (bt_head); fixd(k,i,j) = .true.; h(k,i,j) = bcv(k,i,j)
      case (bt_seep); fixd(k,i,j) = .false.
      case default; fixd(k,i,j) = .false.
      end select
      if (cbt(k,i,j) == 1) c(k,i,j) = cbv(k,i,j)
    end do; end do; end do
    allocate(t(0:nz+1,0:nxu,jl:ju)); t = merge(1.0_dp,0.0_dp,cbt == 1); call exch(t, nz, nx, ny)
    where (t > 0.5_dp); cbt = 1; end where
    call exch(c, nz, nx, ny)
  end subroutine

  recursive subroutine records(v)
    integer, intent(in) :: v
    character(400) :: l
    character(80) :: w(12)
    integer :: n, m, vv, i, j, k, r(6), k1, k2
    real(dp) :: val, cv
    real(dp), allocatable :: a(:,:)
    do
      read(v,'(a)',iostat=ios) l
      if (ios /= 0) then
        if (v == uper) call stop_all('the boundary records of a period must finish with END')
        return
      end if
      m = scan(l,'!#'); if (m > 0) l = l(:m-1)
      call split(l, w, n); if (n == 0) cycle
      call lower(w(1))
      if (w(1) == 'end') return
      if (w(1) == 'file') then
        open(newunit=vv, file=trim(path(w(2))), status='old', action='read', iostat=ios)
        if (ios /= 0) call stop_all('cannot open boundary file '//trim(path(w(2))))
        call records(vv); close(vv); cycle
      end if
      if (w(1) == 'fluxmap') then                          ! fluxmap file [cin conc]: one flux for the top cell of every column
        allocate(a(nx,ny)); call read2(trim(w(2)), a)
        cv = 0; if (n >= 4) cv = num(w(4),l)
        do j = 1, ny; do i = 1, nx
          k = ktop(i,j); if (k > 0) call apply('flux', k, i, j, a(i,j), 'cin', cv)
        end do; end do
        deallocate(a); cycle
      end if
      if (n < 7) call stop_all('boundary record needs: type i1 i2 j1 j2 k1 k2 value : '//trim(l))
      do m = 1, 6; r(m) = nint(num(w(m+1),l)); end do
      if (r(1) < 1 .or. r(2) > gnx .or. r(3) < 1 .or. r(4) > gny .or. r(6) > nz .or. r(1) > r(2) .or. r(3) > r(4)) &
        call stop_all('boundary record is outside the grid: '//trim(l))
      val = 0; if (n >= 8) val = num(w(8),l)
      cv = 0; if (n >= 10) cv = num(w(10),l)
      if (n >= 9) then; call lower(w(9)); else; w(9) = 'cin'; end if
      do j = max(1,r(3)-j0), min(ny,r(4)-j0); do i = 1, nx
        if (gi(i) < r(1) .or. gi(i) > r(2)) cycle
        k1 = r(5); k2 = r(6)
        if (k1 == 0) then; k1 = ktop(i,j); k2 = k1; if (k1 == 0) cycle; end if   ! 0 0 = highest active cell
        do k = k1, k2; call apply(w(1), k, i, j, val, w(9), cv); end do
      end do; end do
    end do
  end subroutine

  integer function ktop(i, j)
    integer, intent(in) :: i, j
    do ktop = 1, nz
      if (act(ktop,i,j)) return
    end do
    ktop = 0
  end function

  subroutine apply(w, k, i, j, val, ct, cv)
    character(*), intent(in) :: w, ct
    integer, intent(in) :: k, i, j
    real(dp), intent(in) :: val, cv
    if (.not. act(k,i,j)) return
    select case (w)
    case ('phead'); bct(k,i,j) = bt_head; bcv(k,i,j) = val
    case ('thead'); bct(k,i,j) = bt_head; bcv(k,i,j) = val-elev(k,i,j)
    case ('flux');  bct(k,i,j) = bt_flux; bcv(k,i,j) = val*az(i,j)
    case ('well');  bct(k,i,j) = bt_qvol; bcv(k,i,j) = val
    case ('seep');  bct(k,i,j) = bt_seep; bcv(k,i,j) = 0
    case ('drain'); isdr(k,i,j) = .true.
    case ('evap');  isev(k,i,j) = .true.
    case ('none');  bct(k,i,j) = bt_none; bcv(k,i,j) = 0; isdr(k,i,j) = .false.; isev(k,i,j) = .false.
    case ('conc')
    case default; call stop_all('unknown boundary type '//trim(w))
    end select
    select case (ct)
    case ('cin');   if (w /= 'evap') then; cbt(k,i,j) = 0; cbv(k,i,j) = cv; end if
    case ('cfix');  cbt(k,i,j) = 1; cbv(k,i,j) = cv
    case ('mflux'); cbt(k,i,j) = 2; cbv(k,i,j) = cv*az(i,j)
    case default; call stop_all('unknown concentration type '//trim(ct)//' (cin, cfix or mflux)')
    end select
  end subroutine

  real(dp) function num(s, l)
    character(*), intent(in) :: s, l
    integer :: e
    read(s,*,iostat=e) num
    if (e /= 0) call stop_all('not a number: "'//trim(s)//'" in: '//trim(l))
  end function

  subroutine split(l, w, n)
    character(*), intent(in) :: l
    character(*), intent(out) :: w(:)
    integer, intent(out) :: n
    integer :: a, i
    n = 0; w = ''; a = 0
    do i = 1, len_trim(l)+1
      if (i <= len_trim(l)) then
        if (index(' ,'//achar(9), l(i:i)) == 0) then; if (a == 0) a = i; cycle; end if
      end if
      if (a > 0) then
        n = n+1; if (n > size(w)) call stop_all('too many items on a boundary record')
        w(n) = l(a:i-1); a = 0
      end if
    end do
  end subroutine
end module
