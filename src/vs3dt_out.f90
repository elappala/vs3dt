!> Output (replaces VSOUTP, VSOUT and the printing part of VSFLUX).
module vs3dt_out
  use, intrinsic :: iso_fortran_env, only: int32, real32
  use vs3dt_par
  use vs3dt_data
  use vs3dt_flow, only: stor
  use vs3dt_vor, only: hier, nvert, vx, vy, cvp, cvi, cpx, cpy, ccx, ccy, car, fc, fs, fnx, fny, fmx, fmy, worst, wmin
  use vs3dt_surf, only: surf_store, surf_out, qof, qox, qoy
  use vs3dt_tran, only: crin, crout, crdec, cstore
  use vs3dt_qual, only: qual_maps
  use vs3dt_input, only: vtk, binout, tout, ntout
  implicit none
  private
  public :: out_init, out_fields, out_step, out_end, budget
  integer :: ul=-1, uo=-1, ub=-1, uf=-1, nfield=0
  real(dp) :: cin(nb)=0, cout(nb)=0, cst=0, min_(nb)=0, mout(nb)=0, mst=0, mdec=0, rin(nb), rout(nb), rst
  real(dp), allocatable :: gzb(:,:,:)
  ! --- hydrologic cycle: rates by column added up as depths (cum), and totals of the grid
  integer, parameter :: nc=15, ns=5
  integer, parameter :: c_rain=1, c_snow=2, c_can=3, c_melt=4, c_inf=5, c_exf=6, c_rec=7, c_soil=8, c_open=9, c_tran=10, c_out=11, c_net=12, &
       c_irr=13, c_dis=14, c_wdr=15
  character(16), parameter :: cname(nc) = [character(16) :: 'precipitation','snowfall','canopy_evap','snowmelt','infiltration','exfiltration', &
       'recharge','soil_evap','open_water_evap','transpiration','stream_outflow','net_to_surface', &
       'irrigation','discharges','withdrawals']
  character(16), parameter :: sname(ns) = [character(16) :: 'canopy','snow','surface_water','soil_water','groundwater']
  character(8), parameter :: mname(13) = [character(8) :: 'DEPTH','FLOW','SNOW','CANOPY','PRECIP','CANEVAP','MELT','INFIL','EXFIL','RECHARGE', &
       'SOILEVAP','OPENEVAP','TRANSP']
  integer :: uc=-1, us=-1, um=-1
  real(dp) :: ctot(nc)=0, crate(nc)=0, store(ns)=0, store0(ns)=0
  real(dp), allocatable :: cum(:,:,:), qthru(:,:)
contains
  !> Zero for a number whose exponent has three digits: Fortran writes 1.0E-104 as 1.0-104, which other programs cannot read.
  elemental real(dp) function small0(x)
    real(dp), intent(in) :: x
    small0 = merge(0.0_dp, x, abs(x) < 1e-99_dp)
  end function small0

  subroutine out_init(file)
    character(*), intent(in) :: file
    real(dp), allocatable :: g(:,:,:)
    integer :: m, k
    character(8), parameter :: fn(0:5) = [character(8) :: 'BC','VG','HAVERKAM','TABLE','ROSSI-N','GARDNER']
    character(10), parameter :: wn(0:2) = [character(10) :: 'geometric','upstream','arithmetic'], &
        pn(3) = [character(10) :: 'multigrid','ILU(0)','line']
    real(dp) :: n
    n = gsum(real(count(act(1:nz,1:nx,1:ny)),dp))
    if (me == 0) then; allocate(g(gnx,gny,nz), gzb(gnx,gny,0:nz)); else; allocate(g(1,1,1)); end if
    call gather3(zbot, nz, nx, ny, g); if (me == 0) gzb(:,:,1:nz) = g
    call gather3(dz, nz, nx, ny, g); if (me == 0) gzb(:,:,0) = gzb(:,:,1)+g(:,:,1)
    allocate(cum(nc,nx,ny), qthru(nx,ny), source=0.0_dp); call stores(); store0 = store
    if (me /= 0) return
    if (surf_on) then                                       ! the first line holds the stores at the start
      call cycle_files(); write(uc,'(es16.9,a,es12.5)',advance='no') time, ',', 0.0_dp
      do m = 1, nc; write(uc,'(a,es13.6)',advance='no') ',', 0.0_dp; end do
      do m = 1, ns; write(uc,'(a,es16.9)',advance='no') ',', store(m); end do
      write(uc,*)
    end if
    open(newunit=ul, file=trim(base)//'.lst', status='replace')
    do m = 1, 2
      k = merge(6, ul, m == 1)
      write(k,'(1x,a)') repeat('=',78), 'VS3DT version '//version//'  variably saturated flow and solute transport in 3 dimensions', &
        'From VS2D/VS2DT (Lappala, Healy and Weeks, 1987; Healy, 1990), U.S. Geological Survey', repeat('=',78)
      write(k,'(1x,a)') trim(title)
      if (vor) then
        write(k,'(1x,a,3(i0,a),i0)') 'Voronoi grid ', gnx, ' columns x ', nz, ' layers, ', nint(n), ' active cells;  processes ', np
        write(k,'(1x,3(a,es9.2),2a,f5.1,a)') 'column areas ', minval(car), ' to ', maxval(car), ', smallest face ', wmin, ' '//trim(lunit), &
          ';  largest angle between flow line and face normal ', worst, ' degrees'
      else
      write(k,'(1x,a,3(i0,a),i0,a,i0,a,i0,a)') 'grid ', gnx, ' x ', gny, ' x ', nz, ' cells, ', nint(n), ' active;  processes ', px, ' x ', py
      end if
      write(k,'(1x,8a)') 'soil functions ', trim(fn(ifun)), ';  conductivity weighting ', trim(wn(iwt)), &
        ';  solver ', trim(merge('Newton','Picard',newton)), ', ', trim(pn(iprec))
      write(k,'(1x,4a,l1)') 'units ', trim(lunit), ', ', trim(tunit)//';  transport ', transport
    end do
    write(ul,'(1x,a)') 'input file '//trim(file)
    write(ul,'(/1x,a/a8,a8,a14,a12,a6,a6,a11)') 'TIME STEPS', 'step', 'period', 'time', 'dt', 'nonl', 'cuts', 'max dh'
    if (nobs > 0) then
      open(newunit=uo, file=trim(base)//'_obs.csv', status='replace')
      write(uo,'(a)',advance='no') 'time'
      do m = 1, nobs
        write(uo,'(3(a,i0,a,i0,a,i0))',advance='no') ',head_',obs(1,m),'_',obs(2,m),'_',obs(3,m), ',theta_',obs(1,m),'_',obs(2,m),'_',obs(3,m), &
           ',conc_',obs(1,m),'_',obs(2,m),'_',obs(3,m)
      end do
      write(uo,*)
    end if
    open(newunit=ub, file=trim(base)//'_balance.csv', status='replace')
    write(ub,'(a)',advance='no') 'time,dt'
    do m = 1, nb
      write(ub,'(6a)',advance='no') ',', under(bname(m))//'_in', ',', under(bname(m))//'_out'
    end do
    write(ub,'(a)',advance='no') ',storage_rate,cum_in,cum_out,cum_storage,cum_error_percent'
    if (transport) write(ub,'(a)',advance='no') ',solute_cum_in,solute_cum_out,solute_cum_decay,solute_cum_storage,solute_error_percent'
    write(ub,*)
    if (binout) then
      open(newunit=uf, file=trim(base)//'.vsb', access='stream', form='unformatted', status='replace')
      if (vor) then                                        ! integers in pairs, so that a restart can skip them as 8-byte words
        write(uf) 'VS3DT002', gnx, gny, nz, nvert, cvp(gnx+1)-1, vx, vy, cpx, cpy, cvp, cvi(1:cvp(gnx+1)-1)
        if (mod(gnx+cvp(gnx+1),2) == 1) write(uf) 0
        write(uf) gzb
      else; write(uf) 'VS3DT001', gnx, gny, nz, gx, gy, gzb; end if
    end if
  end subroutine

  subroutine cycle_files()
    integer :: m
    open(newunit=uc, file=trim(base)//'_cycle.csv', status='replace')
    write(uc,'(a)',advance='no') 'time,dt'
    do m = 1, nc; write(uc,'(2a)',advance='no') ',', trim(cname(m)); end do
    do m = 1, ns; write(uc,'(3a)',advance='no') ',', trim(sname(m)), '_store'; end do
    write(uc,*)
    open(newunit=us, file=trim(base)//'_streamflow.csv', status='replace')
    write(us,'(a)',advance='no') 'time,outlet'
    do m = 1, ngauge; write(us,'(a,i0,a,i0)',advance='no') ',gauge_', gauge(1,m), '_', gauge(2,m); end do
    write(us,*)
    if (binout) then
      open(newunit=um, file=trim(base)//'.vsu', access='stream', form='unformatted', status='replace')
      write(um) 'VS3DTS01', gnx, gny, size(mname), 0, mname
    end if
  end subroutine

  !> Highest layer of the saturated zone that reaches up from the base of a column; nz+1 when the base is not saturated
  integer function ktable(i, j)
    integer, intent(in) :: i, j
    integer :: k
    ktable = nz+1
    do k = nz, 1, -1
      if (.not. act(k,i,j)) then; if (ktable <= nz) exit; cycle; end if
      if (h(k,i,j) < 0) exit
      ktable = k
    end do
  end function

  !> Volumes of water on the leaves, in snow, on the surface, in the soil and in the groundwater
  subroutine stores()
    integer :: i, j, k, kt
    real(dp) :: v, x, w
    store = 0
    do j = 1, ny; do i = 1, nx
      if (surf_on) then; store(1) = store(1)+can(i,j)*az(i,j); store(2) = store(2)+snow(i,j)*az(i,j); end if
      if (overland .and. act(1,i,j)) then; call surf_store(h(1,i,j), i, j, v, x); store(3) = store(3)+v; end if
      kt = ktable(i, j)
      do k = 1, nz
        if (.not. act(k,i,j)) cycle
        w = th(k,i,j)*vol(k,i,j); if (k < kt) then; store(4) = store(4)+w; else; store(5) = store(5)+w; end if
      end do
    end do; end do
    call gsumv(store)
  end subroutine

  !> Parts of the hydrologic cycle in the last step
  subroutine cycle_step(dt)
    real(dp), intent(in) :: dt
    integer :: i, j, kt, p
    real(dp) :: r(nc), x, open
    crate = 0
    do j = 1, ny; do i = 1, nx
      if (.not. act(1,i,j)) cycle
      r = 0; r(c_rain) = rain(i,j); r(c_snow) = fsnow(i,j); r(c_can) = ecan(i,j); r(c_melt) = qmelt(i,j)
      open = 0; if (overland .and. h(1,i,j) > 0) open = -qev(1,i,j)      ! from water on the surface; elsewhere from the soil
      r(c_open) = open; r(c_soil) = -sum(qev(1:nz,i,j))-open; r(c_tran) = -sum(qtr(1:nz,i,j)); r(c_out) = qout(i,j)
      if (nsup > 0) then; r(c_irr) = qirr(i,j); r(c_dis) = qdis(i,j); r(c_wdr) = -sum(qwd(:,i,j)); end if
      x = qpr(i,j); if (.not. fixd(1,i,j)) x = x+qsol(1,i,j)
      if (nsup > 0) x = x+qwd(1,i,j)
      if (overland .and. .not. fixd(1,i,j)) then                         ! what enters the soil is what the surface does not keep
        x = x-pstor(i,j)-qout(i,j)-open; qthru(i,j) = qout(i,j)
        if (vor) then
          do p = hier(1)%ia(i), hier(1)%ia(i+1)-1
            x = x+fs(p)*qof(fc(p)); qthru(i,j) = qthru(i,j)+max(-fs(p)*qof(fc(p)),0.0_dp)
          end do
        else
          x = x+qox(i,j)-qox(i+1,j)+qoy(i,j)-qoy(i,j+1)
          qthru(i,j) = qthru(i,j)+max(-qox(i,j),0.0_dp)+max(qox(i+1,j),0.0_dp)+max(-qoy(i,j),0.0_dp)+max(qoy(i,j+1),0.0_dp)
        end if
      end if
      r(c_inf) = max(x,0.0_dp); r(c_exf) = max(-x,0.0_dp); r(c_net) = qpr(i,j)
      kt = ktable(i, j)
      if (kt <= nz) then; if (kt == 1) then; r(c_rec) = x; else; r(c_rec) = qz(kt,i,j); end if; end if
      crate = crate+r; cum(:,i,j) = cum(:,i,j)+r*dt/az(i,j)
      snow(i,j) = max(0.0_dp, snow(i,j)+dsnow(i,j)*dt/az(i,j)); can(i,j) = max(0.0_dp, can(i,j)+dcan(i,j)*dt/az(i,j))
    end do; end do
    x = store(4)+store(5)
    call gsumv(crate); ctot = ctot+crate*dt; call stores()  ! water held by pressure (specific storage) counts as groundwater
    store(5) = x+gsum(sum(stor(1:nz,1:nx,1:ny), mask=act(1:nz,1:nx,1:ny)))*dt-store(4)
  end subroutine

  subroutine out_surface()                                 ! maps of the surface; fluxes are depths since the start
    real(dp), allocatable :: a(:,:,:), g(:,:,:)
    integer :: m
    integer, parameter :: src(5:13) = [c_rain, c_can, c_melt, c_inf, c_exf, c_rec, c_soil, c_open, c_tran]
    if (.not. (surf_on .and. binout)) return
    allocate(a(0:2,0:nxu,jl:ju), source=0.0_dp); if (me == 0) then; allocate(g(gnx,gny,1)); write(um) time; else; allocate(g(1,1,1)); end if
    do m = 1, size(mname)
      select case (m)
      case (1); a(1,1:nx,1:ny) = 0; if (overland) a(1,1:nx,1:ny) = merge(max(h(1,1:nx,1:ny),0.0_dp), 0.0_dp, act(1,1:nx,1:ny))
      case (2); a(1,1:nx,1:ny) = qthru
      case (3); a(1,1:nx,1:ny) = snow
      case (4); a(1,1:nx,1:ny) = can
      case default; a(1,1:nx,1:ny) = cum(src(m),:,:)
      end select
      call gather3(a, 1, nx, ny, g); if (me == 0) write(um) g(:,:,1)
    end do
    if (me == 0) flush(um)
  end subroutine

  function under(s) result(r)
    character(*), intent(in) :: s
    character(:), allocatable :: r
    integer :: i
    r = trim(s)
    do i = 1, len(r); if (r(i:i) == ' ') r(i:i) = '_'; end do
  end function

  !> Water rates of the last step by boundary type; adds them to the totals
  subroutine budget(dt)
    real(dp), intent(in) :: dt
    integer :: i, j, k, b
    real(dp) :: v(2*nb+1), q
    v = 0
    do j = 1, ny; do i = 1, nx; do k = 1, nz
      if (.not. act(k,i,j)) cycle
      v(2*nb+1) = v(2*nb+1)+stor(k,i,j)
      if (surf_on .and. k == 1) then
        if (nsup > 0) then; call add(b_irr, qirr(i,j)); call add(b_dis, qdis(i,j)); end if
        call add(b_rain, rain(i,j)); call add(b_can, -ecan(i,j)); v(2*nb+1) = v(2*nb+1)+dsnow(i,j)+dcan(i,j)
        if (overland) then; call add(b_out, -qout(i,j)); v(2*nb+1) = v(2*nb+1)+pstor(i,j); end if
      end if
      select case (bct(k,i,j))
      case (bt_head); b = b_fix
      case (bt_flux); b = b_flux
      case (bt_seep); b = b_seep
      case (bt_qvol); b = b_well
      case default; b = b_oth
      end select
      if (fixd(k,i,j)) then
        call add(b, qfix(k,i,j))
      else
        call add(b, qsol(k,i,j)); call add(b_evap, qev(k,i,j)); call add(b_tran, qtr(k,i,j))
        q = qsrc(k,i,j)-qsol(k,i,j)-qev(k,i,j)-qtr(k,i,j); if (surf_on .and. k == 1) q = q-qpr(i,j)
        if (nsup > 0) then; call add(b_wdr, qwd(k,i,j)); q = q-qwd(k,i,j); end if
        if (isdr(k,i,j)) call add(b_drain, q)
      end if
    end do; end do; end do
    call gsumv(v)
    rin = v(1:nb); rout = v(nb+1:2*nb); rst = v(2*nb+1)
    cin = cin+rin*dt; cout = cout+rout*dt; cst = cst+rst*dt
    call cycle_step(dt)
    if (transport) then
      min_ = min_+crin*dt; mout = mout+crout*dt; mst = mst+cstore*dt; mdec = mdec+crdec*dt
    end if
  contains
    subroutine add(b, q)
      integer, intent(in) :: b
      real(dp), intent(in) :: q
      if (q > 0) then; v(b) = v(b)+q; else; v(nb+b) = v(nb+b)-q; end if
    end subroutine
  end subroutine

  real(dp) function err(a, b, s)
    real(dp), intent(in) :: a, b, s
    err = 100*(a-b-s)/max(0.5_dp*(a+b+abs(s)), tiny(1.0_dp)*1.0e10_dp)
  end function

  subroutine out_obs()
    real(dp) :: v(3*max(1,nobs))
    integer :: m, i, j
    if (nobs == 0) return
    v = 0
    do m = 1, nobs
      do i = 1, nx; if (gi(i) == obs(1,m)) exit; end do
      j = obs(2,m)-j0
      if (i > nx .or. j < 1 .or. j > ny) cycle
      v(3*m-2) = h(obs(3,m),i,j); v(3*m-1) = th(obs(3,m),i,j); v(3*m) = c(obs(3,m),i,j)
    end do
    call gsumv(v)
    if (me == 0) then
      write(uo,'(es16.9)',advance='no') time
      do m = 1, 3*nobs; write(uo,'(a,es16.9)',advance='no') ',', small0(v(m)); end do
      write(uo,*)
    end if
  end subroutine

  !> Net surface flow from a column of the area above a gauge (bit b) to columns outside it, and over the outlet of the model
  real(dp) function leaves(i, j, b)
    integer, intent(in) :: i, j, b
    integer :: p
    leaves = 0; if (.not. overland .or. .not. act(1,i,j)) return
    leaves = qout(i,j)
    if (vor) then
      do p = hier(1)%ia(i), hier(1)%ia(i+1)-1
        if (hier(1)%ja(p) == i) cycle
        if (.not. btest(garea(hier(1)%ja(p),1), b)) leaves = leaves-fs(p)*qof(fc(p))
      end do
    else
      if (.not. btest(garea(i-1,j), b)) leaves = leaves-qox(i,j)
      if (.not. btest(garea(i+1,j), b)) leaves = leaves+qox(i+1,j)
      if (.not. btest(garea(i,j-1), b)) leaves = leaves-qoy(i,j)
      if (.not. btest(garea(i,j+1), b)) leaves = leaves+qoy(i,j+1)
    end if
  end function

  subroutine out_step(dt, kp, its, dhm)
    real(dp), intent(in) :: dt, dhm
    integer, intent(in) :: kp, its
    integer :: m, i, j
    real(dp) :: gq(max(1,ngauge))
    call out_obs()
    if (surf_on) then
      gq = 0
      do m = 1, ngauge; do j = 1, ny; do i = 1, nx
        if (gwhole(m)) then                                  ! all surface water that crosses the edge of the area above the gauge
          if (btest(garea(i,j), m-1)) gq(m) = gq(m)+leaves(i, j, m-1)
        else if (gi(i) == gauge(1,m) .and. j+j0 == gauge(2,m)) then; gq(m) = qthru(i,j)
        end if
      end do; end do; end do
      if (ngauge > 0) call gsumv(gq)
      if (me == 0) then
        write(uc,'(es16.9,a,es12.5)',advance='no') time, ',', dt
        do m = 1, nc; write(uc,'(a,es13.6)',advance='no') ',', small0(crate(m)); end do
        do m = 1, ns; write(uc,'(a,es16.9)',advance='no') ',', small0(store(m)); end do
        write(uc,*)
        write(us,'(es16.9,a,es13.6)',advance='no') time, ',', small0(crate(c_out))
        do m = 1, ngauge; write(us,'(a,es13.6)',advance='no') ',', small0(gq(m)); end do
        write(us,*)
      end if
    end if
    if (me /= 0) return
    write(ul,'(i8,i8,es14.6,es12.4,i6,i6,es11.3)') nstep, kp, time, dt, its, ncut, dhm
    write(ub,'(es16.9,a,es12.5)',advance='no') time, ',', dt
    do m = 1, nb; write(ub,'(2(a,es13.6))',advance='no') ',', small0(rin(m)), ',', small0(rout(m)); end do
    write(ub,'(5(a,es14.7))',advance='no') ',', small0(rst), ',', small0(sum(cin)), ',', small0(sum(cout)), ',', small0(cst), ',', err(sum(cin),sum(cout),cst)
    if (transport) write(ub,'(5(a,es14.7))',advance='no') ',', small0(sum(min_)), ',', small0(sum(mout)), ',', small0(mdec), ',', small0(mst), ',', &
        err(sum(min_), sum(mout)+mdec, mst)
    write(ub,*)
  end subroutine

  !> Write head, moisture, concentration and Darcy velocity for the whole grid
  subroutine out_fields()
    real(dp), allocatable :: g(:,:,:), a(:,:,:)
    integer :: nv, u, i, j, k, n
    character(300) :: f
    logical, allocatable :: on(:,:,:)
    if (nfield == 0) call out_obs()
    call out_surface(); if (qual_on) call qual_maps()
    if (.not. (vtk .or. binout)) return
    nfield = nfield+1
    if (me == 0) then; allocate(g(gnx,gny,nz)); else; allocate(g(1,1,1)); end if
    allocate(a(0:nz+1,0:nxu,jl:ju))
    a = merge(1.0_dp,0.0_dp,act); call gather3(a, nz, nx, ny, g); on = g > 0.5_dp
    nv = 5+merge(1,0,transport)+merge(count(qon),0,qual_on); u = -1
    if (me == 0) then
      if (binout) write(uf) time, nv
      if (vtk) then
        write(f,'(2a,i4.4,a)') trim(base), '_', nfield, '.vtk'
        open(newunit=u, file=trim(f), access='stream', form='unformatted', status='replace')
        call vtk_head(u)
        write(u) 'SCALARS active float 1'//new_line('a')//'LOOKUP_TABLE default'//new_line('a')
        write(u) be4(real(g,4)), new_line('a')
      end if
    end if
    call put('HEAD', h)
    call put('THETA', th)
    if (transport) call put('CONC', c)
    if (qon(1)) call put('DO', cq(1)%a)
    if (qon(2)) call put('NO3', cq(2)%a)
    if (qon(3)) call put('CL', cq(3)%a)
    if (qon(4)) call put('BOD', cq(4)%a)
    if (vor) then
      call velocity(1); call put('VX', a); call velocity(2); call put('VY', a)
    else
    do j = 1, ny; do i = 1, nx; do k = 1, nz; a(k,i,j) = cen(qx(k,i,j),ax(k,i,j),qx(k,i+1,j),ax(k,i+1,j)); end do; end do; end do
    call put('VX', a)
    do j = 1, ny; do i = 1, nx; do k = 1, nz; a(k,i,j) = cen(qy(k,i,j),ay(k,i,j),qy(k,i,j+1),ay(k,i,j+1)); end do; end do; end do
    call put('VY', a)
    end if
    do j = 1, ny; do i = 1, nx; do k = 1, nz                ! positive upward
      n = max(1, count([act(k,i,j) .and. act(k-1,i,j), act(k,i,j) .and. act(k+1,i,j)]))
      a(k,i,j) = -(qz(k,i,j)+qz(k+1,i,j))/(n*az(i,j))
    end do; end do; end do
    call put('VZ', a)
    if (me == 0) then
      if (binout) flush(uf)
      if (vtk) close(u)
      write(ul,'(1x,a,es14.6)') 'fields written at time', time
    end if
  contains
    subroutine velocity(m)                                 ! Darcy velocity of a Voronoi cell from the flows through its sides
      integer, intent(in) :: m
      integer :: p, f
      real(dp) :: r1, r2, m11, m12, m21, m22, x, y, det
      a = 0
      do i = 1, nx; do k = 1, nz
        if (.not. act(k,i,1)) cycle
        r1 = 0; r2 = 0; m11 = 0; m12 = 0; m21 = 0; m22 = 0
        do p = hier(1)%ia(i), hier(1)%ia(i+1)-1
          f = fc(p); if (af(k,f) <= 0) cycle
          x = fmx(f)-ccx(gi(i)); y = fmy(f)-ccy(gi(i)); r1 = r1-fs(p)*qf(k,f)*x; r2 = r2-fs(p)*qf(k,f)*y
          det = -fs(p)*af(k,f); m11 = m11+det*x*fnx(f); m12 = m12+det*x*fny(f); m21 = m21+det*y*fnx(f); m22 = m22+det*y*fny(f)
        end do
        det = m11*m22-m12*m21                              ! cells at the edge of the grid: only the sides that have a neighbour count
        if (det < 0.05_dp*vol(k,i,1)**2) then; m11 = vol(k,i,1); m22 = m11; m12 = 0; m21 = 0; det = m11*m22; end if
        if (m == 1) then; a(k,i,1) = (m22*r1-m12*r2)/det; else; a(k,i,1) = (m11*r2-m21*r1)/det; end if
      end do; end do
    end subroutine
    pure real(dp) function cen(q1, a1, q2, a2)
      real(dp), intent(in) :: q1, a1, q2, a2
      cen = (q1+q2)/max(a1+a2, tiny(1.0_dp)*1.0e10_dp)
    end function
    subroutine put(name, x)
      character(*), intent(in) :: name
      real(dp), intent(in) :: x(0:,0:,jl:)
      character(8) :: nm
      call gather3(x, nz, nx, ny, g)
      if (me /= 0) return
      nm = name; if (binout) write(uf) nm, g
      if (vtk) then
        write(u) 'SCALARS '//trim(name)//' float 1'//new_line('a')//'LOOKUP_TABLE default'//new_line('a')
        write(u) be4(real(g,4)), new_line('a')
      end if
    end subroutine
  end subroutine

  elemental integer(int32) function be4(x)                 ! legacy VTK files are big endian
    real(real32), intent(in) :: x
    integer(int32) :: a, m
    a = transfer(x, a); be4 = 0
    do m = 0, 3; call mvbits(a, 8*m, 8, be4, 24-8*m); end do
  end function

  subroutine vtk_head(u)                                   ! structured grid; corners are means of the adjoining columns
    integer, intent(in) :: u
    character(200) :: s
    integer :: i, j, k, a, b, n
    real(dp) :: z
    character(1), parameter :: nl = new_line('a')
    write(u) '# vtk DataFile Version 3.0'//nl//'VS3DT'//nl//'BINARY'//nl//'DATASET '//trim(merge('UNSTRUCTURED_GRID','STRUCTURED_GRID  ',vor))//nl
    write(u) 'FIELD FieldData 1'//nl//'TIME 1 1 float'//nl; write(u) be4(real(time,4)), nl
    if (vor) then; call prisms(); return; end if
    write(s,'(a,3(1x,i0))') 'DIMENSIONS', gnx+1, gny+1, nz+1; write(u) trim(s)//nl
    write(s,'(a,i0,a)') 'POINTS ', (gnx+1)*(gny+1)*(nz+1), ' float'; write(u) trim(s)//nl
    do k = 0, nz; do j = 0, gny; do i = 0, gnx
      z = 0; n = 0
      do b = max(1,j), min(gny,j+1); do a = max(1,i), min(gnx,i+1); z = z+gzb(a,b,k); n = n+1; end do; end do
      write(u) be4(real([gx(i), gy(j), z/n],4))
    end do; end do; end do
    write(u) nl
    write(s,'(a,i0)') 'CELL_DATA ', gnx*gny*nz; write(u) trim(s)//nl
  contains
    subroutine prisms()                                    ! every cell is a polyhedron with a top, a bottom and its sides
      real(dp), allocatable :: zv(:)
      integer, allocatable :: nv(:), w(:)
      integer :: m, p, q, t, b, tot
      allocate(zv(nvert), nv(nvert))
      write(s,'(a,i0,a)') 'POINTS ', nvert*(nz+1), ' float'; write(u) trim(s)//nl
      do k = 0, nz
        zv = 0; nv = 0
        do i = 1, gnx; do p = cvp(i), cvp(i+1)-1; zv(cvi(p)) = zv(cvi(p))+gzb(i,1,k); nv(cvi(p)) = nv(cvi(p))+1; end do; end do
        write(u) (be4(real([vx(m), vy(m), zv(m)/max(1,nv(m))],4)), m=1,nvert)
      end do
      tot = 0; do i = 1, gnx; m = cvp(i+1)-cvp(i); tot = tot+2+2*(m+1)+5*m; end do
      write(s,'(a,2(1x,i0))') 'CELLS', gnx*nz, tot*nz; write(u) nl//trim(s)//nl
      do k = 1, nz; t = (k-1)*nvert-1; b = k*nvert-1
        do i = 1, gnx
          m = cvp(i+1)-cvp(i); associate (c => cvi(cvp(i):cvp(i+1)-1))
            w = [1+2*(m+1)+5*m, m+2, m, c+t, m, c(m:1:-1)+b]
            do p = 1, m; q = mod(p,m)+1; w = [w, 4, c(p)+t, c(p)+b, c(q)+b, c(q)+t]; end do
          end associate
          write(u) swap(w)
        end do
      end do
      write(s,'(a,i0)') 'CELL_TYPES ', gnx*nz; write(u) nl//trim(s)//nl; write(u) (swap(42), i=1,gnx*nz)
      write(s,'(a,i0)') 'CELL_DATA ', gnx*nz; write(u) nl//trim(s)//nl
    end subroutine
  end subroutine

  elemental integer(int32) function swap(x)
    integer, intent(in) :: x
    integer :: m
    swap = 0; do m = 0, 3; call mvbits(x, 8*m, 8, swap, 24-8*m); end do
  end function

  subroutine out_end(t0)
    real(dp), intent(in) :: t0
    integer :: m, k, b
    if (me /= 0) return
    do m = 1, 2
      k = merge(6, ul, m == 1)
      write(k,'(/1x,a,es13.5,1x,a)') 'WATER BALANCE to time', time, trim(tunit)//'  (volumes, '//trim(lunit)//'**3)'
      write(k,'(1x,a16,2a16)') '', 'in', 'out'
      do b = 1, nb
        if (cin(b) /= 0 .or. cout(b) /= 0) write(k,'(1x,a16,2es16.7)') bname(b), cin(b), cout(b)
      end do
      write(k,'(1x,a16,2es16.7)') 'total', sum(cin), sum(cout)
      write(k,'(1x,a16,es16.7)') 'storage change', cst
      write(k,'(1x,a16,es16.3)') 'error, percent', err(sum(cin),sum(cout),cst)
      if (surf_on) then
        write(k,'(/1x,a)') 'HYDROLOGIC CYCLE  (volumes, '//trim(lunit)//'**3)'
        do b = 1, nc; if (b == c_net) cycle; if (ctot(b) /= 0) write(k,'(1x,a16,es16.7)') cname(b), ctot(b); end do
        write(k,'(1x,a16,2a16)') 'water held', 'start', 'end'
        do b = 1, ns; write(k,'(1x,a16,2es16.7)') sname(b), store0(b), store(b); end do
      end if
      if (transport) then
        write(k,'(/1x,a)') 'SOLUTE BALANCE  (mass, '//trim(munit)//')'
        do b = 1, nb
          if (min_(b) /= 0 .or. mout(b) /= 0) write(k,'(1x,a16,2es16.7)') bname(b), min_(b), mout(b)
        end do
        write(k,'(1x,a16,16x,es16.7)') 'decay', mdec
        write(k,'(1x,a16,es16.7)') 'storage change', mst
        write(k,'(1x,a16,es16.3)') 'error, percent', err(sum(min_), sum(mout)+mdec, mst)
      end if
      write(k,'(/1x,a,i0,a,i0,a,i0,a,i0)') 'steps ', nstep, ', step cuts ', ncut, ', nonlinear iterations ', nnl, ', linear iterations ', nlin
      if (transport) write(k,'(1x,a,i0,a,i0)') 'transport iterations ', ncit, ', linear ', nclin
      write(k,'(1x,3(a,f10.2),a)') 'wall clock', wtime()-t0, ' s;  assembly', tasm, ' s;  linear solver', tlin, ' s'
      write(k,'(1x,a)') 'NORMAL END'
    end do
  end subroutine
end module
