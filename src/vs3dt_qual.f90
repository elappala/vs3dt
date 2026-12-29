!> Water quality: dissolved oxygen, nitrate (as nitrogen), chloride and BOD (ultimate, carbonaceous), in the soil, the groundwater and the
!! surface water. Each constituent goes through the transport equation of vs3dt_tran; the reactions are solved with it.
!! Concentrations are in mg/L, loads in g per m2 and day, rates per day at 20 degrees C, whatever the units of the model.
module vs3dt_qual
  use vs3dt_par
  use vs3dt_data
  use vs3dt_vor, only: hier, fc, fs
  use vs3dt_surf, only: surf_store, qof, qox, qoy
  use vs3dt_tran, only: tran_one, crin, crout, cstore, qinm, qload, quptk, qlin, mz
  implicit none
  private
  public :: qual_init, qual_period, qual_step, qual_out, qual_maps
  integer, parameter :: np_=11, p_rain=1, p_irr=2, p_dis=3, p_land=4, p_app=5, p_res=6, p_bc=7, p_out=8, p_up=9, p_oth=10, p_rea=11
  character(14), parameter :: tname(np_) = [character(14) :: 'in_rain','in_irrigation','in_discharge','in_land','in_applied','in_residue', &
       'in_boundary','out_stream','out_uptake','out_other','reactions']
  real(dp) :: tot(np_,nq)=0, sto(nq)=0, harv=0                      ! mass since the start, by path
  real(dp), allocatable, dimension(:,:,:) :: rate, irrm, dism, landm, leach        ! (constituent, i, j): mass per time, mass
  real(dp), allocatable, dimension(:,:) :: taken, gone             ! nitrogen taken up and harvested since the start
  logical, allocatable :: cutdone(:)
  real(dp), allocatable :: appc(:,:,:,:)
  real(dp) :: tw=15, tsoil=15, conv=1
  integer :: ucq=0, ubq=0, uvq=0, kleach=1
  character(8), parameter :: mname(7) = [character(8) :: 'NO3LEACH','CLLEACH','NUPTAKE','NHARVEST','NPLANT','NRESIDUE','NAPPLIED']
contains
  subroutine qual_init()
    integer :: k, s
    real(dp) :: z
    allocate(rate(nq,nx,ny), irrm(nq,nx,ny), dism(nq,nx,ny), landm(nq,nx,ny), leach(nq,nx,ny), taken(nx,ny), gone(nx,ny), source=0.0_dp)
    allocate(appc(nq,nz,nx,ny), source=0.0_dp); allocate(cutdone(size(hvt)), source=.false.)
    conv = lenm**3; tw = q_temp; tsoil = q_temp
    do s = 1, nq; if (qon(s)) call exch(cq(s)%a, nz, nx, ny); end do
    kleach = nz; z = 0                                     ! the face nearest to the depth at which leaching is counted
    do k = 1, nz-1; z = z+dz(k,1,1)*lenm; if (z >= leach_depth-1.0e-6_dp) then; kleach = k; exit; end if; end do
    if (nz == 1) kleach = 0
    do k = 1, size(hvt); if (hvt(k) <= time) cutdone(k) = .true.; end do
    call open_files()
  end subroutine

  pure real(dp) function do_sat(t)                         ! saturation at sea level, mg/L (Elmore and Hayes, 1960)
    real(dp), intent(in) :: t
    real(dp) :: x
    x = min(35.0_dp, max(0.0_dp, t)); do_sat = 14.652_dp-0.41022_dp*x+0.007991_dp*x*x-0.000077774_dp*x**3
  end function

  !> Rates of mass for one period: rain, irrigation, discharges, the land and what is applied
  subroutine qual_period(t)
    real(dp), intent(in) :: t
    integer :: i, j, k, m, s
    real(dp) :: f, x, a, d
    d = t*timed; if (t <= 0) return                        ! days
    a = q_temp; if (tnow > -900) a = max(0.5_dp, tnow); if (wtemp > -900) a = wtemp
    tw = tw+(a-tw)*(1-exp(-d/2)); if (wtemp > -900) tw = a; tsoil = tsoil+(a-tsoil)*(1-exp(-d/30))
    irrm = 0; dism = 0; appc = 0
    do m = 1, nsup
      if (supc(4,m) == 3) cycle
      f = (min(time+t,supr(2,m))-max(time,supr(1,m)))/t; if (f <= 0) cycle
      i = supc(2,m); j = supc(3,m)
      do s = 1, nq
        x = water_conc(s,supq(m)); if (s == 1 .and. x < 0) x = do_sat(tw)
        if (supc(4,m) == 1) then; irrm(s,i,j) = irrm(s,i,j)+f*supr(3,m)*x; else; dism(s,i,j) = dism(s,i,j)+f*supr(3,m)*x; end if
      end do
    end do
    do m = 1, size(app_s)
      f = (min(time+t,app_r(2,m))-max(time,app_r(1,m)))/t; if (f <= 0) cycle
      k = app_c(1,m); i = app_c(2,m); j = app_c(3,m); s = app_s(m); appc(s,k,i,j) = appc(s,k,i,j)+f*app_r(3,m)*timed/conv
    end do
    do j = 1, ny; do i = 1, nx
      x = 0; if (surf_on) x = qpr(i,j)
      if (nsup > 0) x = x-qirr(i,j)-qdis(i,j)
      do s = 1, nq
        a = rain_conc(s); if (s == 1 .and. a < 0) a = do_sat(tw)
        rate(s,i,j) = max(0.0_dp,x)*a; landm(s,i,j) = q_land(s,i,j)*az(i,j)*lenm**2*timed/conv
      end do
    end do; end do
  end subroutine

  !> One time step for all constituents: transport and reactions. Nothing is kept unless every one of them converges.
  subroutine qual_step(dt, ok)
    real(dp), intent(in) :: dt
    logical, intent(out) :: ok
    integer, parameter :: turn(nq) = [4, 2, 3, 1]
    integer :: s, i, j, k, n
    real(dp), allocatable :: src(:,:,:)
    real(dp) :: x, y, t(np_,nq), st(nq), dday, res(nx,ny), up(nx,ny), dl(nq,nx,ny)
    real(dp) :: cin(nb)
    logical :: fresh
    type(cell_array) :: cn(nq)
    ok = .true.; t = 0; st = 0; dday = dt*timed; fresh = .true.; dl = 0; up = 0; res = 0
    allocate(src(nz,nx,ny))
    do n = 1, nq
      s = turn(n); if (.not. qon(s)) cycle
      allocate(cn(s)%a, source=cq(s)%a); call react(s, cn, src)
      do j = 1, ny; do i = 1, nx
        qinm(i,j) = rate(s,i,j)+irrm(s,i,j)+dism(s,i,j); qload(:,i,j) = appc(s,:,i,j); qload(1,i,j) = qload(1,i,j)+landm(s,i,j)
        if (s == 2) then                                   ! nitrogen that dead plants give back, in the top cell
          res(i,j) = residue(i,j)*(1-exp(-k_mineral*q10(tsoil,1.07_dp)*dday)); qload(1,i,j) = qload(1,i,j)+res(i,j)/dt; t(p_res,s) = t(p_res,s)+res(i,j)
        end if
        do k = 1, nz                                       ! plants take less than their share of the water brings once it is rich
          quptk(k,i,j) = uptake(s)*min(1.0_dp, uptake_max(s)/max(cq(s)%a(k,i,j), 1.0e-30_dp))
        end do
        t(p_rain,s) = t(p_rain,s)+rate(s,i,j)*dt; t(p_irr,s) = t(p_irr,s)+irrm(s,i,j)*dt; t(p_dis,s) = t(p_dis,s)+dism(s,i,j)*dt
        t(p_land,s) = t(p_land,s)+landm(s,i,j)*dt; t(p_app,s) = t(p_app,s)+sum(appc(s,:,i,j))*dt
      end do; end do
      qload = qload+src
      x = rain_conc(s); if (s == 1 .and. x < 0) x = do_sat(tw)
      call tran_one(cn(s)%a, dt, x, ground_conc(s), fresh, ok); fresh = .false.
      if (.not. ok) return
      ! crin and crout are sums over all processes; those above are not yet
      cin = crin; if (me == 0) then
        t(p_bc,s) = (cin(b_fix)+cin(b_flux)+cin(b_well)+cin(b_seep))*dt
        t(p_out,s) = crout(b_out)*dt; t(p_up,s) = crout(b_tran)*dt
        t(p_oth,s) = (sum(crout)-crout(b_out)-crout(b_tran)-crout(b_oth))*dt; st(s) = cstore*dt
      end if
      do j = 1, ny; do i = 1, nx; do k = 1, nz
        if (act(k,i,j)) t(p_rea,s) = t(p_rea,s)+(src(k,i,j)-qlin(k,i,j)*cn(s)%a(k,i,j))*dt
      end do; end do; end do
      if (s == 2) then
        do j = 1, ny; do i = 1, nx
          do k = 1, nz; if (act(k,i,j)) up(i,j) = up(i,j)-qtr(k,i,j)*quptk(k,i,j)*cn(s)%a(k,i,j)*dt; end do
        end do; end do
      end if
      if (kleach > 0) then; do j = 1, ny; do i = 1, nx; dl(s,i,j) = mz(kleach+1,i,j)*dt; end do; end do; end if
    end do
    leach = leach+dl; taken = taken+up                     ! all of them converged: from here on the state changes
    do j = 1, ny; do i = 1, nx
      y = plantn(i,j)*(1-exp(-k_litter*dday)); residue(i,j) = residue(i,j)-res(i,j)+y; plantn(i,j) = plantn(i,j)-y+up(i,j)
    end do; end do
    do s = 1, nq; if (.not. qon(s)) cycle; call exch(cn(s)%a, nz, nx, ny); call move_alloc(cn(s)%a, cq(s)%a); end do
    call harvest()
    do s = 1, nq; call gsumv(t(:,s)); end do; call gsumv(st)
    tot = tot+t; sto = sto+st
  end subroutine

  pure real(dp) function q10(t, th)
    real(dp), intent(in) :: t, th
    q10 = th**(t-20)
  end function

  !> Reactions of one constituent, as a source and a loss that is linear in its concentration, so that they are solved together with the transport:
  !! at steady state there is no error from splitting. The oxygen in the Monod terms is that of the step before. BOD comes first and oxygen last,
  !! which sees the new BOD. Water on the surface and the water in the top cell are one mixture, each with its own rates.
  subroutine react(is, cn, src)
    integer, intent(in) :: is
    type(cell_array), intent(in) :: cn(nq)
    real(dp), intent(out) :: src(nz,nx,ny)
    integer :: i, j, k
    real(dp) :: w, s, ar, d, x, z, fd, cs, csoil, o, b, g, gs, sink, kbs, kbw, kdn, kdw, fsod, kso, vel, ap, wet, f
    cs = do_sat(tw); csoil = do_sat(tsoil); src = 0; qlin = 0; f = timed/conv
    kbs = k_bod_soil*q10(tsoil,1.047_dp); kbw = k_bod_water*q10(tw,1.047_dp); kdn = k_denit_soil*q10(tsoil,1.07_dp)
    kdw = v_denit_water*q10(tw,1.07_dp); fsod = q10(tw,1.065_dp); kso = soil_o2*q10(tsoil,1.07_dp)
    if (is == 3) return
    !$omp parallel do private(i,k,w,s,ar,d,x,z,fd,o,b,g,gs,sink,vel,ap,wet) if (nx*ny*nz > 5000)
    do j = 1, ny; do i = 1, nx
      z = 0
      do k = 1, nz
        z = z+0.5_dp*dz(k,i,j)*lenm; fd = carbon_deep+(1-carbon_deep)*exp(-z/carbon_depth); z = z+0.5_dp*dz(k,i,j)*lenm
        if (.not. act(k,i,j)) cycle
        w = th(k,i,j)*vol(k,i,j)*conv; s = 0; ar = 0; g = 0; wet = 1            ! m3 and m2
        if (overland .and. k == 1) then
          call surf_store(h(1,i,j), i, j, x, ar); s = x*conv; ar = ar*lenm**2
          if (s > 1.0e-9_dp .and. ar > 0) then
            wet = 0                                        ! under water the bed has its own oxygen demand
            if (is == 1) then
              d = max(1.0e-4_dp, s/ar); ap = ar/lenm**2/sqrt(az(i,j))      ! width of the water
              vel = through(i,j)*conv/(timed*86400)/(d*ap*lenm)
              g = max(kl_min, reaeration*3.93_dp*sqrt(min(vel,10.0_dp)/d))*1.024_dp**(tw-20)*ar    ! O'Connor and Dobbins, as a transfer velocity
            end if
          else; s = 0; ar = 0; end if
        end if
        o = cs; if (qon(1)) o = max(0.0_dp, cq(1)%a(k,i,j))
        x = 1/(k_o2+o)
        select case (is)
        case (4); qlin(k,i,j) = ((kbs*w+kbw*s)*o*x+v_settle*ar)*f
        case (2); qlin(k,i,j) = (kdn*fd*w+kdw*ar)*k_inhibit/(k_inhibit+o)*f
        case (1)
          b = 0; if (qon(4)) b = max(0.0_dp, cn(4)%a(k,i,j))
          gs = k_air*max(0.0_dp, 1-th(k,i,j)/por(k,i,j))*w*wet     ! oxygen from the air in the soil
          sink = (kbs*w+kbw*s)*b+sodm(i,j)*fsod*ar+kso*fd*w*wet
          src(k,i,j) = (g*cs+gs*csoil)*f; qlin(k,i,j) = (g+gs+sink*x)*f
        end select
      end do
    end do; end do
  contains
    real(dp) function through(i, j)                        ! surface water that leaves a column, volume per time
      integer, intent(in) :: i, j
      integer :: p
      through = qout(i,j)
      if (vor) then
        do p = hier(1)%ia(i), hier(1)%ia(i+1)-1; through = through+max(-fs(p)*qof(fc(p)),0.0_dp); end do
      else
        through = through+max(-qox(i,j),0.0_dp)+max(qox(i+1,j),0.0_dp)+max(-qoy(i,j),0.0_dp)+max(qoy(i,j+1),0.0_dp)
      end if
    end function
  end subroutine

  !> Harvests that fall in the step: a share of the nitrogen in the plants leaves, a share stays as residue
  subroutine harvest()
    integer :: m, i, j
    real(dp) :: a
    do m = 1, size(hvt)
      if (cutdone(m) .or. hvt(m) > time) cycle
      cutdone(m) = .true.; i = hvc(1,m); j = hvc(2,m); a = plantn(i,j)
      gone(i,j) = gone(i,j)+a*hvf(1,m); residue(i,j) = residue(i,j)+a*hvf(2,m); plantn(i,j) = a*(1-hvf(1,m)-hvf(2,m)); harv = harv+a*hvf(1,m)
    end do
  end subroutine

  ! ------------------------------------------------------------------ output
  subroutine open_files()
    integer :: m, s
    if (me /= 0) return
    open(newunit=ucq, file=trim(base)//'_quality.csv', status='replace'); write(ucq,'(a)',advance='no') 'time,water_temperature'
    do s = 1, nq; if (.not. qon(s)) cycle
      do m = 1, ngauge; write(ucq,'(3a,3(i0,a))',advance='no') ',', trim(qname(s)), '_', gauge(1,m), '_', gauge(2,m), '_', 1, ''; end do
      do m = 1, nobs; write(ucq,'(3a,3(i0,a))',advance='no') ',', trim(qname(s)), '_', obs(1,m), '_', obs(2,m), '_', obs(3,m), ''; end do
    end do
    write(ucq,*)
    open(newunit=ubq, file=trim(base)//'_quality_balance.csv', status='replace'); write(ubq,'(a)',advance='no') 'time'
    do s = 1, nq; if (.not. qon(s)) cycle
      do m = 1, np_; write(ubq,'(4a)',advance='no') ',', trim(qname(s)), '_', trim(tname(m)); end do
      write(ubq,'(5a)',advance='no') ',', trim(qname(s)), '_storage,', trim(qname(s)), '_error_percent'
    end do
    write(ubq,'(a)') ',plant_n,residue_n,harvested_n'
    open(newunit=uvq, file=trim(base)//'.vsq', access='stream', form='unformatted', status='replace'); write(uvq) 'VS3DTS01', gnx, gny, size(mname), 0, mname
  end subroutine

  subroutine qual_out()
    integer :: s, m, n
    real(dp) :: x(nq*(ngauge+nobs)), y(3), e, a
    x = 0; n = 0
    do s = 1, nq; if (.not. qon(s)) cycle
      do m = 1, ngauge; n = n+1; x(n) = value(s, gauge(1,m), gauge(2,m), 1); end do
      do m = 1, nobs; n = n+1; x(n) = value(s, obs(1,m), obs(2,m), obs(3,m)); end do
    end do
    y = [sum(plantn), sum(residue), harv]*conv; if (n > 0) call gsumv(x); call gsumv(y)
    if (me /= 0) return
    write(ucq,'(es16.9,a,f8.3)',advance='no') time, ',', tw
    do m = 1, n; write(ucq,'(a,es13.6)',advance='no') ',', tidy(x(m)); end do; write(ucq,*)
    write(ubq,'(es16.9)',advance='no') time
    do s = 1, nq; if (.not. qon(s)) cycle
      do m = 1, np_; write(ubq,'(a,es14.7)',advance='no') ',', tidy(tot(m,s)*conv); end do
      a = sum(tot(1:p_bc,s))-sum(tot(p_out:p_oth,s))+tot(p_rea,s)-sto(s); e = 100*a/max(sum(abs(tot(:,s))),tiny(1.0_dp)*1.0e20_dp)
      write(ubq,'(2(a,es14.7))',advance='no') ',', tidy(sto(s)*conv), ',', tidy(e)
    end do
    write(ubq,'(3(a,es14.7))') (',', tidy(y(m)), m=1,3)
  contains
    real(dp) function value(s, a, b, k)
      integer, intent(in) :: s, a, b, k
      integer :: i, j
      value = 0
      do j = 1, ny; do i = 1, nx; if (gi(i) == a .and. j+j0 == b) value = cq(s)%a(k,i,j); end do; end do
    end function
  end subroutine
  pure real(dp) function tidy(x)
    real(dp), intent(in) :: x
    tidy = x; if (abs(x) < 1.0e-90_dp) tidy = 0
  end function

  !> Maps for each column, g/m2 since the start: leaching below leach_depth, nitrogen taken up, harvested, held in plants and residue
  subroutine qual_maps()
    real(dp), allocatable :: g(:,:,:), a(:,:,:)
    integer :: m
    if (me == 0) then; allocate(g(gnx,gny,1)); write(uvq) time; else; allocate(g(1,1,1)); end if
    allocate(a(0:2,0:nxu,jl:ju), source=0.0_dp)
    do m = 1, size(mname)
      select case (m)
      case (1); a(1,1:nx,1:ny) = leach(2,:,:)
      case (2); a(1,1:nx,1:ny) = leach(3,:,:)
      case (3); a(1,1:nx,1:ny) = taken
      case (4); a(1,1:nx,1:ny) = gone
      case (5); a(1,1:nx,1:ny) = plantn
      case (6); a(1,1:nx,1:ny) = residue
      case (7); a(1,1:nx,1:ny) = applied()
      end select
      a(1,1:nx,1:ny) = a(1,1:nx,1:ny)*conv/(az(1:nx,1:ny)*lenm**2); call gather3(a, 1, nx, ny, g)
      if (me == 0) write(uvq) g
    end do
    if (me == 0) then; flush(uvq); flush(ucq); flush(ubq); end if
  end subroutine
  function applied() result(a)                             ! nitrate-nitrogen applied up to now
    real(dp) :: a(nx,ny)
    integer :: m
    a = 0
    do m = 1, size(app_s)
      if (app_s(m) /= 2) cycle
      associate (i => app_c(2,m), j => app_c(3,m)); a(i,j) = a(i,j)+app_r(3,m)*timed/conv*max(0.0_dp,min(time,app_r(2,m))-app_r(1,m)); end associate
    end do
  end function
end module
