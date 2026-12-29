!> Richards equation in the mixed, mass-conserving form (replaces VSMGEN, VSCOEF, VSFLUX, VSPOND, VSSFAC,
!! VSEVAP, VSPLNT and VSPET). Fully implicit; modified Picard or Newton iteration with a Krylov solver.
module vs3dt_flow
  use vs3dt_par
  use vs3dt_data
  use vs3dt_soil
  use vs3dt_vor, only: hier, nface, fa, fb, fc, fs
  use vs3dt_linsol
  use vs3dt_surf
  implicit none
  private
  public :: flow_init, flow_step, stor
  type(lsys) :: ls
  real(dp), allocatable, dimension(:,:,:) :: lx, rx, ly, ry, lz, rz, f, dh, stor, gfix
  real(dp), allocatable, dimension(:,:) :: lf, rf          ! Voronoi grid: derivatives of the flow of each face
contains
  subroutine flow_init()
    call ls_new(ls, nz, nx, ny, iprec)
    if (vor) then; allocate(lf(nz,nface), rf(nz,nface), source=0.0_dp)
    else; call new(lx); call new(rx); call new(ly); call new(ry); end if
    call new(lz); call new(rz)
    call new(f); call new(dh); call new(stor); call new(gfix)
    if (surf_on) call surf_init()
  end subroutine

  subroutine sync_fixed()                                  ! neighbours must know which border cells have a fixed head
    gfix = merge(1.0_dp, 0.0_dp, fixd); call exch(gfix, nz, nx, ny); fixd = gfix > 0.5_dp
  end subroutine

  subroutine coefficients()
    integer :: i, j, k
    !$omp parallel do collapse(2) private(i,k) schedule(static) if (nx*ny*nz > 5000)
    do j = jl, ju; do i = 0, nxu; do k = 1, nz
      if (act(k,i,j)) call soil(h(k,i,j), k, i, j, th(k,i,j), cap(k,i,j), kr(k,i,j), dkr(k,i,j))
    end do; end do; end do
  end subroutine

  !> Flow from cell a to cell b and its derivatives with respect to the two pressure heads
  pure subroutine face(g, ha, hb, za, zb, ka, kb, da, db, newt, q, l, r)
    real(dp), intent(in) :: g, ha, hb, za, zb, ka, kb, da, db
    logical, intent(in) :: newt
    real(dp), intent(out) :: q, l, r
    real(dp) :: d, k, ea, eb
    d = (ha+za)-(hb+zb)
    select case (iwt)
    case (0); k = sqrt(ka*kb)
      ea = 0; eb = 0
      if (ka > 1.0e-200_dp) ea = 0.5_dp*k*da/ka
      if (kb > 1.0e-200_dp) eb = 0.5_dp*k*db/kb
    case (1)
      if (d > 0) then; k = ka; ea = da; eb = 0; else; k = kb; ea = 0; eb = db; end if
    case default; k = 0.5_dp*(ka+kb); ea = 0.5_dp*da; eb = 0.5_dp*db
    end select
    q = g*k*d; l = g*k; r = -g*k
    if (newt) then; l = l+g*d*ea; r = r+g*d*eb; end if
  end subroutine

  subroutine faces(newt)
    logical, intent(in) :: newt
    integer :: i, j, k, m
    if (vor) then
      !$omp parallel do private(i,j,k) if (nx*nz > 5000)
      do m = 1, nface
        i = fa(m); j = fb(m)
        do k = 1, nz
          if (cgf(k,m) <= 0 .or. (fixd(k,i,1) .and. fixd(k,j,1))) then
            qf(k,m) = 0; lf(k,m) = 0; rf(k,m) = 0; cycle
          end if
          call face(cgf(k,m), h(k,i,1), h(k,j,1), elev(k,i,1), elev(k,j,1), kr(k,i,1), kr(k,j,1), dkr(k,i,1), dkr(k,j,1), &
                    newt, qf(k,m), lf(k,m), rf(k,m))
        end do
      end do
    end if
    !$omp parallel private(i,j,k) if (nx*ny*nz > 5000)
    if (.not. vor) then
    !$omp do
    do j = 1, ny; do i = 1, nx+1; do k = 1, nz
      if (cgx(k,i,j) <= 0 .or. (fixd(k,i-1,j) .and. fixd(k,i,j))) then
        qx(k,i,j) = 0; lx(k,i,j) = 0; rx(k,i,j) = 0; cycle
      end if
      call face(cgx(k,i,j), h(k,i-1,j), h(k,i,j), elev(k,i-1,j), elev(k,i,j), kr(k,i-1,j), kr(k,i,j), &
                dkr(k,i-1,j), dkr(k,i,j), newt, qx(k,i,j), lx(k,i,j), rx(k,i,j))
    end do; end do; end do
    !$omp do
    do j = 1, ny+1; do i = 1, nx; do k = 1, nz
      if (cgy(k,i,j) <= 0 .or. (fixd(k,i,j-1) .and. fixd(k,i,j))) then
        qy(k,i,j) = 0; ly(k,i,j) = 0; ry(k,i,j) = 0; cycle
      end if
      call face(cgy(k,i,j), h(k,i,j-1), h(k,i,j), elev(k,i,j-1), elev(k,i,j), kr(k,i,j-1), kr(k,i,j), &
                dkr(k,i,j-1), dkr(k,i,j), newt, qy(k,i,j), ly(k,i,j), ry(k,i,j))
    end do; end do; end do
    end if
    !$omp do
    do j = 1, ny; do i = 1, nx; do k = 2, nz
      if (cgz(k,i,j) <= 0 .or. (fixd(k-1,i,j) .and. fixd(k,i,j))) then
        qz(k,i,j) = 0; lz(k,i,j) = 0; rz(k,i,j) = 0; cycle
      end if
      call face(cgz(k,i,j), h(k-1,i,j), h(k,i,j), elev(k-1,i,j), elev(k,i,j), kr(k-1,i,j), kr(k,i,j), &
                dkr(k-1,i,j), dkr(k,i,j), newt, qz(k,i,j), lz(k,i,j), rz(k,i,j))
    end do; end do; end do
    !$omp end parallel
  end subroutine

  !> Sources that depend on head: wells and rain, gravity drains, evaporation and transpiration
  subroutine sources()
    integer :: i, j, k
    real(dp) :: ep, sr, hat, tp, rd, rb, rt, hrt, w, s, lim, e(nz), d(nz), dep, rf, g, zr
    call et_now(ep, sr, hat, tp, rd, rb, rt, hrt)
    qsrc = 0; dsrc = 0; qev = 0; qtr = 0; qsol = 0
    !$omp parallel do collapse(2) private(i,k,w,s,lim,e,d,dep,rf,g,zr) if (nx*ny*nz > 5000)
    do j = 1, ny; do i = 1, nx
      do k = 1, nz
        if (.not. act(k,i,j) .or. fixd(k,i,j)) cycle
        if (bct(k,i,j) == bt_flux .or. bct(k,i,j) == bt_qvol .or. bct(k,i,j) == bt_seep) then
          qsol(k,i,j) = bcv(k,i,j)
          if (limited(k,i,j)) then                         ! water above the ponding depth (0 on a seepage face) leaves
            w = h(k,i,j)-hlim(k,i,j)
            if (w > 0) then; g = leak(k,i,j); qsol(k,i,j) = qsol(k,i,j)-g*w; dsrc(k,i,j) = -g; end if
          end if
          qsrc(k,i,j) = qsol(k,i,j)
        end if
        if (surf_on .and. k == 1) qsrc(k,i,j) = qsrc(k,i,j)+qpr(i,j)
        if (nsup > 0) then                                 ! withdrawals stop as the water runs out: 5 cm in a stream, 1 m above a well
          qwd(k,i,j) = 0
          if (rwd(k,i,j) > 0 .and. h(k,i,j) > 0) then
            g = hunit*merge(0.5_dp, 10.0_dp, k == 1); w = min(1.0_dp, h(k,i,j)/g); qwd(k,i,j) = -rwd(k,i,j)*w
            qsrc(k,i,j) = qsrc(k,i,j)+qwd(k,i,j); if (w < 1) dsrc(k,i,j) = dsrc(k,i,j)-rwd(k,i,j)/g
          end if
        end if
        if (isdr(k,i,j)) then                              ! unit gradient at the base (VSGRAV_DR)
          g = ks(k,i,j)*kzr(k,i,j)*az(i,j)
          qsrc(k,i,j) = qsrc(k,i,j)-g*kr(k,i,j); dsrc(k,i,j) = dsrc(k,i,j)-g*dkr(k,i,j)
        end if
      end do
      if (bcit .and. sr > 0) then                           ! bare-soil evaporation, limited to the potential rate
        w = 0
        do k = 1, nz; if (isev(k,i,j)) w = w+dz(k,i,j); end do
        s = 0; e = 0; d = 0
        do k = 1, nz
          if (.not. isev(k,i,j) .or. fixd(k,i,j)) cycle
          g = ks(k,i,j)*sr*az(i,j)*dz(k,i,j)/w
          e(k) = g*kr(k,i,j)*(hat-h(k,i,j))
          if (e(k) >= 0) then; e(k) = 0; else; d(k) = g*(dkr(k,i,j)*(hat-h(k,i,j))-kr(k,i,j)); end if
          s = s+e(k)
        end do
        lim = -ep*pevf(i,j)*az(i,j); if (surf_on) then; if (snow(i,j) > 0) lim = 0; end if   ! none under snow
        if (s < lim) then; d = lim/s*d*(1-e/s); e = e*(lim/s); end if     ! the total is fixed; the share of a layer is not
        qev(1:nz,i,j) = e; qsrc(1:nz,i,j) = qsrc(1:nz,i,j)+e; dsrc(1:nz,i,j) = dsrc(1:nz,i,j)+d
      end if
      if (etsim .and. tp > 0) then                         ! root extraction, limited to the potential rate
        s = 0; e = 0; d = 0; dep = 0; zr = rd; if (rootmap) zr = rdxy(i,j)
        do k = 1, nz
          if (.not. act(k,i,j)) cycle
          if (dep > zr) exit
          rf = root(dep, dz(k,i,j), zr, rb, rt)
          dep = dep+dz(k,i,j)
          if (fixd(k,i,j) .or. h(k,i,j) <= hrt) cycle
          g = ks(k,i,j)*rf*vol(k,i,j)
          e(k) = g*kr(k,i,j)*(hrt-h(k,i,j)); d(k) = g*(dkr(k,i,j)*(hrt-h(k,i,j))-kr(k,i,j)); s = s+e(k)
        end do
        lim = -tp*petf(i,j)*az(i,j); if (surf_on) lim = min(0.0_dp, lim+ecan(i,j))
        if (s < lim) then; d = lim/s*d*(1-e/s); e = e*(lim/s); end if
        qtr(1:nz,i,j) = e; qsrc(1:nz,i,j) = qsrc(1:nz,i,j)+e; dsrc(1:nz,i,j) = dsrc(1:nz,i,j)+d
      end if
    end do; end do
  end subroutine

  pure real(dp) function root(z1, z2, rd, rb, rt)          ! VSRDF: root activity, linear with depth
    real(dp), intent(in) :: z1, z2, rd, rb, rt
    real(dp) :: zz, z3
    root = 0
    if (rd <= z1 .or. rd <= 0) return
    if (rd >= z1+z2) then; zz = z1+0.5_dp*z2; z3 = 1; else; zz = 0.5_dp*(z1+rd); z3 = (rd-z1)/z2; end if
    root = z3*(zz*rb+(rd-zz)*rt)/rd
  end function

  !> Evapotranspiration parameters at the current time, linear between ET periods (VSPET)
  subroutine et_now(ep, sr, hat, tp, rd, rb, rt, hrt)
    real(dp), intent(out) :: ep, sr, hat, tp, rd, rb, rt, hrt
    integer :: a, b
    real(dp) :: s, f
    ep = 0; sr = 0; hat = 0; tp = 0; rd = 0; rb = 0; rt = 0; hrt = 0
    if (.not. (bcit .or. etsim)) return
    a = 1; b = 1; f = 0
    if (npv > 1) then
      s = mod(time, npv*etcyc); a = min(npv, int(s/etcyc)+1); b = a+1; if (b > npv) b = 1
      f = mod(s,etcyc)/etcyc
    end if
    ep = v(pev); sr = v(sres); hat = v(ha); tp = v(pet); rd = v(rtdep); rb = v(rtbot); rt = v(rttop); hrt = v(hroot)
    if (ppev >= 0) ep = ppev
    if (ppet >= 0) tp = ppet
  contains
    pure real(dp) function v(x)
      real(dp), intent(in) :: x(:)
      v = x(a)+(x(b)-x(a))*f
    end function
  end subroutine

  !> Residual f = storage - inflow - sources, in volume per time; the matrix too when jac is true.
  subroutine assemble(dt, jac, newt, fsum, scale)
    real(dp), intent(in) :: dt
    logical, intent(in) :: jac, newt
    real(dp), intent(out) :: fsum, scale
    integer :: i, j, k
    real(dp) :: s(2), cs, net, a, b, sg, ln(nz), ld(nz), v0, v1, dv, dq, x
    call coefficients(); call faces(newt); call sources()
    if (overland) then
      call surf_faces(newt)
      if (vor) then; lf(1,:) = lf(1,:)+lof; rf(1,:) = rf(1,:)+rof
      else; lx(1,1:nx+1,1:ny) = lx(1,1:nx+1,1:ny)+lox(1:nx+1,1:ny); rx(1,1:nx+1,1:ny) = rx(1,1:nx+1,1:ny)+rox(1:nx+1,1:ny)
            ly(1,1:nx,1:ny+1) = ly(1,1:nx,1:ny+1)+loy(1:nx,1:ny+1); ry(1,1:nx,1:ny+1) = ry(1,1:nx,1:ny+1)+roy(1:nx,1:ny+1); end if
    end if
    a = 0; b = 0
    associate (m => ls%l(1))
      !$omp parallel do collapse(2) private(i,k,cs,net,sg,ln,ld,v0,v1,dv,dq,x) reduction(+:a,b) if (nx*ny*nz > 5000)
      do j = 1, ny; do i = 1, nx
       if (vor) call sides(i, jac, m%o, ln, ld)
       do k = 1, nz
        if (.not. act(k,i,j)) then
          f(k,i,j) = 0
          if (jac) call unit_row(m, k, i, j)
          cycle
        end if
        cs = vol(k,i,j)/dt; sg = th(k,i,j)*ss(k,i,j)/por(k,i,j)
        stor(k,i,j) = cs*(th(k,i,j)-thold(k,i,j)+sg*(h(k,i,j)-hold(k,i,j)))
        if (vor) then; net = ln(k)+qz(k,i,j)-qz(k+1,i,j)
        else; net = qx(k,i,j)-qx(k,i+1,j)+qy(k,i,j)-qy(k,i,j+1)+qz(k,i,j)-qz(k+1,i,j); end if
        if (overland .and. k == 1) then
          if (vor) then; net = net+over_net(i)
          else; net = net+qox(i,j)-qox(i+1,j)+qoy(i,j)-qoy(i,j+1); end if
          pstor(i,j) = 0; qout(i,j) = 0; dv = 0; dq = 0
          if (.not. fixd(k,i,j)) then
            call surf_store(hold(1,i,j), i, j, v0, x); call surf_store(h(1,i,j), i, j, v1, dv); dv = dv/dt
            pstor(i,j) = (v1-v0)/dt; call surf_out(h(1,i,j), i, j, newt, qout(i,j), dq)
          end if
          net = net-pstor(i,j)-qout(i,j); a = a+abs(pstor(i,j))+abs(qout(i,j))
        end if
        if (fixd(k,i,j)) then
          qfix(k,i,j) = stor(k,i,j)-net; f(k,i,j) = 0; a = a+abs(qfix(k,i,j))+abs(stor(k,i,j))
          if (jac) call unit_row(m, k, i, j)
          cycle
        end if
        qfix(k,i,j) = 0
        f(k,i,j) = stor(k,i,j)-net-qsrc(k,i,j)
        a = a+abs(stor(k,i,j))+abs(qsrc(k,i,j))+1.0e-10_dp*cs*th(k,i,j); b = b+abs(f(k,i,j))
        if (.not. jac) cycle
        if (.not. vor) then
        m%w(k,i,j) = -lx(k,i,j); m%e(k,i,j) = rx(k,i+1,j); m%s(k,i,j) = -ly(k,i,j); m%n(k,i,j) = ry(k,i,j+1)
        ld(k) = -rx(k,i,j)+lx(k,i+1,j)-ry(k,i,j)+ly(k,i,j+1)
        if (fixd(k,i-1,j)) m%w(k,i,j) = 0
        if (fixd(k,i+1,j)) m%e(k,i,j) = 0
        if (fixd(k,i,j-1)) m%s(k,i,j) = 0
        if (fixd(k,i,j+1)) m%n(k,i,j) = 0
        end if
        m%t(k,i,j) = -lz(k,i,j); m%b(k,i,j) = rz(k+1,i,j)
        m%d(k,i,j) = cs*(cap(k,i,j)+sg)+ld(k)-rz(k,i,j)+lz(k+1,i,j)-dsrc(k,i,j)
        if (overland .and. k == 1) then
          if (h(1,i,j) <= 0 .and. h(1,i,j) >= -hclose .and. f(1,i,j) < 0) then      ! about to pond: use the slope of the wet side
            call surf_store(hclose, i, j, v1, dv); dv = dv/dt
          end if
          m%d(k,i,j) = m%d(k,i,j)+dv+dq
        end if
        if (fixd(k-1,i,j)) m%t(k,i,j) = 0
        if (fixd(k+1,i,j)) m%b(k,i,j) = 0
        if (m%d(k,i,j) == 0) m%d(k,i,j) = 1
      end do; end do; end do
    end associate
    s = [b, a]; call gsumv(s); fsum = s(1); scale = max(s(2), tiny(1.0_dp))
  end subroutine

  pure real(dp) function over_net(i)                       ! net overland flow into Voronoi column i
    integer, intent(in) :: i
    integer :: p
    over_net = 0
    do p = hier(1)%ia(i), hier(1)%ia(i+1)-1; over_net = over_net+fs(p)*qof(fc(p)); end do
  end function

  subroutine unit_row(m, k, i, j)
    type(level), intent(inout) :: m
    integer, intent(in) :: k, i, j
    m%d(k,i,j) = 1; m%t(k,i,j) = 0; m%b(k,i,j) = 0
    if (vor) then; m%o(k,hier(1)%ia(i):hier(1)%ia(i+1)-1) = 0
    else; m%w(k,i,j) = 0; m%e(k,i,j) = 0; m%s(k,i,j) = 0; m%n(k,i,j) = 0; end if
  end subroutine

  !> Net flow through the sides of Voronoi column i, and the matrix entries that belong to it
  subroutine sides(i, jac, o, ln, ld)
    integer, intent(in) :: i
    logical, intent(in) :: jac
    real(dp), intent(inout) :: o(:,:)
    real(dp), intent(out) :: ln(nz), ld(nz)
    integer :: p, m, j, k
    ln = 0; ld = 0
    do p = hier(1)%ia(i), hier(1)%ia(i+1)-1
      m = fc(p); j = hier(1)%ja(p)
      if (fs(p) > 0) then
        do k = 1, nz; ln(k) = ln(k)+qf(k,m); end do
        if (jac) then; do k = 1, nz; o(k,p) = -lf(k,m); ld(k) = ld(k)-rf(k,m); end do; end if
      else
        do k = 1, nz; ln(k) = ln(k)-qf(k,m); end do
        if (jac) then; do k = 1, nz; o(k,p) = rf(k,m); ld(k) = ld(k)+lf(k,m); end do; end if
      end if
      if (jac) then; do k = 1, nz; if (fixd(k,j,1)) o(k,p) = 0; end do; end if
    end do
  end subroutine

  ! Ponding and seepage faces (VSPOND and VSSFAC of VS2DT). VS2DT changes a cell between specified flow and fixed head
  ! after each solution, which can go back and forth without end when many cells sit near the limit. Here the excess
  ! water leaves through a very large conductance, so the condition is part of the Newton equations: a cell is held at
  ! the limit to within a tenth of hclose, and takes in less than the applied flux or lets water out as needed.
  pure logical function limited(k, i, j)
    integer, intent(in) :: k, i, j
    limited = (bct(k,i,j) == bt_flux .and. bcv(k,i,j) >= 0) .or. bct(k,i,j) == bt_seep
    if (overland .and. k == 1) limited = .false.           ! the water stays on the surface and flows
  end function

  pure real(dp) function hlim(k, i, j)
    integer, intent(in) :: k, i, j
    hlim = 0; if (bct(k,i,j) == bt_flux) hlim = pond
  end function

  pure real(dp) function leak(k, i, j)
    integer, intent(in) :: k, i, j
    if (vor) then; leak = cgs(k,i,1); else; leak = cgx(k,i,j)+cgx(k,i+1,j)+cgy(k,i,j)+cgy(k,i,j+1); end if
    leak = 1.0e4_dp*(leak+cgz(k,i,j)+cgz(k+1,i,j))+10*bcv(k,i,j)/hclose
    if (surf_on .and. k == 1) leak = leak+10*qpr(i,j)/hclose
    if (leak <= 0) leak = 1.0e4_dp*ks(k,i,j)*az(i,j)/dz(k,i,j)
  end function

  !> h = h0+lam*dh, stopping just past the limit in cells that reach it so that the large conductance does not overshoot
  subroutine advance(h0, lam)
    real(dp), intent(in) :: h0(0:,0:,jl:), lam
    integer :: i, j, k
    real(dp) :: x
    !$omp parallel do collapse(2) private(i,k,x) if (nx*ny*nz > 5000)
    do j = 1, ny; do i = 1, nx; do k = 1, nz
      x = h0(k,i,j)+lam*dh(k,i,j)
      if (limited(k,i,j)) then
        if (h0(k,i,j) <= hlim(k,i,j)) x = min(x, hlim(k,i,j)+0.01_dp*hclose)
      end if
      if (overland .and. k == 1) x = surf_advance(h0(k,i,j), x)
      h(k,i,j) = x
    end do; end do; end do
    call exch(h, nz, nx, ny)
  end subroutine

  real(dp) function norm2f()
    norm2f = sqrt(gsum(sum(f(1:nz,1:nx,1:ny)**2)))
  end function

  !> One time step. On success h, th, the flows and the sources belong to the new time.
  subroutine flow_step(dt, ok, its)
    real(dp), intent(in) :: dt
    logical, intent(out) :: ok
    integer, intent(out) :: its
    integer :: it, li, bt
    logical :: newt, lok
    real(dp) :: fs, sc, big, lam, t0, f0, f1
    real(dp), allocatable :: hsav(:,:,:)
    ok = .false.; its = 0; hsav = h
    call sync_fixed(); call exch(h, nz, nx, ny)
    big = huge(1.0_dp)
    do it = 1, maxit+1
      newt = newton .and. it > npicard
      t0 = wtime()
      call assemble(dt, .true., newt, fs, sc)
      tasm = tasm+wtime()-t0
      if (fs /= fs) return
      if (fs <= rclose*sc .and. (big <= hclose .or. fs <= 1.0e-13_dp*sc)) exit
      if (it > maxit) return
      t0 = wtime()
      call ls_setup(ls)
      call ls_solve(ls, -f, dh, .not. newt .and. .not. overland, lintol, linmax, li, lok)
      tlin = tlin+wtime()-t0
      nlin = nlin+li; its = its+1; nnl = nnl+1
      big = gmax(maxval(abs(dh(1:nz,1:nx,1:ny))))
      if (big /= big .or. big > 1.0e20_dp) return
      lam = 1; if (big > dhmax) lam = dhmax/big
      if (nlsearch > 0 .and. newt) then                  ! optional backtracking on the residual norm
        f0 = norm2f(); hsav = h
        do bt = 0, nlsearch
          call advance(hsav, lam)
          call assemble(dt, .false., .false., fs, sc); f1 = norm2f()
          if (f1 < (1-1.0e-4_dp*lam)*f0) exit
          if (bt < nlsearch) lam = 0.5_dp*lam
        end do
      else
        hsav = h; call advance(hsav, lam)
      end if
      big = big*lam
    end do
    ok = .true.
  end subroutine
end module
