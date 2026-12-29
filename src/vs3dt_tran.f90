!> Advection-dispersion equation with sorption and decay (replaces VTVELO, VTDCOEF, VTSETUP, VTRET*).
!! The six off-diagonal terms of the 3-D dispersion tensor and the TVD correction are evaluated
!! from the latest iterate, so the matrix keeps seven diagonals.
module vs3dt_tran
  use vs3dt_par
  use vs3dt_data
  use vs3dt_linsol
  use vs3dt_flow, only: stor
  use vs3dt_surf, only: surf_store, qof, qox, qoy
  use vs3dt_vor, only: hier, nface, fa, fb, fc, fs, fnx, fny, fmx, fmy, da, db, ccx, ccy
  implicit none
  private
  public :: tran_init, tran_step, tran_one, crin, crout, crdec, cstore, qinm, qload, quptk, qlin, mz
  type(lsys) :: ls
  real(dp), allocatable, dimension(:,:,:) :: gdx1, gdy1, gdz1      ! theta*area*Dnn/distance
  real(dp), allocatable, dimension(:,:,:) :: dxy, dxz, dyx, dyz, dzx, dzy   ! theta*area*off-diagonal terms
  real(dp), allocatable, dimension(:,:,:) :: mx, my, mz, sx, sy, sz, lnew, lold, thn, f, dc, gfix
  ! Voronoi grid, side faces (k,m): dispersive conductance, off-diagonal terms along the face and vertical, mass flow
  real(dp), allocatable, dimension(:,:) :: gdf, dnt, dnz, mf
  real(dp), allocatable, dimension(:,:,:) :: vxc, vyc, gcx, gcy, gcz, l11, l12, l22   ! cell velocity, gradient, least squares
  real(dp) :: crin(nb)=0, crout(nb)=0, crdec=0, cstore=0           ! mass rates of the step, by boundary type
  real(dp) :: oin(nb)=0, oout(nb)=0, odec=0
  ! Water quality: the same equations for one constituent after the other. Mass that enters with water at the surface, mass put into cells, and the
  ! share of the concentration that roots take up
  logical :: qmode=.false., keepd=.false.
  real(dp), allocatable :: qinm(:,:), qload(:,:,:), quptk(:,:,:), qlin(:,:,:)      ! qlin = volume of water a time unit that loses its load by reactions
  integer, allocatable :: nobc(:,:,:)
  real(dp), allocatable :: cbq(:,:,:), lq(:,:,:)
contains
  subroutine tran_init()
    call ls_new(ls, nz, nx, ny, merge(2, 3, iprec == 2))
    if (vor) then
      allocate(gdf(nz,nface), dnt(nz,nface), dnz(nz,nface), mf(nz,nface), source=0.0_dp)
      call new(vxc); call new(vyc); call new(gcx); call new(gcy); call new(gcz); call new(l11); call new(l12); call new(l22)
      call squares()
    else
      call new(gdx1); call new(gdy1); call new(dxy); call new(dxz); call new(dyx); call new(dyz); call new(mx); call new(my)
      call new(sx); call new(sy)
    end if
    call new(gdz1); call new(dzx); call new(dzy); call new(mz); call new(sz)
    if (qual_on) then
      allocate(qinm(nx,ny), qload(nz,nx,ny), quptk(nz,nx,ny), qlin(nz,nx,ny), source=0.0_dp); allocate(nobc, source=0*cbt); call new(cbq); call new(lq)
    end if
    call new(lnew); call new(lold); call new(thn); call new(f); call new(dc); call new(gfix)
  end subroutine

  !> Inverse least-squares matrices for the horizontal gradient at the point of each Voronoi cell. A cell whose active
  !! neighbours lie on one line has a gradient along that line only.
  subroutine squares()
    integer :: i, k, p, j
    real(dp) :: x, y, w, a, b, d, det, tr
    do i = 1, nx; do k = 1, nz
      a = 0; b = 0; d = 0
      do p = hier(1)%ia(i), hier(1)%ia(i+1)-1
        if (af(k,fc(p)) <= 0) cycle
        j = hier(1)%ja(p); x = xc(j)-xc(i); y = yv(j)-yv(i); w = 1/(x*x+y*y); a = a+w*x*x; b = b+w*x*y; d = d+w*y*y
      end do
      det = a*d-b*b; tr = a+d
      if (tr <= 0) cycle
      if (det > 1.0e-6_dp*tr*tr) then; l11(k,i,1) = d/det; l12(k,i,1) = -b/det; l22(k,i,1) = a/det
      else; l11(k,i,1) = a/tr**2; l12(k,i,1) = b/tr**2; l22(k,i,1) = d/tr**2; end if      ! pseudo-inverse
    end do; end do
  end subroutine

  !> Pore velocity at the middle of each Voronoi cell from the flows through its sides (exact for uniform flow)
  subroutine velocities()
    integer :: i, k, p, m
    real(dp) :: q
    !$omp parallel do private(i,k,p,m,q) if (nx*nz > 5000)
    do i = 1, nx
      vxc(:,i,1) = 0; vyc(:,i,1) = 0
      do p = hier(1)%ia(i), hier(1)%ia(i+1)-1
        m = fc(p)
        do k = 1, nz
          q = -fs(p)*qf(k,m); vxc(k,i,1) = vxc(k,i,1)+q*(fmx(m)-ccx(gi(i))); vyc(k,i,1) = vyc(k,i,1)+q*(fmy(m)-ccy(gi(i)))
        end do
      end do
      do k = 1, nz
        if (.not. act(k,i,1)) cycle
        q = 1/(vol(k,i,1)*th(k,i,1)); vxc(k,i,1) = vxc(k,i,1)*q; vyc(k,i,1) = vyc(k,i,1)*q
      end do
    end do
    call exch(vxc, nz, nx, ny); call exch(vyc, nz, nx, ny)
  end subroutine

  subroutine dispersion_v()
    integer :: k, m, a, b
    real(dp) :: u, v, w, tf, g, al, at, av, dm, s, wa(nz+1), wb(nz+1), vx, vy
    call velocities(); call exch(qz, nz, nx, ny)
    !$omp parallel do private(k,m,a,b,u,v,w,tf,g,al,at,av,dm,s,wa,wb) if (nx*nz > 5000)
    do m = 1, nface
      a = fa(m); b = fb(m); wa = qz(1:nz+1,a,1)/az(a,1); wb = qz(1:nz+1,b,1)/az(b,1)
      do k = 1, nz
        if (af(k,m) <= 0) cycle
        tf = 0.5_dp*(th(k,a,1)+th(k,b,1)); g = tf*af(k,m)
        u = qf(k,m)/g                                      ! across the face, along the face, vertical
        v = 0.5_dp*(-fny(m)*(vxc(k,a,1)+vxc(k,b,1))+fnx(m)*(vyc(k,a,1)+vyc(k,b,1)))
        w = 0.25_dp*((wa(k)+wa(k+1))/th(k,a,1)+(wb(k)+wb(k+1))/th(k,b,1))
        call pair(mat(k,a,1), mat(k,b,1), al, at, av, dm); s = rnorm(u, v, w)
        gdf(k,m) = g*((al*u*u+at*v*v+av*w*w)*s+dm)/(da(m)+db(m))
        dnt(k,m) = g*(al-at)*u*v*s; dnz(k,m) = g*(al-av)*u*w*s
      end do
    end do
    !$omp parallel do private(k,m,vx,vy,w,tf,g,al,at,av,dm,s) if (nx*nz > 5000)
    do m = 1, nx; do k = 2, nz
      if (.not. (act(k,m,1) .and. act(k-1,m,1))) cycle
      tf = 0.5_dp*(th(k-1,m,1)+th(k,m,1)); g = tf*az(m,1); w = qz(k,m,1)/g
      vx = 0.5_dp*(vxc(k-1,m,1)+vxc(k,m,1)); vy = 0.5_dp*(vyc(k-1,m,1)+vyc(k,m,1))
      call pair(mat(k-1,m,1), mat(k,m,1), al, at, av, dm); s = rnorm(vx, vy, w)
      gdz1(k,m,1) = g*((av*(vx*vx+vy*vy)+al*w*w)*s+dm)/(0.5_dp*(dz(k-1,m,1)+dz(k,m,1)))
      dzx(k,m,1) = g*(al-av)*vx*w*s; dzy(k,m,1) = g*(al-av)*vy*w*s
    end do; end do
  end subroutine

  subroutine mass_flows_v()
    integer :: i, k, m, p, a, b, j
    real(dp) :: x, y, w, r1(nz), r2(nz), d, r, ca, cb, sg
    !$omp parallel do private(i,k,p,j,x,y,w,r1,r2,d) if (nx*nz > 5000)
    do i = 1, nx
      r1 = 0; r2 = 0
      do p = hier(1)%ia(i), hier(1)%ia(i+1)-1
        j = hier(1)%ja(p); x = xc(j)-xc(i); y = yv(j)-yv(i); w = 1/(x*x+y*y)
        do k = 1, nz
          if (af(k,fc(p)) <= 0) cycle
          d = w*(c(k,j,1)-c(k,i,1)); r1(k) = r1(k)+d*x; r2(k) = r2(k)+d*y
        end do
      end do
      do k = 1, nz
        gcx(k,i,1) = l11(k,i,1)*r1(k)+l12(k,i,1)*r2(k); gcy(k,i,1) = l12(k,i,1)*r1(k)+l22(k,i,1)*r2(k)
        gcz(k,i,1) = dcz(k,i,1); sz(k,i,1) = 0
        if (act(k-1,i,1) .and. act(k,i,1) .and. act(k+1,i,1)) sz(k,i,1) = vl(2*(c(k,i,1)-c(k-1,i,1))/(dz(k-1,i,1)+dz(k,i,1)), &
                                                                            2*(c(k+1,i,1)-c(k,i,1))/(dz(k,i,1)+dz(k+1,i,1)))
      end do
    end do
    call exch(gcx, nz, nx, ny); call exch(gcy, nz, nx, ny); call exch(gcz, nz, nx, ny)
    !$omp parallel do private(m,k,a,b,x,y,d,r,ca,cb,sg) if (nx*nz > 5000)
    do m = 1, nface
      a = fa(m); b = fb(m); x = xc(b)-xc(a); y = yv(b)-yv(a)
      do k = 1, nz
        if (af(k,m) <= 0) cycle
        ca = c(k,a,1); cb = c(k,b,1)
        select case (iadv)
        case (0); mf(k,m) = qf(k,m)*0.5_dp*(ca+cb)
        case (1); mf(k,m) = qf(k,m)*merge(ca, cb, qf(k,m) > 0)
        case default                                       ! van Leer limiter; the upstream slope comes from the cell gradient
          if (qf(k,m) > 0) then; d = cb-ca; r = 2*(gcx(k,a,1)*x+gcy(k,a,1)*y)-d; sg = da(m)/(da(m)+db(m))
          else; d = ca-cb; r = -2*(gcx(k,b,1)*x+gcy(k,b,1)*y)-d; sg = db(m)/(da(m)+db(m)); ca = cb; end if
          if (r*d > 0) ca = ca+sg*2*r*d/(r+d)
          mf(k,m) = qf(k,m)*ca; ca = c(k,a,1)
        end select
        mf(k,m) = mf(k,m)+gdf(k,m)*(ca-cb)-dnz(k,m)*0.5_dp*(gcz(k,a,1)+gcz(k,b,1)) &
                 -dnt(k,m)*0.5_dp*(-fny(m)*(gcx(k,a,1)+gcx(k,b,1))+fnx(m)*(gcy(k,a,1)+gcy(k,b,1)))
      end do
    end do
    !$omp parallel do private(i,k) if (nx*nz > 5000)
    do i = 1, nx; do k = 2, nz
      mz(k,i,1) = adv(qz(k,i,1), c(k-1,i,1), c(k,i,1), sz(k-1,i,1), sz(k,i,1), dz(k-1,i,1), dz(k,i,1)) &
          +gdz1(k,i,1)*(c(k-1,i,1)-c(k,i,1))-dzx(k,i,1)*0.5_dp*(gcx(k-1,i,1)+gcx(k,i,1))-dzy(k,i,1)*0.5_dp*(gcy(k-1,i,1)+gcy(k,i,1))
    end do; end do
  end subroutine

  pure subroutine pair(a1, a2, al, at, av, dm)
    integer, intent(in) :: a1, a2
    real(dp), intent(out) :: al, at, av, dm
    al = sqrt(mal(a1)*mal(a2)); at = sqrt(math(a1)*math(a2)); av = sqrt(matv(a1)*matv(a2)); dm = sqrt(mdm(a1)*mdm(a2))
  end subroutine
  pure real(dp) function rnorm(u, v, w)
    real(dp), intent(in) :: u, v, w
    rnorm = sqrt(u*u+v*v+w*w); if (rnorm > 0) rnorm = 1/rnorm
  end function
  pure real(dp) function vl(a, b)
    real(dp), intent(in) :: a, b
    vl = 0; if (a*b > 0) vl = 2*a*b/(a+b)
  end function

  !> Sorbed mass per volume of soil and its slope (isotherms of VS2DT)
  pure subroutine sorb(cc, m, s, ds)
    real(dp), intent(in) :: cc
    integer, intent(in) :: m
    real(dp), intent(out) :: s, ds
    real(dp) :: d
    s = 0; ds = 0
    select case (isorp)
    case (1)                                               ! Freundlich, linear when s2 = 1
      if (ms2(m) == 1) then; ds = mrho(m)*ms1(m); s = ds*cc
      else if (cc > 0) then; s = mrho(m)*ms1(m)*cc**ms2(m); ds = ms2(m)*s/cc; end if
    case (2)                                               ! Langmuir: s1 = coefficient, s2 = maximum
      if (cc > 0) then; d = 1+ms1(m)*cc; s = mrho(m)*ms1(m)*ms2(m)*cc/d; ds = mrho(m)*ms1(m)*ms2(m)/d**2
      else; ds = mrho(m)*ms1(m)*ms2(m); s = ds*cc; end if
    case (3)                                               ! monovalent-monovalent exchange: Km, Q, C0
      d = cc*(ms1(m)-1)+ms3(m); s = mrho(m)*ms1(m)*ms2(m)*cc/d; ds = mrho(m)*ms1(m)*ms2(m)*ms3(m)/d**2
    case (4)                                               ! divalent-divalent exchange
      d = 2*cc*(ms1(m)-1)+ms3(m); s = mrho(m)*ms1(m)*ms2(m)*cc/d; ds = mrho(m)*ms1(m)*ms2(m)*ms3(m)/d**2
    end select
  end subroutine

  !> Full dispersion tensor on every face (VTDCOEF in three dimensions)
  subroutine dispersion()
    integer :: i, j, k, m1, m2
    real(dp) :: u, v, w, tf, a, al, at, av, dm, s
    call exch(qx, nz, nx, ny); call exch(qy, nz, nx, ny); call exch(qz, nz, nx, ny)
    !$omp parallel do private(i,k,m1,m2,u,v,w,tf,a,al,at,av,dm,s) if (nx*ny*nz > 5000)
    do j = 1, ny+1; do i = 1, nx+1; do k = 1, nz
      if (j <= ny .and. ax(k,i,j) > 0) then
        tf = 0.5_dp*(th(k,i-1,j)+th(k,i,j)); a = ax(k,i,j)
        u = qx(k,i,j)/(tf*a)
        v = avgy(k,i-1,j,i,j); w = avgz(k,i-1,j,i,j)
        call pair(mat(k,i-1,j), mat(k,i,j), al, at, av, dm); s = rnorm(u, v, w)
        gdx1(k,i,j) = tf*a*((al*u*u+at*v*v+av*w*w)*s+dm)/(xc(i)-xc(i-1))
        dxy(k,i,j) = tf*a*(al-at)*u*v*s; dxz(k,i,j) = tf*a*(al-av)*u*w*s
      end if
      if (i <= nx .and. ay(k,i,j) > 0) then
        tf = 0.5_dp*(th(k,i,j-1)+th(k,i,j)); a = ay(k,i,j)
        v = qy(k,i,j)/(tf*a)
        u = avgx(k,i,j-1,i,j); w = avgz(k,i,j-1,i,j)
        call pair(mat(k,i,j-1), mat(k,i,j), al, at, av, dm); s = rnorm(u, v, w)
        gdy1(k,i,j) = tf*a*((at*u*u+al*v*v+av*w*w)*s+dm)/(yc(j)-yc(j-1))
        dyx(k,i,j) = tf*a*(al-at)*u*v*s; dyz(k,i,j) = tf*a*(al-av)*v*w*s
      end if
      if (i <= nx .and. j <= ny .and. k > 1) then
        if (act(k,i,j) .and. act(k-1,i,j)) then
          tf = 0.5_dp*(th(k-1,i,j)+th(k,i,j)); a = az(i,j)
          w = qz(k,i,j)/(tf*a)
          u = 0.5_dp*(vcx(k-1,i,j)+vcx(k,i,j)); v = 0.5_dp*(vcy(k-1,i,j)+vcy(k,i,j))
          call pair(mat(k-1,i,j), mat(k,i,j), al, at, av, dm); s = rnorm(u, v, w)
          gdz1(k,i,j) = tf*a*((av*(u*u+v*v)+al*w*w)*s+dm)/(0.5_dp*(dz(k-1,i,j)+dz(k,i,j)))
          dzx(k,i,j) = tf*a*(al-av)*u*w*s; dzy(k,i,j) = tf*a*(al-av)*v*w*s
        end if
      end if
    end do; end do; end do
  contains
    ! Arguments are passed explicitly: an internal procedure does not see OpenMP private copies of host variables.
    real(dp) function vcx(k, i, j)                         ! pore velocity at the cell centre from its two faces
      integer, intent(in) :: k, i, j
      vcx = 0
      if (ax(k,i,j) > 0)   vcx = vcx+0.5_dp*qx(k,i,j)/ax(k,i,j)
      if (i <= nx) then; if (ax(k,i+1,j) > 0) vcx = vcx+0.5_dp*qx(k,i+1,j)/ax(k,i+1,j); end if
      vcx = vcx/th(k,i,j)
    end function
    real(dp) function vcy(k, i, j)
      integer, intent(in) :: k, i, j
      vcy = 0
      if (ay(k,i,j) > 0)   vcy = vcy+0.5_dp*qy(k,i,j)/ay(k,i,j)
      if (j <= ny) then; if (ay(k,i,j+1) > 0) vcy = vcy+0.5_dp*qy(k,i,j+1)/ay(k,i,j+1); end if
      vcy = vcy/th(k,i,j)
    end function
    real(dp) function vcz(k, i, j)
      integer, intent(in) :: k, i, j
      vcz = 0.5_dp*(qz(k,i,j)+qz(k+1,i,j))/(max(az(i,j),dx(i)*dy(j))*th(k,i,j))
      if (radial) vcz = 0.5_dp*(qz(k,i,j)+qz(k+1,i,j))/(2*acos(-1.0_dp)*max(xc(i),0.5_dp*dx(i))*dx(i)*th(k,i,j))
    end function
    real(dp) function avgx(k, i1, j1, i2, j2)
      integer, intent(in) :: k, i1, j1, i2, j2
      avgx = 0.5_dp*(vcx(k,i1,j1)+vcx(k,i2,j2))
    end function
    real(dp) function avgy(k, i1, j1, i2, j2)
      integer, intent(in) :: k, i1, j1, i2, j2
      avgy = 0.5_dp*(vcy(k,i1,j1)+vcy(k,i2,j2))
    end function
    real(dp) function avgz(k, i1, j1, i2, j2)
      integer, intent(in) :: k, i1, j1, i2, j2
      avgz = 0.5_dp*(vcz(k,i1,j1)+vcz(k,i2,j2))
    end function
  end subroutine

  pure real(dp) function grad(cm, c0, cp, am, ap, dm, dp1)  ! gradient at a cell from its active neighbours
    real(dp), intent(in) :: cm, c0, cp, dm, dp1
    logical, intent(in) :: am, ap
    if (am .and. ap) then; grad = (cp-cm)/(dm+dp1)
    else if (ap) then; grad = (cp-c0)/dp1
    else if (am) then; grad = (c0-cm)/dm
    else; grad = 0; end if
  end function
  real(dp) function dcx(k, i, j)
    integer, intent(in) :: k, i, j
    dcx = 0; if (i < 1 .or. i > nx) return
    dcx = grad(c(k,i-1,j), c(k,i,j), c(k,i+1,j), act(k,i-1,j), act(k,i+1,j), xc(i)-xc(i-1), xc(i+1)-xc(i))
  end function
  real(dp) function dcy(k, i, j)
    integer, intent(in) :: k, i, j
    dcy = 0; if (j < 1 .or. j > ny) return
    dcy = grad(c(k,i,j-1), c(k,i,j), c(k,i,j+1), act(k,i,j-1), act(k,i,j+1), yc(j)-yc(j-1), yc(j+1)-yc(j))
  end function
  real(dp) function dcz(k, i, j)
    integer, intent(in) :: k, i, j
    dcz = grad(c(k-1,i,j), c(k,i,j), c(k+1,i,j), act(k-1,i,j), act(k+1,i,j), &
               0.5_dp*(dz(k-1,i,j)+dz(k,i,j)), 0.5_dp*(dz(k,i,j)+dz(k+1,i,j)))
  end function

  subroutine slopes()                                      ! van Leer limited slopes for the TVD scheme
    integer :: i, j, k
    do j = 1, ny; do i = 1, nx; do k = 1, nz
      sx(k,i,j) = 0; sy(k,i,j) = 0; sz(k,i,j) = 0
      if (.not. act(k,i,j)) cycle
      if (act(k,i-1,j) .and. act(k,i+1,j)) sx(k,i,j) = vl((c(k,i,j)-c(k,i-1,j))/(xc(i)-xc(i-1)), (c(k,i+1,j)-c(k,i,j))/(xc(i+1)-xc(i)))
      if (act(k,i,j-1) .and. act(k,i,j+1)) sy(k,i,j) = vl((c(k,i,j)-c(k,i,j-1))/(yc(j)-yc(j-1)), (c(k,i,j+1)-c(k,i,j))/(yc(j+1)-yc(j)))
      if (act(k-1,i,j) .and. act(k+1,i,j)) sz(k,i,j) = vl(2*(c(k,i,j)-c(k-1,i,j))/(dz(k-1,i,j)+dz(k,i,j)), &
                                                          2*(c(k+1,i,j)-c(k,i,j))/(dz(k,i,j)+dz(k+1,i,j)))
    end do; end do; end do
    call exch(sx, nz, nx, ny); call exch(sy, nz, nx, ny); call exch(sz, nz, nx, ny)
  end subroutine

  pure real(dp) function adv(q, ca, cb, sa, sb, da, db)    ! advective mass flow from cell a to cell b
    real(dp), intent(in) :: q, ca, cb, sa, sb, da, db
    select case (iadv)
    case (0); adv = q*0.5_dp*(ca+cb)
    case (1); adv = q*merge(ca, cb, q > 0)
    case default
      if (q > 0) then; adv = q*(ca+0.5_dp*da*sa); else; adv = q*(cb-0.5_dp*db*sb); end if
    end select
  end function

  subroutine mass_flows()
    integer :: i, j, k
    if (iadv == 2) call slopes()
    !$omp parallel do private(i,k) if (nx*ny*nz > 5000)
    do j = 1, ny+1; do i = 1, nx+1; do k = 1, nz
      if (j <= ny .and. ax(k,i,j) > 0) mx(k,i,j) = adv(qx(k,i,j), c(k,i-1,j), c(k,i,j), sx(k,i-1,j), sx(k,i,j), dx(i-1), dx(i)) &
          +gdx1(k,i,j)*(c(k,i-1,j)-c(k,i,j)) &
          -dxy(k,i,j)*0.5_dp*(dcy(k,i-1,j)+dcy(k,i,j))-dxz(k,i,j)*0.5_dp*(dcz(k,i-1,j)+dcz(k,i,j))
      if (i <= nx .and. ay(k,i,j) > 0) my(k,i,j) = adv(qy(k,i,j), c(k,i,j-1), c(k,i,j), sy(k,i,j-1), sy(k,i,j), dy(j-1), dy(j)) &
          +gdy1(k,i,j)*(c(k,i,j-1)-c(k,i,j)) &
          -dyx(k,i,j)*0.5_dp*(dcx(k,i,j-1)+dcx(k,i,j))-dyz(k,i,j)*0.5_dp*(dcz(k,i,j-1)+dcz(k,i,j))
      if (i <= nx .and. j <= ny .and. k > 1) mz(k,i,j) = adv(qz(k,i,j), c(k-1,i,j), c(k,i,j), sz(k-1,i,j), sz(k,i,j), &
          dz(k-1,i,j), dz(k,i,j))+gdz1(k,i,j)*(c(k-1,i,j)-c(k,i,j)) &
          -dzx(k,i,j)*0.5_dp*(dcx(k-1,i,j)+dcx(k,i,j))-dzy(k,i,j)*0.5_dp*(dcy(k-1,i,j)+dcy(k,i,j))
    end do; end do; end do
  end subroutine

  !> Mass sources of one cell by boundary type, and the derivative with respect to its concentration
  subroutine cell_source(k, i, j, s, ds)
    integer, intent(in) :: k, i, j
    real(dp), intent(out) :: s(nb), ds
    real(dp) :: q, cin
    integer :: b
    s = 0; ds = 0; cin = 0; if (cbt(k,i,j) == 0) cin = cbv(k,i,j)
    if (fixd(k,i,j)) then; q = qfix(k,i,j); else; q = qsol(k,i,j); end if
    select case (bct(k,i,j))
    case (bt_head); b = b_fix
    case (bt_flux); b = b_flux
    case (bt_seep); b = b_seep
    case (bt_qvol); b = b_well
    case default; b = b_oth
    end select
    if (q > 0) then; s(b) = q*cin; else; s(b) = q*c(k,i,j); ds = q; end if
    if (isdr(k,i,j) .and. .not. fixd(k,i,j)) then
      q = qsrc(k,i,j)-qsol(k,i,j)-qev(k,i,j)-qtr(k,i,j); if (surf_on .and. k == 1) q = q-qpr(i,j)
      if (nsup > 0) q = q-qwd(k,i,j)
      s(b_drain) = q*c(k,i,j); ds = ds+q
    end if
    if (qmode) then
      s(b_tran) = qtr(k,i,j)*quptk(k,i,j)*c(k,i,j); ds = ds+qtr(k,i,j)*quptk(k,i,j); s(b_oth) = s(b_oth)+qload(k,i,j)-qlin(k,i,j)*c(k,i,j); ds = ds-qlin(k,i,j); if (k == 1) s(b_rain) = qinm(i,j)
    else if (root_solute) then; s(b_tran) = qtr(k,i,j)*c(k,i,j); ds = ds+qtr(k,i,j); end if
    if (surf_on .and. k == 1 .and. .not. qmode) s(b_rain) = qpr(i,j)*cin      ! rain and snowmelt carry the concentration of the boundary record
    if (nsup > 0) then; s(b_wdr) = qwd(k,i,j)*c(k,i,j); ds = ds+qwd(k,i,j); end if
    if (overland .and. k == 1) then; s(b_out) = -qout(i,j)*c(k,i,j); ds = ds-qout(i,j); end if
    if (cbt(k,i,j) == 2) s(b_oth) = s(b_oth)+cbv(k,i,j)
  end subroutine

  !> One step for one constituent of the water quality, without sorption and decay; its concentrations are a. rainc and groundc come in with water
  !! over the boundaries, at the land surface and below it. fresh = first constituent of the step, for which the dispersion is worked out.
  subroutine tran_one(a, dt, rainc, groundc, fresh, ok)
    real(dp), allocatable, intent(inout) :: a(:,:,:)
    real(dp), intent(in) :: dt, rainc, groundc
    logical, intent(in) :: fresh
    logical, intent(out) :: ok
    real(dp), allocatable :: c1(:,:,:), c2(:,:,:), b1(:,:,:), l1(:,:,:)
    integer, allocatable :: t1(:,:,:)
    real(dp) :: lam(maxmat), o1(nb), o2(nb), o3
    integer :: is
    is = isorp; isorp = 0; lam = mlam; mlam = 0; o1 = oin; o2 = oout; o3 = odec
    call move_alloc(c, c1); call move_alloc(cold, c2); call move_alloc(cbv, b1); call move_alloc(cbt, t1); call move_alloc(lold, l1)
    allocate(cold, source=a); call move_alloc(a, c); call move_alloc(nobc, cbt); call move_alloc(lq, lold); call move_alloc(cbq, cbv)
    cbv = groundc; cbv(1,:,:) = rainc
    qmode = .true.; keepd = .not. fresh
    call tran_step(dt, .true., ok)
    qmode = .false.; keepd = .false.
    call move_alloc(c, a); deallocate(cold); call move_alloc(cbt, nobc); call move_alloc(lold, lq); call move_alloc(cbv, cbq)
    call move_alloc(c1, c); call move_alloc(c2, cold); call move_alloc(b1, cbv); call move_alloc(t1, cbt); call move_alloc(l1, lold)
    isorp = is; mlam = lam; oin = o1; oout = o2; odec = o3
  end subroutine

  subroutine tran_step(dt, first, ok)
    real(dp), intent(in) :: dt
    logical, intent(in) :: first
    logical, intent(out) :: ok
    integer :: i, j, k, it, li, m, p
    real(dp) :: w, s(nb), ds, so, sn, sl, big, cmx, v, r, su, dg, tv(2*nb+2), side
    real(dp) :: wo, wn, x
    logical :: lok
    ok = .false.
    if (keepd) then; continue; else if (vor) then; call dispersion_v(); else; call dispersion(); end if
    thn(1:nz,1:nx,1:ny) = thold(1:nz,1:nx,1:ny)
    do j = 1, ny; do i = 1, nx; do k = 1, nz              ! moisture at the new time, elastic storage included
      if (act(k,i,j)) thn(k,i,j) = thold(k,i,j)+stor(k,i,j)*dt/vol(k,i,j)
    end do; end do; end do
    w = tweight; if (first) w = 1
    cmx = max(gmax(maxval(abs(c))), gmax(maxval(abs(cbv), mask=cbt /= 2)), tiny(1.0_dp)); if (qmode) cmx = max(cmx, 1.0e-3_dp)
    call exch(c, nz, nx, ny)
    do it = 1, citmax
      if (vor) then; call mass_flows_v(); else; call mass_flows(); end if
      associate (a => ls%l(1))
        !$omp parallel do collapse(2) private(i,k,m,s,ds,so,sn,sl,v,dg,side,p,wo,wn,x) if (nx*ny*nz > 5000)
        do j = 1, ny; do i = 1, nx; do k = 1, nz
          if (vor) then; a%o(k,hier(1)%ia(i):hier(1)%ia(i+1)-1) = 0
          else; a%w(k,i,j) = 0; a%e(k,i,j) = 0; a%s(k,i,j) = 0; a%n(k,i,j) = 0; end if
          a%t(k,i,j) = 0; a%b(k,i,j) = 0; a%d(k,i,j) = 1
          f(k,i,j) = 0; lnew(k,i,j) = 0
          if (.not. act(k,i,j)) cycle
          m = mat(k,i,j); v = vol(k,i,j)
          call sorb(cold(k,i,j), m, so, sl); call sorb(c(k,i,j), m, sn, sl)
          call cell_source(k, i, j, s, ds)
          if (vor) then
            side = 0; do p = hier(1)%ia(i), hier(1)%ia(i+1)-1; side = side+fs(p)*mf(k,fc(p)); end do
          else; side = mx(k,i,j)-mx(k,i+1,j)+my(k,i,j)-my(k,i,j+1); end if
          wo = 0; wn = 0                                     ! water on the surface mixes with the top cell
          if (overland .and. k == 1) then
            call surf_store(hold(1,i,j), i, j, wo, x); call surf_store(h(1,i,j), i, j, wn, x); side = side+over_mass(i, j)
          end if
          lnew(k,i,j) = side+mz(k,i,j)-mz(k+1,i,j)+sum(s) &
                       -mlam(m)*v*(th(k,i,j)*c(k,i,j)+sn)
          f(k,i,j) = v*(thn(k,i,j)*c(k,i,j)-thold(k,i,j)*cold(k,i,j)+sn-so)/dt+(wn*c(k,i,j)-wo*cold(k,i,j))/dt-w*lnew(k,i,j)-(1-w)*lold(k,i,j)
          if (cbt(k,i,j) == 1) then; gfix(k,i,j) = f(k,i,j); f(k,i,j) = 0; cycle; end if
          gfix(k,i,j) = 0; dg = 0
          if (vor) then
            do p = hier(1)%ia(i), hier(1)%ia(i+1)-1
              call pairc(fs(p)*qf(k,fc(p)), gdf(k,fc(p)), w, a%o(k,p), dg)
              if (cbt(k,hier(1)%ja(p),1) == 1) a%o(k,p) = 0
            end do
          else
          call pairc(qx(k,i,j), gdx1(k,i,j), w, a%w(k,i,j), dg); call pairc(-qx(k,i+1,j), gdx1(k,i+1,j), w, a%e(k,i,j), dg)
          call pairc(qy(k,i,j), gdy1(k,i,j), w, a%s(k,i,j), dg); call pairc(-qy(k,i,j+1), gdy1(k,i,j+1), w, a%n(k,i,j), dg)
          if (cbt(k,i-1,j) == 1) a%w(k,i,j) = 0
          if (cbt(k,i+1,j) == 1) a%e(k,i,j) = 0
          if (cbt(k,i,j-1) == 1) a%s(k,i,j) = 0
          if (cbt(k,i,j+1) == 1) a%n(k,i,j) = 0
          end if
          call pairc(qz(k,i,j), gdz1(k,i,j), w, a%t(k,i,j), dg); call pairc(-qz(k+1,i,j), gdz1(k+1,i,j), w, a%b(k,i,j), dg)
          if (overland .and. k == 1) then
            if (vor) then
              do p = hier(1)%ia(i), hier(1)%ia(i+1)-1
                if (cbt(1,hier(1)%ja(p),1) /= 1) a%o(1,p) = a%o(1,p)-w*max(fs(p)*qof(fc(p)),0.0_dp)
                dg = dg+max(-fs(p)*qof(fc(p)),0.0_dp)
              end do
            else
              if (cbt(1,i-1,j) /= 1) a%w(1,i,j) = a%w(1,i,j)-w*max(qox(i,j),0.0_dp)
              if (cbt(1,i+1,j) /= 1) a%e(1,i,j) = a%e(1,i,j)-w*max(-qox(i+1,j),0.0_dp)
              if (cbt(1,i,j-1) /= 1) a%s(1,i,j) = a%s(1,i,j)-w*max(qoy(i,j),0.0_dp)
              if (cbt(1,i,j+1) /= 1) a%n(1,i,j) = a%n(1,i,j)-w*max(-qoy(i,j+1),0.0_dp)
              dg = dg+max(-qox(i,j),0.0_dp)+max(qox(i+1,j),0.0_dp)+max(-qoy(i,j),0.0_dp)+max(qoy(i,j+1),0.0_dp)
            end if
          end if
          a%d(k,i,j) = v*(thn(k,i,j)+sl)/dt+wn/dt+w*(dg-ds+mlam(m)*v*(th(k,i,j)+sl))
          if (cbt(k-1,i,j) == 1) a%t(k,i,j) = 0
          if (cbt(k+1,i,j) == 1) a%b(k,i,j) = 0
        end do; end do; end do
      end associate
      if (it > 1) then; if (big <= ctol*cmx) exit; end if
      if (it == citmax) return
      call ls_setup(ls)
      call ls_solve(ls, -f, dc, .false., 1.0e-6_dp, linmax, li, lok)
      nclin = nclin+li; ncit = ncit+1
      big = gmax(maxval(abs(dc(1:nz,1:nx,1:ny))))
      if (big /= big .or. .not. lok) return
      c = c+dc; call exch(c, nz, nx, ny)
      if (qmode) cmx = max(cmx, gmax(maxval(abs(c(1:nz,1:nx,1:ny)))))
    end do
    ok = .true.; lold = lnew
    ! mass rates of the step
    s = 0; crin = 0; crout = 0; crdec = 0; cstore = 0
    do j = 1, ny; do i = 1, nx; do k = 1, nz
      if (.not. act(k,i,j)) cycle
      m = mat(k,i,j); v = vol(k,i,j)
      call sorb(cold(k,i,j), m, so, sl); call sorb(c(k,i,j), m, sn, sl)
      call cell_source(k, i, j, s, ds)
      crin = crin+max(s,0.0_dp); crout = crout-min(s,0.0_dp)
      crdec = crdec+mlam(m)*v*(th(k,i,j)*c(k,i,j)+sn)
      cstore = cstore+v*(thn(k,i,j)*c(k,i,j)-thold(k,i,j)*cold(k,i,j)+sn-so)/dt
      if (overland .and. k == 1) then
        call surf_store(hold(1,i,j), i, j, wo, x); call surf_store(h(1,i,j), i, j, wn, x); cstore = cstore+(wn*c(k,i,j)-wo*cold(k,i,j))/dt
      end if
    end do; end do; end do
    tv(1:nb) = crin; tv(nb+1:2*nb) = crout; tv(2*nb+1) = crdec; tv(2*nb+2) = cstore; call gsumv(tv)
    crin = w*tv(1:nb)+(1-w)*oin; crout = w*tv(nb+1:2*nb)+(1-w)*oout; crdec = w*tv(2*nb+1)+(1-w)*odec; cstore = tv(2*nb+2)
    oin = tv(1:nb); oout = tv(nb+1:2*nb); odec = tv(2*nb+1)
    r = 0; su = 0                                          ! mass supplied by the fixed-concentration cells
    do j = 1, ny; do i = 1, nx; do k = 1, nz
      if (cbt(k,i,j) == 1) then; r = r+max(gfix(k,i,j),0.0_dp); su = su-min(gfix(k,i,j),0.0_dp); end if
    end do; end do; end do
    crin(b_oth) = crin(b_oth)+gsum(r); crout(b_oth) = crout(b_oth)+gsum(su)
  contains
    real(dp) function over_mass(i, j)                      ! net mass flow over the land surface into a column, upstream
      integer, intent(in) :: i, j
      integer :: p
      real(dp) :: q
      over_mass = 0
      if (vor) then
        do p = hier(1)%ia(i), hier(1)%ia(i+1)-1
          q = fs(p)*qof(fc(p)); over_mass = over_mass+q*merge(c(1,hier(1)%ja(p),1), c(1,i,1), q > 0)
        end do
      else
        over_mass = up(qox(i,j), c(1,i-1,j), c(1,i,j))+up(-qox(i+1,j), c(1,i+1,j), c(1,i,j)) &
                   +up(qoy(i,j), c(1,i,j-1), c(1,i,j))+up(-qoy(i,j+1), c(1,i,j+1), c(1,i,j))
      end if
    end function
    pure real(dp) function up(q, cn, cc)                   ! q > 0 brings water with the neighbour's concentration
      real(dp), intent(in) :: q, cn, cc
      up = q*merge(cn, cc, q > 0)
    end function
    pure subroutine pairc(q, g, w, o, dg)                  ! q is the flow into the cell, g the dispersive conductance
      real(dp), intent(in) :: q, g, w
      real(dp), intent(out) :: o
      real(dp), intent(inout) :: dg
      if (iadv == 0) then
        o = -w*(g+0.5_dp*q); dg = dg+g-0.5_dp*q
      else
        o = -w*(g+max(q,0.0_dp)); dg = dg+g+max(-q,0.0_dp)
      end if
    end subroutine
  end subroutine
end module
