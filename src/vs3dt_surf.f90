!> Water on the land surface: overland and channel flow (diffusive or kinematic wave), snow and canopy interception.
!! The pressure head of the top cell of a column, when above zero, is the depth of water on the surface (Kollet and
!! Maxwell, 2006). So runoff, infiltration, seepage and streamflow are parts of the same Newton equations as the soil.
module vs3dt_surf
  use vs3dt_par
  use vs3dt_data
  use vs3dt_vor, only: nface, fa, fb, fw, da, db
  implicit none
  private
  public :: surf_init, surf_faces, surf_store, surf_out, surf_period, surf_advance, qof, qox, qoy, lof, rof, lox, rox, loy, roy
  real(dp), allocatable :: qof(:), lof(:), rof(:)                                 ! Voronoi grid: overland flow of face m
  real(dp), allocatable, dimension(:,:) :: qox, qoy, lox, rox, loy, roy           ! rectangular grid: W and S faces
  integer, allocatable :: kf(:), kx(:,:), ky(:,:)                                 ! culvert in a face, 0 = none
contains
  subroutine surf_init()
    real(dp), allocatable :: t(:,:,:)
    integer :: i, j, m, found
    integer, allocatable :: id(:,:)
    real(dp) :: x(1)
    allocate(zs(0:nxu,jl:ju)); allocate(t(0:nz+1,0:nxu,jl:ju), source=0.0_dp)
    do j = 1, ny; do i = 1, nx; t(1,i,j) = zbot(0,i,j); end do; end do
    call exch(t, nz, nx, ny); zs = t(1,:,:)
    call halo(rough); call halo(chw); call halo(chz); call halo(bank); call halo(hollow)
    if (vor) then; allocate(qof(nface), lof(nface), rof(nface), source=0.0_dp)
    else; allocate(qox(0:nx+1,0:ny+1), qoy(0:nx+1,0:ny+1), lox(0:nx+1,0:ny+1), rox(0:nx+1,0:ny+1), loy(0:nx+1,0:ny+1), &
                   roy(0:nx+1,0:ny+1), source=0.0_dp); end if
    if (nculv > 0) then                                    ! the face between the two columns of each culvert
      t = 0; do j = 1, ny; do i = 1, nx; t(1,i,j) = gi(i)+(j+j0-1.0_dp)*gnx; end do; end do
      call exch(t, nz, nx, ny); allocate(id(0:nxu,jl:ju)); id = nint(t(1,:,:)); found = 0
      if (vor) then
        allocate(kf(nface), source=0)
        do m = 1, nface; kf(m) = which(id(fa(m),1), id(fb(m),1), fa(m) <= nx); end do
      else
        allocate(kx(0:nx+1,0:ny+1), ky(0:nx+1,0:ny+1), source=0)
        do j = 1, ny+1; do i = 1, nx+1
          if (j <= ny) kx(i,j) = which(id(i-1,j), id(i,j), i <= nx)
          if (i <= nx) ky(i,j) = which(id(i,j-1), id(i,j), j <= ny)
        end do; end do
      end if
      x = found; call gsumv(x)
      if (nint(x(1)) /= nculv) call stop_all('culvert_file: a pair of columns are not neighbours, or two lines name the same pair')
    end if
  contains
    integer function which(a, b, mine)
      integer, intent(in) :: a, b
      logical, intent(in) :: mine
      integer :: c
      which = 0; if (a == 0 .or. b == 0) return
      do c = 1, nculv
        if (minval(culv(:,c)) == min(a,b) .and. maxval(culv(:,c)) == max(a,b)) then
          if (which == 0 .and. mine) found = found+1
          which = c
        end if
      end do
    end function
    subroutine halo(a)
      real(dp), intent(inout) :: a(0:,jl:)
      t = 0; t(1,1:nx,1:ny) = a(1:nx,1:ny); call exch(t, nz, nx, ny); a = t(1,:,:)
    end subroutine
  end subroutine

  !> Flow of one strip of water of width w: conveyance times the root of the slope of the water surface
  pure subroutine strip(w, rn, hf, s, sl, newt, q, qh, qs)
    real(dp), intent(in) :: w, rn, hf, s, sl
    logical, intent(in) :: newt
    real(dp), intent(inout) :: q, qh, qs                   ! flow, d/d(depth), d/d(slope)
    real(dp) :: g, r
    if (hf <= 0 .or. w <= 0) return
    g = manc*w/rn*hf**(5.0_dp/3); r = (s*s+sl*sl)**(-0.25_dp)
    q = q+g*s*r
    if (newt) then; qh = qh+5.0_dp/3*g/hf*s*r; qs = qs+g*r*(1-0.5_dp*s*s/(s*s+sl*sl)); else; qs = qs+g*r; end if
  end subroutine

  !> Cross-section of the water in a channel, a trapezoid with bed width b, side slope z (horizontal to 1 vertical) and banks of height d, at
  !! depth y: area a, wetted perimeter p and their derivatives, and the width t of the water. No wider than wmax; above the banks, or above the
  !! depth where it reaches wmax, the sides of the water are vertical and without friction.
  pure subroutine section(b, z, d, wmax, y, a, p, t, dp_)
    real(dp), intent(in) :: b, z, d, wmax, y
    real(dp), intent(out) :: a, p, t, dp_
    real(dp) :: bb, ys, r
    bb = min(b, wmax); ys = min(y, d); if (z > 0) ys = min(ys, (wmax-bb)/(2*z))
    r = 2*sqrt(1+z*z); t = bb+2*z*ys; a = (bb+z*ys)*ys+t*(y-ys); p = bb+r*ys; dp_ = merge(r, 0.0_dp, ys >= y)
  end subroutine

  !> Flow in a channel, by Manning's formula with the hydraulic radius of the trapezoid. ck, dk = conveyance and its derivative over it
  pure subroutine trough(b, z, d, wmax, rn, hf, s, sl, newt, q, qh, qs, ck, dk)
    real(dp), intent(in) :: b, z, d, wmax, rn, hf, s, sl
    logical, intent(in) :: newt
    real(dp), intent(inout) :: q, qh, qs
    real(dp), intent(out) :: ck, dk
    real(dp) :: a, p, t, dp_, r
    ck = 0; dk = 0; if (hf <= 0 .or. wmax <= 0 .or. b <= 0) return
    if (.not. trapez) then
      call strip(min(b, wmax), rn, hf, s, sl, newt, q, qh, qs); ck = manc*min(b, wmax)/rn*hf**(5.0_dp/3); dk = 5.0_dp/3/hf; return
    end if
    call section(b, z, d, wmax, hf, a, p, t, dp_)
    ck = manc/rn*a*(a/p)**(2.0_dp/3); dk = 5.0_dp/3*t/a-2.0_dp/3*dp_/p; r = (s*s+sl*sl)**(-0.25_dp)
    q = q+ck*s*r
    if (newt) then; qh = qh+ck*dk*s*r; qs = qs+ck*r*(1-0.5_dp*s*s/(s*s+sl*sl)); else; qs = qs+ck*r; end if
  end subroutine

  !> A culvert in line with a strip of channel. Both lose head: conveyance K of the channel, and C = c*A*sqrt(2 g L) of the opening, with
  !! flow = sqrt(slope)/sqrt(1/K**2+1/C**2). The water fills the opening up to its height.
  pure subroutine throat(k, hf, dist, ck, dk, newt, q, qh, qs)
    integer, intent(in) :: k
    real(dp), intent(in) :: hf, dist, ck, dk
    logical, intent(in) :: newt
    real(dp), intent(inout) :: q, qh, qs
    real(dp) :: cc, f
    if (hf <= 0 .or. ck <= 0) return
    cc = culvert(3,k)*culvert(1,k)*min(hf,culvert(2,k))*sqrt(culvg*dist); f = 1/sqrt(1+(ck/cc)**2)
    if (newt) then                                         ! d ln f / d hf = -(1-f**2)*(d ln K / d hf - [1/hf while the opening is not full])
      qh = f*(qh-q*(1-f*f)*(dk-merge(1/hf, 0.0_dp, hf < culvert(2,k))))
    end if
    q = f*q; qs = f*qs
  end subroutine

  !> Flow over the land surface from column a to column b, and its derivatives with respect to the two pressure heads
  pure subroutine over(ha, hb, za, zb, na, nb_, ca, cb, ya, yb, ka, kb, sa, sb, w, dist, newt, k, q, l, r)
    integer, intent(in) :: k                               ! culvert, 0 = none
    real(dp), intent(in) :: ha, hb, za, zb, na, nb_, ca, cb, ya, yb, ka, kb, sa, sb, w, dist   ! c, y, k = bed width, side slope and bank height
    logical, intent(in) :: newt
    real(dp), intent(out) :: q, l, r
    real(dp) :: d1, d2, s, hf, qh, qs, sill, rn, wm, hu, side, z, d, ck, dk
    logical :: up, ch
    q = 0; l = 0; r = 0
    d1 = max(ha,0.0_dp); d2 = max(hb,0.0_dp)
    if (d1 <= 0 .and. d2 <= 0) return
    ch = ca > 0 .and. cb > 0
    if (kinwave) then; s = (za-zb)/dist; else; s = ((za+d1)-(zb+d2))/dist; end if
    up = s > 0; if (s == 0) return
    qh = 0; qs = 0
    if (up) then; hu = za+d1; else; hu = zb+d2; end if
    sill = max(za, zb)
    if (.not. ch) then                                     ! water leaves a channel only above its banks
      if (up .and. ca > 0) sill = max(sill, za+ka)
      if (.not. up .and. cb > 0) sill = max(sill, zb+kb)
    end if
    if (kinwave) then; hf = merge(d1, d2, up)-(sill-max(za,zb)); else; hf = hu-sill; end if
    rn = merge(na, nb_, up)
    if (ch) then
      z = 0.5_dp*(ya+yb); d = 0.5_dp*(ka+kb); call trough(0.5_dp*(ca+cb), z, d, w, chn, hf, s, smin, newt, q, qh, qs, ck, dk)
      wm = min(w, 0.5_dp*(ca+cb)+2*z*d)
      side = d; if (k > 0) then; call throat(k, hf, dist, ck, dk, newt, q, qh, qs); side = max(d, culvert(4,k)); end if   ! a road blocks the flood plain up to its height
      call strip(w-wm, rn, hf-side-merge(sa,sb,up), s, smin, newt, q, qh, qs)
    else
      call strip(w, rn, hf-merge(sa,sb,up), s, smin, newt, q, qh, qs)
    end if
    if (kinwave) qs = 0
    if (up) then
      if (ha > 0) l = qh+qs/dist
      if (hb > 0) r = -qs/dist
    else
      if (ha > 0) l = qs/dist
      if (hb > 0) r = qh-qs/dist
    end if
  end subroutine

  pure integer function pickk(a, m)
    integer, allocatable, intent(in) :: a(:)
    integer, intent(in) :: m
    pickk = 0; if (allocated(a)) pickk = a(m)
  end function
  pure integer function pick2(a, i, j)
    integer, allocatable, intent(in) :: a(:,:)
    integer, intent(in) :: i, j
    pick2 = 0; if (allocated(a)) pick2 = a(i,j)
  end function

  subroutine surf_faces(newt)
    logical, intent(in) :: newt
    integer :: i, j, m
    if (vor) then
      !$omp parallel do private(i,j) if (nface > 5000)
      do m = 1, nface
        i = fa(m); j = fb(m); qof(m) = 0; lof(m) = 0; rof(m) = 0
        if (.not. (act(1,i,1) .and. act(1,j,1)) .or. (fixd(1,i,1) .and. fixd(1,j,1))) cycle
        call over(h(1,i,1), h(1,j,1), zs(i,1), zs(j,1), rough(i,1), rough(j,1), chw(i,1), chw(j,1), chz(i,1), chz(j,1), bank(i,1), bank(j,1), hollow(i,1), hollow(j,1), &
                  fw(m), da(m)+db(m), newt, pickk(kf, m), qof(m), lof(m), rof(m))
      end do
      return
    end if
    !$omp parallel do private(i) if (nx*ny > 5000)
    do j = 1, ny+1; do i = 1, nx+1
      qox(i,j) = 0; lox(i,j) = 0; rox(i,j) = 0; qoy(i,j) = 0; loy(i,j) = 0; roy(i,j) = 0
      if (j <= ny) then
        if (act(1,i-1,j) .and. act(1,i,j) .and. .not. (fixd(1,i-1,j) .and. fixd(1,i,j))) &
          call over(h(1,i-1,j), h(1,i,j), zs(i-1,j), zs(i,j), rough(i-1,j), rough(i,j), chw(i-1,j), chw(i,j), chz(i-1,j), chz(i,j), bank(i-1,j), bank(i,j), hollow(i-1,j), &
                    hollow(i,j), dy(j), 0.5_dp*(dx(i-1)+dx(i)), newt, pick2(kx, i, j), qox(i,j), lox(i,j), rox(i,j))
      end if
      if (i <= nx) then
        if (act(1,i,j-1) .and. act(1,i,j) .and. .not. (fixd(1,i,j-1) .and. fixd(1,i,j))) &
          call over(h(1,i,j-1), h(1,i,j), zs(i,j-1), zs(i,j), rough(i,j-1), rough(i,j), chw(i,j-1), chw(i,j), chz(i,j-1), chz(i,j), bank(i,j-1), bank(i,j), hollow(i,j-1), &
                    hollow(i,j), dx(i), 0.5_dp*(dy(j-1)+dy(j)), newt, pick2(ky, i, j), qoy(i,j), loy(i,j), roy(i,j))
      end if
    end do; end do
  end subroutine

  !> Volume of water on the surface of a column with pressure head p in its top cell, and its derivative
  pure subroutine surf_store(p, i, j, v, dv)
    real(dp), intent(in) :: p
    integer, intent(in) :: i, j
    real(dp), intent(out) :: v, dv
    real(dp) :: ac, a, x, t, y
    v = 0; dv = 0; if (p <= 0) return
    if (trapez .and. chw(i,j) > 0) then                    ! the channel is as long as the column is wide
      ac = sqrt(az(i,j)); call section(chw(i,j), chz(i,j), bank(i,j), ac, p, a, x, t, y); v = ac*a; dv = ac*t; ac = dv
    else
      ac = az(i,j); if (chw(i,j) > 0) ac = min(ac, chw(i,j)*sqrt(az(i,j)))
      v = ac*p; dv = ac
    end if
    if (p > bank(i,j) .and. ac < az(i,j)) then; v = v+(az(i,j)-ac)*(p-bank(i,j)); dv = az(i,j); end if
  end subroutine

  !> Flow out of the model over the surface: uniform flow at the slope outlet_slope
  pure subroutine surf_out(p, i, j, newt, q, dq)
    real(dp), intent(in) :: p
    integer, intent(in) :: i, j
    logical, intent(in) :: newt
    real(dp), intent(out) :: q, dq
    real(dp) :: x, wm, ck, dk
    q = 0; dq = 0; if (outw(i,j) <= 0 .or. p <= 0) return
    x = 0
    if (chw(i,j) > 0) then
      wm = min(outw(i,j), chw(i,j)+2*chz(i,j)*bank(i,j))
      call trough(chw(i,j), chz(i,j), bank(i,j), outw(i,j), chn, p, outslope, 0.0_dp, .true., q, dq, x, ck, dk)
      call strip(outw(i,j)-wm, rough(i,j), p-bank(i,j)-hollow(i,j), outslope, 0.0_dp, .true., q, dq, x)
    else
      call strip(outw(i,j), rough(i,j), p-hollow(i,j), outslope, 0.0_dp, .true., q, dq, x)
    end if
    if (.not. newt) dq = q/p
  end subroutine

  !> Limits for one iteration, since water on the surface and water in the pores have very different storage: a dry cell that becomes wet
  !! stops at a shallow depth, a wet cell that falls dry stops at zero, and both suction and depth grow at most threefold.
  pure real(dp) function surf_advance(h0, x)
    real(dp), intent(in) :: h0, x
    surf_advance = x
    if (h0 <= 0) then
      if (x > hclose) surf_advance = min(x, max(hclose, 0.05_dp*hunit))
      if (x < h0) surf_advance = max(x, 3*min(h0, -0.5_dp*hunit))
    else
      if (x < 0) surf_advance = -hclose
      if (x > h0) surf_advance = min(x, 3*h0+hunit)
    end if
  end function

  !> Snow and canopy over one period of length t: rates that stay the same during the period.
  subroutine surf_period(t)
    real(dp), intent(in) :: t
    integer :: i, j
    real(dp) :: p, f, tc, melt, s, keep, ev, ep
    rain = 0; qpr = 0; ecan = 0; dsnow = 0; dcan = 0; fsnow = 0; qmelt = 0
    if (.not. surf_on .or. t <= 0) return
    if (ncover > 0) then                                   ! cover that a harvest or a crop changes: the mean factor over the period
      petf = petf0; pevf = pevf0
      do i = 1, ncover
        f = max(0.0_dp, min(time+t,covr(2,i))-max(time,covr(1,i)))/t; if (f <= 0) cycle
        associate (ii => covc(1,i), jj => covc(2,i))
        petf(ii,jj) = petf(ii,jj)+f*(covr(3,i)-1)*petf0(ii,jj); pevf(ii,jj) = pevf(ii,jj)+f*(covr(4,i)-1)*pevf0(ii,jj)
        end associate
      end do
    end if
    if (allocated(supc)) then                              ! irrigation, discharges and withdrawals: the mean over the period
      qirr = 0; qdis = 0; rwd = 0
      do i = 1, nsup
        f = (min(time+t,supr(2,i))-max(time,supr(1,i)))/t; if (f <= 0) cycle
        associate (k => supc(1,i), ii => supc(2,i), jj => supc(3,i))
        select case (supc(4,i))
        case (1); qirr(ii,jj) = qirr(ii,jj)+f*supr(3,i)
        case (2); qdis(ii,jj) = qdis(ii,jj)+f*supr(3,i)
        case (3); rwd(k,ii,jj) = rwd(k,ii,jj)+f*supr(3,i)
        end select
        end associate
      end do
      qpr = qirr+qdis
    end if
    if (pnow < 0) return
    ep = 0; if (etsim) ep = merge(ppet, pet(1), ppet >= 0)
    do j = 1, ny; do i = 1, nx
      if (.not. act(1,i,j)) cycle
      p = pnow*t*pfac(i,j); f = 0; melt = 0
      if (tnow > -900) then                                ! degree-day method
        tc = tnow+toff(i,j)
        if (t_rain > t_snow) then; f = min(1.0_dp, max(0.0_dp, (t_rain-tc)/(t_rain-t_snow))); else; f = merge(1.0_dp, 0.0_dp, tc <= t_snow); end if
        melt = min(snow(i,j)+f*p, melt_factor*max(tc-t_melt,0.0_dp)*t)
      end if
      s = can(i,j)+(1-f)*p; keep = 0; if (canopy_on) keep = min(s, cancap(i,j)*cannow)
      ev = min(keep, ep*petf(i,j)*t)                       ! wet leaves evaporate first; the rest of the demand is for the roots
      rain(i,j) = p/t*az(i,j); fsnow(i,j) = f*p/t*az(i,j); qmelt(i,j) = melt/t*az(i,j)
      qpr(i,j) = qpr(i,j)+(s-keep+melt)/t*az(i,j); ecan(i,j) = ev/t*az(i,j)
      dcan(i,j) = (keep-ev-can(i,j))/t*az(i,j); dsnow(i,j) = (f*p-melt)/t*az(i,j)
    end do; end do
  end subroutine
end module
