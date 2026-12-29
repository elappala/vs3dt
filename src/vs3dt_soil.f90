!> Moisture retention and relative conductivity (VS2DT functions VSTHU*, VSHKU*, VSDTHU*).
!! The six relations of VS2DT 3.3 are kept; Gardner's exponential is added for the exact solutions.
module vs3dt_soil
  use vs3dt_data
  use vs3dt_par, only: stop_all
  implicit none
  private
  public :: soil, head_of_theta, rn_setup
  real(dp) :: rn(7:19,maxmat)
  logical :: rnok(maxmat)=.false.
  real(dp), parameter :: xlin = 2.0e-3_dp                  ! alpha*suction below which kr is a chord (n < 2)
contains
  !> theta, specific moisture capacity, kr and dkr/dh at pressure head p for cell (k,i,j)
  subroutine soil(p, k, i, j, t, cp, r, dr)
    real(dp), intent(in) :: p
    integer, intent(in) :: k, i, j
    real(dp), intent(out) :: t, cp, r, dr
    real(dp) :: ts, tr, a, n, m, x, u, w, wm, xn, aa, s, l, x2, s0, dd, b, d
    integer :: id
    ts = por(k,i,j); tr = thr(k,i,j)
    t = ts; cp = 0; r = 1; dr = 0
    select case (ifun)
    case (1)                                               ! van Genuchten (1980) - Mualem
      if (p >= -air_entry .or. p >= 0) return
      a = alp(k,i,j); n = vgn(k,i,j); m = 1-1/n
      x = -a*p
      xn = x**(n-1); u = xn*x; w = 1+u; wm = w**(-m); aa = xn*wm; l = vg_l
      s0 = 1; dd = 1
      if (air_entry > 0) then                              ! small air-entry head (Vogel and others, 2001; Ippisch and others, 2006)
        s0 = (1+(a*air_entry)**n)**(-m); dd = (1-(1-s0**(1/m))**m)**2
      end if
      s = wm/s0
      t = tr+(ts-tr)*s
      cp = (ts-tr)*a*(n-1)*xn*wm/w/s0
      if (l == 0.5_dp) then; b = sqrt(s); else; b = s**l; end if
      d = max(0.0_dp, 1-aa)
      r = min(1.0_dp, b*d*d/dd)
      dr = a*(l*b*(n-1)*xn/w*d*d + 2*b*d*(n-1)*xn/x*wm/w)/dd
      if (n < 2 .and. x < xlin .and. air_entry <= 0) then  ! the slope is unbounded at p = 0 when n < 2: use a chord there
        xn = xlin**(n-1); u = xn*xlin; w = 1+u; wm = w**(-m); s = wm
        if (l == 0.5_dp) then; b = sqrt(s); else; b = s**l; end if
        x2 = b*max(0.0_dp, 1-xn*wm)**2
        r = 1-(1-x2)*x/xlin; dr = a*(1-x2)/xlin
      end if
    case (0)                                               ! Brooks and Corey: alp = bubbling pressure (negative), vgn = lambda
      if (p >= alp(k,i,j)) return
      x = alp(k,i,j)/p; n = vgn(k,i,j)
      s = x**n
      t = tr+(ts-tr)*s; cp = -(ts-tr)*n*s/p
      r = x**(2+3*n); dr = -(2+3*n)*r/p
    case (2)                                               ! Haverkamp and others (1977): alp=A', vgn=B', p5=alpha, p6=beta
      if (p >= 0) return
      id = mat(k,i,j)
      x = p/mp5(id); n = mp6(id); u = x**n
      t = tr+(ts-tr)/(1+u); cp = -(ts-tr)*n*u/(p*(1+u)**2)
      x = p/alp(k,i,j); n = vgn(k,i,j); u = x**n
      r = 1/(1+u); dr = -n*u/(p*(1+u)**2)
    case (3); call table(p, mat(k,i,j), t, cp, r, dr)
    case (4)                                               ! Rossi and Nimmo (1994): alp=psi0, mp5=psiD, vgn=lambda
      id = mat(k,i,j)
      if (p >= 0) return
      t = rnt(p,id); r = rnk(t,id)
      d = 1.0e-5_dp*max(1.0e-3_dp,-p)
      cp = (rnt(min(0.0_dp,p+d),id)-rnt(p-d,id))/(min(0.0_dp,p+d)-(p-d))
      dr = (rnk(rnt(min(0.0_dp,p+d),id),id)-rnk(rnt(p-d,id),id))/(min(0.0_dp,p+d)-(p-d))
    case (5)                                               ! Gardner (1958) exponential
      if (p >= 0) return
      s = exp(alp(k,i,j)*p)
      t = tr+(ts-tr)*s; cp = (ts-tr)*alp(k,i,j)*s; r = s; dr = alp(k,i,j)*s
    end select
  end subroutine

  subroutine table(p, id, t, cp, r, dr)                    ! linear interpolation, heads in descending order
    real(dp), intent(in) :: p
    integer, intent(in) :: id
    real(dp), intent(out) :: t, cp, r, dr
    integer :: a, b, m
    real(dp) :: f
    a = 1; b = ntab(id); cp = 0; dr = 0
    if (p >= tabh(1,id)) then; t = tabt(1,id); r = tabk(1,id); return; end if
    if (p <= tabh(b,id)) then; t = tabt(b,id); r = tabk(b,id); return; end if
    do while (b-a > 1)
      m = (a+b)/2
      if (p <= tabh(m,id)) then; a = m; else; b = m; end if
    end do
    f = 1/(tabh(b,id)-tabh(a,id))
    cp = (tabt(b,id)-tabt(a,id))*f; dr = (tabk(b,id)-tabk(a,id))*f
    t = tabt(a,id)+cp*(p-tabh(a,id)); r = tabk(a,id)+dr*(p-tabh(a,id))
  end subroutine

  subroutine rn_setup(j)                                   ! constants of VSREAD for the Rossi-Nimmo junction model
    integer, intent(in) :: j
    real(dp) :: l, p0, pd, ts
    l = mvgn(j); p0 = malp(j); pd = mp5(j); ts = mpor(j)
    rn(7,j) = p0*(2/(2+l))**(-1/l)
    rn(8,j) = 0.5_dp*l*(2/(2+l))**((2+l)/l)
    rn(9,j) = l*exp(1.0_dp)*(p0/pd)**l
    rn(10,j) = pd*exp(-1/l)
    rnok(j) = .true.
    rn(11,j) = rnt(-rn(7,j),j); rn(12,j) = rnt(-rn(10,j),j)
    rn(14,j) = (l+1)/l
    rn(15,j) = (rn(12,j)/ts)**rn(14,j)
    rn(16,j) = 2*sqrt(rn(8,j))/p0
    rn(17,j) = sqrt(1-rn(11,j)/ts)
    rn(18,j) = rn(9,j)*(exp(rn(12,j)/(rn(9,j)*ts))-1)/pd
    rn(19,j) = rn(18,j)+((rn(11,j)/ts)**rn(14,j)-rn(15,j))/(p0*rn(14,j))
    rn(13,j) = (rn(19,j)+rn(16,j)*rn(17,j))**2
  end subroutine

  real(dp) function rnt(p, j)
    real(dp), intent(in) :: p
    integer, intent(in) :: j
    real(dp) :: q
    q = -p
    if (q <= 0) then; rnt = mpor(j)
    else if (q <= rn(7,j)) then; rnt = mpor(j)*(1-rn(8,j)*(q/malp(j))**2)
    else if (q <= rn(10,j)) then; rnt = mpor(j)*(malp(j)/q)**mvgn(j)
    else if (q <= mp5(j)) then; rnt = mpor(j)*rn(9,j)*log(mp5(j)/q)
    else; rnt = 0                                          ! VS2DT 3.3 returns porosity here (misspelled variable vsthuout)
    end if
  end function

  real(dp) function rnk(t, j)
    real(dp), intent(in) :: t
    integer, intent(in) :: j
    real(dp) :: r, x
    rnk = 1; if (t >= mpor(j)) return
    r = t/mpor(j)
    if (t < rn(12,j)) then; x = rn(9,j)*(exp(r/rn(9,j))-1)/mp5(j)
    else if (t <= rn(11,j)) then; x = rn(18,j)+(r**rn(14,j)-rn(15,j))/(malp(j)*rn(14,j))
    else; x = rn(19,j)+rn(16,j)*(rn(17,j)-sqrt(1-r))
    end if
    rnk = sqrt(r)*x*x/rn(13,j)
  end function

  !> Pressure head for a moisture content (VSTHNV*), by bisection on the retention curve.
  real(dp) function head_of_theta(t0, k, i, j) result(p)
    real(dp), intent(in) :: t0
    integer, intent(in) :: k, i, j
    real(dp) :: a, b, t, cp, r, dr
    integer :: it
    p = 0
    if (t0 >= por(k,i,j)) return
    if (t0 <= thr(k,i,j)) call stop_all('initial moisture content is not above the residual moisture content')
    b = 0; a = -1.0e-3_dp
    do it = 1, 60
      call soil(a,k,i,j,t,cp,r,dr); if (t < t0) exit
      a = a*4
    end do
    do it = 1, 200
      p = 0.5_dp*(a+b); call soil(p,k,i,j,t,cp,r,dr)
      if (t < t0) then; a = p; else; b = p; end if
      if (abs(b-a) < 1.0e-13_dp*abs(a)) exit
    end do
  end function
end module
