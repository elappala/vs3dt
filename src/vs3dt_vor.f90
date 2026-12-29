!> Voronoi grids: columns with polygon outlines and layers that may follow the land surface.
!! Every process reads the whole plan-view mesh (small compared with the 3-D arrays) and works out the same
!! partition, colouring and multigrid hierarchy from it; only its own part is kept for the calculations.
module vs3dt_vor
  use vs3dt_par
  implicit none
  private
  public :: vor_read, vor_setup, llev, hier, nhier
  ! --- plan-view mesh, whole grid
  integer, public :: nvert=0, nface=0                      ! nface = faces of this process
  real(dp), public, allocatable :: vx(:), vy(:)            ! vertices
  integer, public, allocatable :: cvp(:), cvi(:)           ! vertices of cell i: cvi(cvp(i):cvp(i+1)-1)
  real(dp), public, allocatable :: cpx(:), cpy(:), ccx(:), ccy(:), car(:)   ! cell point, centroid, area
  real(dp), public :: worst=0, wmin=0                      ! largest angle between a face normal and the line of centres; smallest face
  ! --- faces of this process: water moves from column fa to column fb when the flow is positive
  integer, public, allocatable :: fa(:), fb(:)
  real(dp), public, allocatable :: fw(:), da(:), db(:), fnx(:), fny(:), fmx(:), fmy(:)   ! width, distances, normal, midpoint
  integer, public, allocatable :: fc(:), fs(:)             ! face of a row entry; +1 when its flow enters the row's column
  !> One level of the column graph: rows are the columns of this process, ghosts follow from n+1 to nu
  type llev
    integer :: n=0, nu=0, nc=0
    integer, allocatable :: ia(:), ja(:), rp(:)            ! neighbours, and the position of the reverse entry (0 = other process)
    integer, allocatable :: cptr(:), clist(:)              ! columns by colour
    integer, allocatable :: ag(:), mp(:), ml(:), cp(:)     ! block of a column, members of a block, coarse entry of an entry
    real(dp) :: s=1                                        ! factor for the coarse couplings
    type(xlist) :: xl
  end type
  type gr                                                  ! graph of the whole grid
    integer :: n=0
    integer, allocatable :: ia(:), ja(:), own(:), ord(:), off(:), loc(:), id(:)
    real(dp), allocatable :: w(:)
  end type
  integer, parameter :: mxl=30
  type(llev), allocatable :: hier(:)
  integer :: nhier=0
  integer, allocatable :: ga(:), gb(:)                     ! faces of the whole grid
  real(dp), allocatable :: g5(:,:)
contains
  subroutine vor_read(file, n)
    character(*), intent(in) :: file
    integer, intent(out) :: n
    integer :: u, ios, m, i, k, nv, tot
    character(4000) :: l
    integer, allocatable :: t(:), tmp(:)
    open(newunit=u, file=file, status='old', action='read', iostat=ios)
    if (ios /= 0) call stop_all('cannot open voronoi_file '//trim(file))
    read(u,*,iostat=ios) n, nvert
    if (ios /= 0 .or. n < 1 .or. nvert < 3) call stop_all('the first line of voronoi_file must hold the numbers of cells and vertices')
    allocate(vx(nvert), vy(nvert), cvp(n+1), cvi(8*n), cpx(n), cpy(n))
    do m = 1, nvert
      read(u,*,iostat=ios) k, vx(m), vy(m)
      if (ios /= 0 .or. k /= m) call stop_all('voronoi_file: vertices must be numbered 1, 2, 3 ... with x and y')
    end do
    tot = 0; allocate(t(200))
    do i = 1, n
      read(u,'(a)',iostat=ios) l
      if (ios == 0) read(l,*,iostat=ios) k, cpx(i), cpy(i), nv
      if (ios == 0 .and. (nv < 3 .or. nv > 200)) ios = 1
      if (ios == 0) read(l,*,iostat=ios) k, cpx(i), cpy(i), nv, t(1:nv)
      if (ios /= 0 .or. k /= i) call stop_all('voronoi_file: cells must be numbered 1, 2, 3 ... with x, y, count and vertices')
      if (minval(t(1:nv)) < 1 .or. maxval(t(1:nv)) > nvert) call stop_all('voronoi_file: a cell uses a vertex that does not exist')
      if (tot+nv > size(cvi)) then; allocate(tmp(2*size(cvi)+nv)); tmp(1:tot) = cvi(1:tot); call move_alloc(tmp, cvi); end if
      cvp(i) = tot+1; cvi(tot+1:tot+nv) = t(1:nv); tot = tot+nv
    end do
    cvp(n+1) = tot+1; close(u)
    call geometry(n)
  end subroutine

  !> Areas, centroids and the faces between neighbours (edges that two cells share)
  subroutine geometry(n)
    integer, intent(in) :: n
    integer :: i, p, q, a, b, m, ne, c1, c2
    real(dp) :: s, x0, y0, cr, xa, ya, xb, yb, ex, ey, w, d1, d2, dd
    integer, allocatable :: e1(:), e2(:), ec(:), ix(:)
    real(dp), allocatable :: key(:)
    allocate(ccx(n), ccy(n), car(n))
    ne = cvp(n+1)-1; allocate(e1(ne), e2(ne), ec(ne), key(ne), ix(ne))
    do i = 1, n
      s = 0; ccx(i) = 0; ccy(i) = 0; x0 = cpx(i); y0 = cpy(i)
      do p = cvp(i), cvp(i+1)-1
        q = p+1; if (q == cvp(i+1)) q = cvp(i)
        a = cvi(p); b = cvi(q); xa = vx(a)-x0; ya = vy(a)-y0; xb = vx(b)-x0; yb = vy(b)-y0
        cr = xa*yb-xb*ya; s = s+cr; ccx(i) = ccx(i)+cr*(xa+xb); ccy(i) = ccy(i)+cr*(ya+yb)
        e1(p) = min(a,b); e2(p) = max(a,b); ec(p) = i; key(p) = real(e1(p),dp)*(nvert+1.0_dp)+e2(p)
      end do
      if (abs(s) <= 0) call stop_all('voronoi_file: a cell has no area')
      ccx(i) = x0+ccx(i)/(3*s); ccy(i) = y0+ccy(i)/(3*s); car(i) = 0.5_dp*abs(s)
    end do
    call order(key, ix)
    allocate(ga(ne/2+1), gb(ne/2+1), g5(7,ne/2+1)); m = 0; p = 1; wmin = huge(1.0_dp)
    do while (p < ne)
      if (key(ix(p)) /= key(ix(p+1))) then; p = p+1; cycle; end if
      if (p+2 <= ne) then
        if (key(ix(p+2)) == key(ix(p))) call stop_all('voronoi_file: more than two cells share an edge')
      end if
      c1 = min(ec(ix(p)),ec(ix(p+1))); c2 = max(ec(ix(p)),ec(ix(p+1))); a = e1(ix(p)); b = e2(ix(p)); p = p+2
      ex = vx(b)-vx(a); ey = vy(b)-vy(a); w = hypot(ex, ey)
      if (w <= 0) cycle
      ex = ex/w; ey = ey/w; xa = 0.5_dp*(vx(a)+vx(b)); ya = 0.5_dp*(vy(a)+vy(b))
      if ((cpx(c2)-cpx(c1))*ey-(cpy(c2)-cpy(c1))*ex < 0) then; ex = -ex; ey = -ey; end if     ! normal (ey,-ex) from c1 to c2
      d1 = (xa-cpx(c1))*ey-(ya-cpy(c1))*ex; d2 = (cpx(c2)-xa)*ey-(cpy(c2)-ya)*ex; dd = hypot(cpx(c2)-cpx(c1), cpy(c2)-cpy(c1))
      if (d1 <= 0 .or. d2 <= 0) call stop_all('voronoi_file: a cell point lies outside its cell, so the faces have no distance')
      if (w > 1.0e-3_dp*dd) worst = max(worst, acos(min(1.0_dp,(d1+d2)/dd))*57.29577951_dp)
      m = m+1; ga(m) = c1; gb(m) = c2; g5(:,m) = [w, d1, d2, ey, -ex, xa, ya]; wmin = min(wmin, w)
    end do
    nface = m
  end subroutine

  !> Index that sorts key; equal keys keep their order (bottom-up merge sort)
  subroutine order(key, ix)
    real(dp), intent(in) :: key(:)
    integer, intent(out) :: ix(:)
    integer, allocatable :: t(:)
    integer :: n, w, a, b, c, i, j, k
    n = size(key); allocate(t(n)); ix = [(i, i=1,n)]; w = 1
    do while (w < n)
      do a = 1, n, 2*w
        b = min(a+w, n+1); c = min(a+2*w, n+1); i = a; j = b
        do k = a, c-1
          if (i < b .and. (j >= c)) then; t(k) = ix(i); i = i+1
          else if (i >= b) then; t(k) = ix(j); j = j+1
          else if (key(ix(i)) <= key(ix(j))) then; t(k) = ix(i); i = i+1
          else; t(k) = ix(j); j = j+1; end if
        end do
      end do
      ix = t; w = 2*w
    end do
  end subroutine

  !> Divide the columns over the processes by repeated halving, and build all grid levels
  subroutine vor_setup(n)
    integer, intent(in) :: n
    type(gr) :: g, c
    integer, allocatable :: gf(:), ag(:), ids(:)
    integer :: i, m, p, q, nl
    logical :: more
    if (np > n) call stop_all('too many processes for this grid (each needs at least one column)')
    g%n = n; allocate(g%ia(n+1), g%own(n), g%off(0:np)); g%ia = 0
    do m = 1, nface; g%ia(ga(m)+1) = g%ia(ga(m)+1)+1; g%ia(gb(m)+1) = g%ia(gb(m)+1)+1; end do
    g%ia(1) = 1; do i = 1, n; g%ia(i+1) = g%ia(i+1)+g%ia(i); end do
    allocate(g%ja(2*nface), g%w(2*nface), gf(2*nface), ids(n)); ids = g%ia(1:n)
    do m = 1, nface
      p = ids(ga(m)); g%ja(p) = gb(m); gf(p) = m; ids(ga(m)) = p+1
      q = ids(gb(m)); g%ja(q) = ga(m); gf(q) = m; ids(gb(m)) = q+1
      g%w(p) = g5(1,m)/(g5(2,m)+g5(3,m)); g%w(q) = g%w(p)
    end do
    ids = [(i, i=1,n)]; call halve(ids, 0, np); call number(g)
    allocate(hier(mxl)); nhier = 1
    call localize(g, hier(1))
    call vor_global(g%ord, g%off, hier(1)%n, hier(1)%nu, hier(1)%xl)
    call local_faces(g, gf)
    do
      if (nhier == mxl) exit
      call blocks(g, ag, c); more = c%n < 0.8_dp*g%n .and. g%n > np
      if (.not. more) exit
      nl = nhier; nhier = nl+1
      call localize(c, hier(nl+1))
      hier(nl)%s = sqrt(real(c%n,dp)/g%n)
      call link(g, c, ag, hier(nl), hier(nl+1))
      g = c
    end do
    deallocate(ga, gb, g5)
  contains
    recursive subroutine halve(id, r0, nr)
      integer, intent(inout) :: id(:)
      integer, intent(in) :: r0, nr
      integer :: nh, m, ix(size(id))
      if (nr == 1) then; g%own(id) = r0; return; end if
      if (maxval(ccx(id))-minval(ccx(id)) >= maxval(ccy(id))-minval(ccy(id))) then; call order(ccx(id), ix)
      else; call order(ccy(id), ix); end if
      id = id(ix); nh = nr/2; m = int(size(id)*real(nh,dp)/nr+0.5_dp); m = max(nh, min(size(id)-(nr-nh), m))
      call halve(id(:m), r0, nh); call halve(id(m+1:), r0+nh, nr-nh)
    end subroutine
  end subroutine

  !> Order the columns of every process outwards from its western end (Cuthill-McKee), so that neighbours lie close in memory
  subroutine number(g)
    type(gr), intent(inout) :: g
    integer :: r, q, h, i, j, p, s
    integer, allocatable :: ix(:)
    allocate(g%ord(g%n), g%loc(g%n), ix(g%n)); g%loc = 0; call order(ccx, ix); q = 0; g%off(0) = 0
    do r = 0, np-1
      do s = 1, g%n
        i = ix(s); if (g%own(i) /= r .or. g%loc(i) /= 0) cycle
        q = q+1; g%ord(q) = i; g%loc(i) = q-g%off(r); h = q
        do while (h <= q)
          i = g%ord(h); h = h+1
          do p = g%ia(i), g%ia(i+1)-1
            j = g%ja(p); if (g%own(j) /= r .or. g%loc(j) /= 0) cycle
            q = q+1; g%ord(q) = j; g%loc(j) = q-g%off(r)
          end do
        end do
      end do
      g%off(r+1) = q
    end do
  end subroutine

  !> This process's part of a level: neighbours, ghost columns, exchange lists and colours
  subroutine localize(g, l)
    type(gr), intent(inout) :: g
    type(llev), intent(inout) :: l
    integer :: i, j, p, q, r, m, n0, ng, ns, c, nc
    integer, allocatable :: g2l(:), col(:), gs(:), sl(:)
    logical, allocatable :: need(:)
    logical :: used(0:400)
    n0 = g%off(me); l%n = g%off(me+1)-n0
    allocate(g2l(g%n), need(g%n)); g2l = 0; need = .false.
    do q = 1, l%n; g2l(g%ord(n0+q)) = q; end do
    allocate(l%ia(l%n+1)); l%ia(1) = 1
    do q = 1, l%n
      i = g%ord(n0+q); l%ia(q+1) = l%ia(q)+g%ia(i+1)-g%ia(i)
      do p = g%ia(i), g%ia(i+1)-1; if (g%own(g%ja(p)) /= me) need(g%ja(p)) = .true.; end do
    end do
    ! ghosts by process, in the order of the process that owns them; what it needs from here follows from the same rule
    allocate(gs(g%n), sl(l%n*8+8*np)); ng = 0; ns = 0; m = 0
    allocate(l%xl%rk(np), l%xl%sp(np+1), l%xl%rp(np+1)); l%xl%sp(1) = 1; l%xl%rp(1) = l%n+1
    do r = 0, np-1
      if (r == me) cycle
      p = ng
      do q = g%off(r)+1, g%off(r+1)
        i = g%ord(q); if (need(i)) then; ng = ng+1; g2l(i) = l%n+ng; end if
      end do
      if (ng == p) cycle
      m = m+1; l%xl%rk(m) = r; l%xl%rp(m+1) = l%n+ng+1
      do q = 1, l%n
        i = g%ord(n0+q)
        if (any(g%own(g%ja(g%ia(i):g%ia(i+1)-1)) == r)) then
          ns = ns+1; if (ns > size(sl)) sl = [sl, sl]
          sl(ns) = q
        end if
      end do
      l%xl%sp(m+1) = ns+1
    end do
    l%xl%nn = m; l%xl%si = sl(1:ns); l%nu = l%n+max(1,ng); l%xl%nu = l%nu
    allocate(l%ja(l%ia(l%n+1)-1), l%rp(l%ia(l%n+1)-1)); l%rp = 0
    do q = 1, l%n
      i = g%ord(n0+q); l%ja(l%ia(q):l%ia(q+1)-1) = g2l(g%ja(g%ia(i):g%ia(i+1)-1))
    end do
    do q = 1, l%n                                          ! reverse entries (two columns may share more than one face)
      do p = l%ia(q), l%ia(q+1)-1
        j = l%ja(p); if (j > l%n) cycle
        c = count(l%ja(l%ia(q):p) == j)
        do m = l%ia(j), l%ia(j+1)-1
          if (l%ja(m) == q) c = c-1
          if (c == 0) then; l%rp(p) = m; exit; end if
        end do
      end do
    end do
    allocate(col(g%n)); col = 0; nc = 0                    ! colours of the whole grid, so that processes agree
    do q = 1, g%n
      i = g%ord(q); used = .false.; used(col(g%ja(g%ia(i):g%ia(i+1)-1))) = .true.
      do c = 1, 400; if (.not. used(c)) exit; end do
      col(i) = c; nc = max(nc, c)
    end do
    l%nc = nc; allocate(l%cptr(nc+1), l%clist(l%n)); m = 0; l%cptr(1) = 1
    do c = 1, nc
      do q = 1, l%n; if (col(g%ord(n0+q)) == c) then; m = m+1; l%clist(m) = q; end if; end do
      l%cptr(c+1) = m+1
    end do
  end subroutine

  subroutine local_faces(g, gf)                            ! faces that touch a column of this process
    type(gr), intent(in) :: g
    integer, intent(in) :: gf(:)
    integer :: q, i, p, pp, m, nf
    integer, allocatable :: f2l(:), gl(:)
    associate (l => hier(1))
      allocate(f2l(nface), fc(size(l%ja)), fs(size(l%ja)), gl(nface)); f2l = 0; nf = 0
      do q = 1, l%n
        i = g%ord(g%off(me)+q)
        do p = g%ia(i), g%ia(i+1)-1
          if (f2l(gf(p)) == 0) then; nf = nf+1; f2l(gf(p)) = nf; gl(nf) = gf(p); end if
        end do
      end do
      allocate(fa(nf), fb(nf), fw(nf), da(nf), db(nf), fnx(nf), fny(nf), fmx(nf), fmy(nf))
      do q = 1, l%n
        i = g%ord(g%off(me)+q); pp = l%ia(q)
        do p = g%ia(i), g%ia(i+1)-1
          m = f2l(gf(p)); fc(pp) = m
          if (ga(gf(p)) == i) then; fs(pp) = -1; fa(m) = q; fb(m) = l%ja(pp); else; fs(pp) = 1; fb(m) = q; fa(m) = l%ja(pp); end if
          pp = pp+1
        end do
      end do
      do m = 1, nf
        fw(m) = g5(1,gl(m)); da(m) = g5(2,gl(m)); db(m) = g5(3,gl(m)); fnx(m) = g5(4,gl(m)); fny(m) = g5(5,gl(m))
        fmx(m) = g5(6,gl(m)); fmy(m) = g5(7,gl(m))
      end do
    end associate
    nface = nf
  end subroutine

  !> Join each column with up to three strongly connected neighbours of the same process; c is the graph of the blocks
  subroutine blocks(g, ag, c)
    type(gr), intent(in) :: g
    integer, allocatable, intent(out) :: ag(:)
    type(gr), intent(out) :: c
    integer :: q, i, j, p, r, nc, sz, mm(4), nk, ck(400), m, b, e, a
    real(dp) :: wk(400), wm, best
    integer, allocatable :: mark(:), mp(:), ml(:), ja(:)
    real(dp), allocatable :: w(:)
    allocate(ag(g%n), c%own(g%n), c%off(0:np)); ag = 0; nc = 0; r = 0; c%off(0) = 0
    do q = 1, g%n
      i = g%ord(q); do while (g%own(i) > r); r = r+1; c%off(r) = nc; end do
      if (ag(i) /= 0) cycle
      nc = nc+1; ag(i) = nc; c%own(nc) = r; sz = 1; mm(1) = i; wm = 0
      if (g%ia(i+1) > g%ia(i)) wm = maxval(g%w(g%ia(i):g%ia(i+1)-1))
      do while (sz < 4)
        nk = 0
        do m = 1, sz
          do p = g%ia(mm(m)), g%ia(mm(m)+1)-1
            j = g%ja(p); if (g%own(j) /= r .or. ag(j) /= 0) cycle
            do b = 1, nk; if (ck(b) == j) exit; end do
            if (b > nk) then; if (nk == 400) cycle; nk = nk+1; ck(nk) = j; wk(nk) = 0; end if
            wk(b) = wk(b)+g%w(p)
          end do
        end do
        if (nk == 0) exit
        b = maxloc(wk(1:nk), 1); if (wk(b) < 0.1_dp*wm) exit
        sz = sz+1; mm(sz) = ck(b); ag(ck(b)) = nc
      end do
      if (sz == 1) then                                    ! a column left alone joins the block it is best connected with
        best = 0; e = 0
        do p = g%ia(i), g%ia(i+1)-1
          j = g%ja(p); if (g%own(j) /= r .or. ag(j) == 0 .or. ag(j) == nc) cycle
          if (g%w(p) > best) then; best = g%w(p); e = ag(j); end if
        end do
        if (e > 0) then; ag(i) = e; nc = nc-1; end if
      end if
    end do
    do while (r < np); r = r+1; c%off(r) = nc; end do
    c%n = nc; c%own = c%own(1:nc); c%ord = [(i, i=1,nc)]; allocate(c%loc(nc))
    do i = 1, nc; c%loc(i) = i-c%off(c%own(i)); end do
    allocate(mp(nc+1), ml(g%n)); mp = 0
    do i = 1, g%n; mp(ag(i)+1) = mp(ag(i)+1)+1; end do
    mp(1) = 1; do i = 1, nc; mp(i+1) = mp(i+1)+mp(i); end do
    mark = mp(1:nc); do i = 1, g%n; ml(mark(ag(i))) = i; mark(ag(i)) = mark(ag(i))+1; end do
    mark = 0; allocate(c%ia(nc+1), ja(size(g%ja)), w(size(g%ja))); m = 0
    do a = 1, nc
      c%ia(a) = m+1
      do q = mp(a), mp(a+1)-1
        do p = g%ia(ml(q)), g%ia(ml(q)+1)-1
          b = ag(g%ja(p)); if (b == a) cycle
          if (mark(b) < c%ia(a)) then; m = m+1; mark(b) = m; ja(m) = b; w(m) = 0; end if
          w(mark(b)) = w(mark(b))+g%w(p)
        end do
      end do
    end do
    c%ia(nc+1) = m+1; c%ja = ja(1:m); c%w = w(1:m)
  end subroutine

  subroutine link(g, c, ag, f, l)                          ! local tables between a level f and the next coarser level l
    type(gr), intent(in) :: g, c
    integer, intent(in) :: ag(:)
    type(llev), intent(inout) :: f
    type(llev), intent(in) :: l
    integer :: q, i, p, pp, a, b, m
    integer, allocatable :: nx(:)
    allocate(f%ag(f%n), f%mp(l%n+1), f%ml(f%n), f%cp(size(f%ja))); f%mp = 0; f%cp = 0
    do q = 1, f%n; f%ag(q) = c%loc(ag(g%ord(g%off(me)+q))); f%mp(f%ag(q)+1) = f%mp(f%ag(q)+1)+1; end do
    f%mp(1) = 1; do i = 1, l%n; f%mp(i+1) = f%mp(i+1)+f%mp(i); end do
    nx = f%mp(1:l%n); do q = 1, f%n; f%ml(nx(f%ag(q))) = q; nx(f%ag(q)) = nx(f%ag(q))+1; end do
    do q = 1, f%n
      i = g%ord(g%off(me)+q); a = ag(i); pp = f%ia(q)
      do p = g%ia(i), g%ia(i+1)-1
        b = ag(g%ja(p))
        if (b /= a) then                                   ! rows of l keep the order of the rows of c
          do m = c%ia(a), c%ia(a+1)-1; if (c%ja(m) == b) exit; end do
          f%cp(pp) = l%ia(f%ag(q))+m-c%ia(a)
        end if
        pp = pp+1
      end do
    end do
  end subroutine
end module
