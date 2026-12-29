!> Grid, properties, state and options shared by the VS3DT modules.
!! Cell arrays are a(k,i,j): k = 1 is the top layer (VS2DT row 1), i runs along x, j along y.
!! All carry a one-cell border; the border is inactive or is the halo of a neighbour process.
module vs3dt_data
  use vs3dt_par, only: dp, nxu, jl, ju
  implicit none
  public
  character(*), parameter :: version = '1.7'
  integer, parameter :: maxd = 20000, maxmat = 1000, maxtab = 200
  ! boundary types
  integer, parameter :: bt_none=0, bt_head=1, bt_flux=2, bt_seep=3, bt_qvol=6
  ! budget terms
  integer, parameter :: nb=14, b_fix=1, b_flux=2, b_well=3, b_seep=4, b_drain=5, b_evap=6, b_tran=7, b_oth=8, b_rain=9, b_can=10, b_out=11, &
       b_irr=12, b_dis=13, b_wdr=14
  character(14), parameter :: bname(nb) = [character(14) :: 'fixed head','surface flux','wells','seepage faces', &
       'gravity drains','evaporation','transpiration','other','precipitation','canopy evap','stream outlet', &
       'irrigation','discharges','withdrawals']
  character(200) :: title='', base='vs3dt'
  character(8) :: lunit='m', tunit='d', munit='g'
  integer :: gnx=1, gny=1, nz=1, nx, ny
  logical :: radial=.false., transport=.false.
  real(dp) :: tmax=0, time=0, tilt_x=0, tilt_y=0
  ! --- geometry
  real(dp), allocatable :: gdx(:), gdy(:), gx(:), gy(:)            ! global spacings and centres
  real(dp), allocatable :: dx(:), dy(:), xc(:), yc(:)              ! local, with border
  real(dp), allocatable, dimension(:,:,:) :: dz, elev, zbot, vol   ! thickness, centre elevation, bottom, volume
  logical, allocatable :: act(:,:,:)
  real(dp), allocatable, dimension(:,:,:) :: cgx, cgy, cgz         ! saturated conductance through the W, S, top face
  real(dp), allocatable, dimension(:,:,:) :: ax, ay                ! area of the W and S faces
  real(dp), allocatable :: az(:,:)
  real(dp), allocatable :: yv(:)                                   ! Voronoi grid: y of the column points (x is in xc)
  real(dp), allocatable, dimension(:,:) :: cgf, af, qf             ! ... conductance, area and flow of face m, layer k: (k,m)
  real(dp), allocatable :: cgs(:,:,:)                              ! ... sum of the side conductances of a cell
  ! --- soil
  integer :: ifun=1                       ! 0 Brooks-Corey, 1 van Genuchten, 2 Haverkamp, 3 table, 4 Rossi-Nimmo, 5 Gardner
  real(dp) :: air_entry=0, vg_l=0.5_dp
  integer, allocatable :: mat(:,:,:)
  real(dp), allocatable, dimension(:,:,:) :: ks, kyr, kzr, ss, por, thr, alp, vgn
  real(dp) :: mkx(maxmat)=1, mky(maxmat)=1, mkz(maxmat)=1, mss(maxmat)=0, mpor(maxmat)=0.3_dp, mthr(maxmat)=0, &
              malp(maxmat)=1, mvgn(maxmat)=2, mp5(maxmat)=0, mp6(maxmat)=0
  real(dp) :: mal(maxmat)=0, math(maxmat)=0, matv(maxmat)=-1, mdm(maxmat)=0, mlam(maxmat)=0, mrho(maxmat)=0, &
              ms1(maxmat)=0, ms2(maxmat)=1, ms3(maxmat)=1
  integer :: ntab(maxmat)=0
  real(dp), allocatable :: tabh(:,:), tabt(:,:), tabk(:,:)
  ! --- state
  real(dp), allocatable, dimension(:,:,:) :: h, hold, th, thold, kr, cap, dkr
  real(dp), allocatable, dimension(:,:,:) :: qx, qy, qz            ! flow through the W, S, top face (+ to larger index)
  real(dp), allocatable, dimension(:,:,:) :: c, cold
  ! --- boundaries
  integer, allocatable :: bct(:,:,:), cbt(:,:,:)      ! cbt: 0 inflow conc, 1 fixed conc, 2 mass flux
  logical, allocatable :: fixd(:,:,:), isev(:,:,:), isdr(:,:,:)
  real(dp), allocatable, dimension(:,:,:) :: bcv, cbv, qsrc, dsrc, qfix, qsol, qev, qtr
  real(dp) :: pond=0
  ! --- evapotranspiration
  integer :: npv=0
  real(dp) :: etcyc=1, pev(500)=0, sres(500)=0, ha(500)=-1000, pet(500)=0, rtdep(500)=0, rtbot(500)=0, rttop(500)=0, hroot(500)=-150
  logical :: bcit=.false., etsim=.false., root_solute=.true.
  real(dp) :: ppev=-1, ppet=-1
  real(dp), allocatable :: rdxy(:,:), petf(:,:), pevf(:,:)     ! by column: rooting depth, factors on the transpiration and evaporation demand
  logical :: rootmap=.false.
  ! --- land surface: overland flow, snow and canopy
  logical :: surf_on=.false., overland=.false., kinwave=.false., canopy_on=.true.
  logical :: trapez=.false.                                ! channel_shape: a trapezoid, with friction on the banks too; if not, a wide rectangle
  real(dp) :: manc=1, chn=0.035_dp, outslope=0.001_dp, smin=1.0e-5_dp      ! chn = Manning's n of channels
  real(dp) :: pnow=-1, tnow=-999, cannow=1, melt_factor=0.003_dp, t_snow=0, t_rain=2, t_melt=0
  real(dp), allocatable, dimension(:,:) :: zs, rough, chw, chz, bank, hollow, outw        ! surface elevation, n, width of the channel at its bed, side slope, bank height ...
  real(dp), allocatable, dimension(:,:) :: pfac, toff, cancap, snow, can                  ! factors, canopy capacity, stores (depth)
  real(dp), allocatable, dimension(:,:) :: rain, fsnow, qmelt, qpr, ecan, dsnow, dcan     ! rates of the period (volume per time)
  real(dp), allocatable, dimension(:,:) :: pstor, qout                                    ! gain in surface water, outflow (step)
  integer :: nculv=0                                       ! culverts and other narrow openings under a road, between two columns
  integer, allocatable :: culv(:,:)                        ! (2,n) grid numbers of the columns
  real(dp), allocatable :: culvert(:,:)                    ! (4,n) width, height of the opening, discharge coefficient, height of the road above the bed
  ! --- water brought to columns or taken from them on given days: irrigation, discharges into streams, withdrawals
  integer :: nsup=0
  integer, allocatable :: supc(:,:)                        ! (4,n) layer, local i and j, kind (1 irrigation, 2 discharge, 3 withdrawal)
  real(dp), allocatable :: supr(:,:)                       ! (3,n) from, until, volume per time
  real(dp), allocatable :: qirr(:,:), qdis(:,:), rwd(:,:,:), qwd(:,:,:)   ! rates now; rwd is what is asked for, qwd what is taken (below 0)
  real(dp) :: culvg=0                                      ! 2 g in the units of the model
  integer, parameter :: mxg=100
  integer :: ngauge=0, gauge(2,mxg)=0
  logical :: gwhole(mxg)=.false.                           ! this gauge counts all surface water that leaves the area above it
  integer(8), allocatable :: garea(:,:)                    ! bit m-1 is set in the columns above gauge m
  ! --- cover that changes: factors on the demand of plants and of the soil on given days
  integer :: ncover=0
  integer, allocatable :: covc(:,:)                        ! (2,n) local i and j
  real(dp), allocatable :: covr(:,:), petf0(:,:), pevf0(:,:)          ! (4,n) from, until, factor for plants, factor for the soil; maps without them
  ! --- water quality: 1 dissolved oxygen, 2 nitrate as nitrogen, 3 chloride, 4 BOD (vs3dt_qual)
  integer, parameter :: nq=4
  character(4), parameter :: qname(nq) = [character(4) :: 'do','no3','cl','bod']
  type cell_array
    real(dp), allocatable :: a(:,:,:)
  end type
  type(cell_array) :: cq(nq)
  logical :: qual_on=.false., qon(nq)=.false.
  real(dp) :: lenm=1, timed=1                              ! metres and days in the units of the model
  real(dp) :: rain_conc(nq)=[-1.0_dp,0.0_dp,0.0_dp,0.0_dp], ground_conc(nq)=0, water_conc(nq,50)=0, uptake(nq)=[1.0_dp,1.0_dp,0.0_dp,0.0_dp], uptake_max(nq)=1.0e30_dp
  real(dp) :: k_bod_soil=0.1_dp, k_bod_water=0.2_dp, v_settle=0.05_dp, k_denit_soil=0.02_dp, v_denit_water=0.05_dp, soil_o2=0.5_dp, k_air=20, sod20=1, &
              kl_min=0.5_dp, reaeration=1, k_o2=0.5_dp, k_inhibit=0.5_dp, carbon_depth=1, carbon_deep=0.02_dp, k_litter=0.00274_dp, k_mineral=0.00274_dp, leach_depth=1, q_temp=15, wtemp=-999
  real(dp), allocatable :: q_land(:,:,:), plantn(:,:), residue(:,:)   ! g/m2 and day; mass per column
  real(dp), allocatable :: sodm(:,:)                       ! oxygen demand of the stream bed by column, g/m2 and day at 20 degrees
  integer, allocatable :: supq(:), app_c(:,:), app_s(:), hvc(:,:)     ! water of each supply line; applications: layer, i, j and constituent; harvests: i, j
  real(dp), allocatable :: app_r(:,:), hvt(:), hvf(:,:)               ! from, until, g/day; time; share taken away, share left as residue
  integer :: obs(3,1000)=0, nobs=0                         ! cells whose values are saved every step
  ! --- numerical options
  integer :: iwt=2                        ! 0 geometric, 1 upstream, 2 arithmetic mean of relative conductivity
  integer :: maxit=40, npicard=-1, linmax=200, iprec=1, nlsearch=-1, itgrow=12
  logical :: newton=.true.
  real(dp) :: hunit=0.1_dp                                 ! 0.1 m
  real(dp) :: hclose=1.0e-4_dp, rclose=1.0e-5_dp, lintol=1.0e-3_dp, dhmax=1.0e30_dp
  real(dp) :: ctol=1.0e-6_dp, tweight=1
  integer :: iadv=1, isorp=0, citmax=50   ! iadv 0 central, 1 upstream, 2 TVD
  ! --- counters
  integer :: nstep=0, nnl=0, nlin=0, ncut=0, nclin=0, ncit=0
  real(dp) :: tlin=0, tasm=0
contains
  subroutine new(a)
    real(dp), allocatable, intent(inout) :: a(:,:,:)
    allocate(a(0:nz+1,0:nxu,jl:ju), source=0.0_dp)
  end subroutine
end module
