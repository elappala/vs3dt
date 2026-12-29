!> VS3DT: variably saturated flow and solute transport in one, two or three dimensions.
!! Modern Fortran successor of VS2D/VS2DT. Usage: vs3dt model.in   or   mpirun -np N vs3dt model.in
program vs3dt
  use vs3dt_par
  use vs3dt_data
  use vs3dt_input
  use vs3dt_flow
  use vs3dt_surf, only: surf_period
  use vs3dt_tran
  use vs3dt_qual
  use vs3dt_out
  implicit none
  character(400) :: file
  type(period_t) :: p
  logical :: more, ok, first, steady
  real(dp) :: t0, dt, dtnom, tend, tnext, dhm, told
  integer :: kp, its, kt, ios
  logical, allocatable :: fsav(:,:,:)

  call par_init(); t0 = wtime()
  call get_command_argument(1, file, status=ios)
  if (ios /= 0 .or. file == '') call stop_all('usage: vs3dt model.in')
  call read_input(trim(file))
  call flow_init(); if (transport .or. qual_on) call tran_init()
  if (qual_on) call qual_init()
  call out_init(trim(file))
  kp = 0; kt = 1
  do while (kt <= ntout)                                   ! skip output times before the start (restarts)
    if (tout(kt) > time) exit
    kt = kt+1
  end do
  call out_fields()
  periods: do
    if (tmax > 0 .and. time >= tmax*(1-1.0e-12_dp)) exit
    call read_period(p, more); if (.not. more) exit
    kp = kp+1; tend = time+p%tper; if (tmax > 0) tend = min(tend, tmax)
    call surf_period(p%tper); if (qual_on) call qual_period(p%tper)
    dtnom = p%dt0; first = .true.; steady = .false.
    steps: do while (time < tend)
      tnext = tend; if (kt <= ntout) tnext = min(tnext, tout(kt))
      dt = min(max(dtnom, p%dtmin), p%dtmax)
      if (time+dt > tnext-1.0e-6_dp*dt) then
        dt = tnext-time
      else if (time+2*dt > tnext) then                     ! avoid a sliver step before an output time
        dt = 0.5_dp*(tnext-time)
      end if
      hold = h; thold = th; cold = c; fsav = fixd; told = time
      do                                                   ! repeat with a smaller step until the solution converges
        time = told+dt
        its = 0; ok = .true.
        if (.not. steady) call flow_step(dt, ok, its)
        if (steady) stor = 0
        if (ok .and. transport) call tran_step(dt, first, ok)
        if (ok .and. qual_on) call qual_step(dt, ok)
        if (ok) exit
        ncut = ncut+1; dt = dt*p%tred; dtnom = dt
        h = hold; th = thold; c = cold; fixd = fsav
        call reset_fixed()
        if (dt < p%dtmin) then
          if (me == 0) write(*,'(a,es13.5)') ' no convergence with the smallest time step, time =', told
          call stop_all('reduce dtmin, raise maxit or change the solver options (users manual, section 8)')
        end if
      end do
      if (time > tnext-1.0e-9_dp*dt) time = tnext
      nstep = nstep+1
      dhm = gmax(maxval(abs(h(1:nz,1:nx,1:ny)-hold(1:nz,1:nx,1:ny))))
      call budget(dt); call out_step(dt, kp, its, dhm); if (qual_on) call qual_out()
      if (.not. steady .and. .not. first .and. p%sterr > 0 .and. dhm <= p%sterr) then
        steady = .true.
        if (me == 0) write(*,'(a,es13.5)') ' steady flow reached at time', time
      end if
      if (kt <= ntout) then
        if (time >= tout(kt)) then
          kt = kt+1; call out_fields()
        else if (time >= tend .and. each_period) then; call out_fields(); end if
      else if (time >= tend .and. (each_period .or. ntout == 0)) then; call out_fields(); end if
      ! next step: grow, but respect the head-change limit and the iteration count
      if (its <= itgrow) dtnom = max(dtnom, dt)*p%tmlt
      if (dhm > 0) dtnom = min(dtnom, dt*0.98_dp*p%dsmax/dhm)
      first = .false.
      if (steady .and. .not. transport .and. .not. qual_on .and. time < tend) then
        dtnom = p%dtmax
      end if
    end do steps
  end do periods
  call out_end(t0)
  call par_end()
contains
  subroutine reset_fixed()
    where (bct == bt_head); h = bcv; end where
    where (cbt == 1); c = cbv; end where
    call exch(h, nz, nx, ny); call exch(c, nz, nx, ny)
  end subroutine
end program
