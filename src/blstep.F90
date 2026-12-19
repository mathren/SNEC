subroutine blstep

  use blmod, only: rho, temp, ye, abar, eps, p, cs2, vel, r, cr, scratch_step, &
                    time, dtime, dtime_p, shockpos_stop, nt, iBC, time_Ni, iBC_Ni
  use parameters
  use physical_constants
  implicit none

  real*8 :: rho_save(imax),temp_save(imax),vel_save(imax)
  real*8 :: p_save(imax),ye_save(imax),cs2_save(imax), abar_save(imax)
  real*8 :: r_save(imax), cr_save(imax)
  real*8 :: eps_save(imax)
  integer :: iBC_save, iBC_Ni_save
  real*8 :: time_Ni_save
  integer :: iterations

!------------------------------------------------------------------------------

  ! save old values in case we have to redo the step
  rho_save     = rho
  temp_save    = temp
  ye_save      = ye
  abar_save    = abar
  eps_save     = eps
  p_save       = p
  cs2_save     = cs2
  vel_save     = vel
  r_save       = r
  cr_save      = cr
  ! iBC is advanced inside hydro/hydro_rad and must be rolled back with
  ! everything else, otherwise a scratched step permanently excises zones
  iBC_save     = iBC
  time_Ni_save = time_Ni
  iBC_Ni_save  = iBC_Ni

  iterations = 0

  do while(scratch_step.or.(iterations.eq.0))

     iterations = iterations + 1

     if(scratch_step) then
        ! redo step with half the timestep; this is
        ! sometimes necessary if the solver does not converge
        if (iterations.gt. 10) then
           stop "Stopping evolution. Time step repeated 10 times without luck"
        endif
        write(6,*) "Scratching entire step...", nt
        write(6,"(A25,1P10E15.6)") "time,dt,dt_new: ",time,dtime,dtime/2.0d0
        dtime = dtime / 2.0d0
        ! hydro/hydro_rad advance the momentum equation with
        ! dtv = 0.5*(dtime+dtime_p). Leaving dtime_p at its full value means a
        ! retry barely reduces dtv, so the step can fail 10 times in a row and
        ! abort. Keep the two consistent.
        dtime_p = min(dtime_p, dtime)
        rho = rho_save
        temp = temp_save
        ye = ye_save
        abar = abar_save
        eps = eps_save
        p = p_save
        cs2 = cs2_save
        vel = vel_save
        r = r_save
        cr = cr_save
        iBC = iBC_save
        time_Ni = time_Ni_save
        iBC_Ni = iBC_Ni_save
        scratch_step = .false.
     endif

     ! select between pure hydro or
     ! radiation+hydro solver
     if(radiation) then
        call hydro_rad
     else
        call hydro
     end if

     if (scratch_step) cycle

     if (time.ge.bomb_tend .and. shockpos_stop.eq.0) then
        call shock_capture
     endif

     if(.not.sedov) then
        call analysis
     endif

     ! step accepted: add the inner-boundary and source-term increments
     call ib_step_commit

     if(time.gt.0.0d0) call conservation_compute_energies

  enddo

end subroutine blstep
