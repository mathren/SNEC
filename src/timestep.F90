subroutine timestep
  ! this routine sets the timestep

  use blmod, only: cs2, r, vel, dtime, dtime_p, nt, delta_time, iBC, time, &
                   mass, delta_mass, p, Q, cr, gravity_switch
  use parameters
  use physical_constants
  use bc_test
  implicit none

  integer :: i
  real*8 :: a_b

  real*8 :: sound
  real*8 :: dttrans
  real*8, parameter :: dtfac = 0.95d0

!------------------------------------------------------------------------------

  dttrans = dtmax

  if(nt.le.1) then
    dttrans = 1.0d-8
    dtime = 1.0d-8
  endif

  !copy old timestep
  dtime_p = dtime

  dtime = dtmax

  do i=iBC,imax-1
    sound = sqrt(cs2(i))
    delta_time(i) = (r(i+1) - r(i)) / &
         max(abs(vel(i)+sound),abs(vel(i)-sound))
    dtime = min(dtime, delta_time(i))
  enddo

  dtime = dtfac * dtime

  dtime = min(1.025d0*dtime_p,dtime)

  if(dttrans.lt.0.75d0*dtime) then
    dtime = dttrans
  endif

  ! inflow BC: the face iBC falling into the vacuum below is not limited by
  ! the CFL condition above, and its explicit update dominates the energy
  ! error of the run (conservation.dat residual). Limit the fractional change
  ! of its velocity per step: dt <= ib_dt_eta * max(|v_b|, c_s) / |a_b|.
  ! (diode: same limit with the gravity-only acceleration of face iBC)
  if (ib_inflow .and. ib_dt_eta > 0.0d0 .and. &
       time >= ib_wall_tend .and. vel(iBC+1) < 0.0d0) then
     if (innerBC == "diode") then
        a_b = abs( ggrav*mass(iBC)/r(iBC)**2 * gravity_switch )
     else
        a_b = abs( ggrav*mass(iBC)/r(iBC)**2 * gravity_switch &
             + 4.0d0*pi*r(iBC)**2 * p(iBC) / (0.5d0*delta_mass(iBC)) &
             + 4.0d0*pi*cr(iBC)**2 * Q(iBC) / (0.5d0*delta_mass(iBC)) )
     end if
     if (a_b > 0.0d0) then
        dtime = min(dtime, ib_dt_eta * max(abs(vel(iBC)), sqrt(cs2(iBC))) / a_b)
     end if
  end if

  dtime = min(max(dtime,dtmin),dtmax)

  if (bct_active(time)) dtime = min(dtime, dt_cap) ! tests/infall

end subroutine timestep
