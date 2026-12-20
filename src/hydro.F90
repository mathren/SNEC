subroutine hydro

  use blmod
  use parameters
  use physical_constants
  implicit none

  integer :: i,ie
  integer :: iBC_new
  integer :: keytemp,keyerr
  real*8 :: dtv

  ! Vaiables for implementing Newton-Raphson method
  real*8 :: function_star
  real*8 :: function_deriv
  real*8 :: delta_temp(imax)

  real*8 :: delta_max
  integer :: location_max

  real*8 :: p_temp(imax), eps_temp(imax), lum_temp(imax), temp_temp(imax)

  real*8, parameter :: EPSTOL = 1.0d-7
  integer, parameter :: ITMAX = 100

!------------------------------------------------------------------------------

  ! follow dt convention of MB93:
  dtv = 0.5d0 * (dtime + dtime_p)

  ! inner-boundary bookkeeping: discard increments of a scratched attempt
  call ib_step_reset

  ! copy over data into _p arrays
  rho_p(:) = rho(:)
  vel_p(:) = vel(:)
  r_p(:)   = r(:)
  cr_p(:)  = cr(:)
  eps_p(:) = eps(:)

!---------------------------- update velocities -------------------------------
  if(do_piston .and. time.ge.piston_tstart .and. time.le.piston_tend) then
        vel(1) = piston_vel
        vel(2) = piston_vel
  endif

  do i=iBC+1,imax
    vel(i) = vel_p(i) &

     ! gravity
     - dtv * ggrav*mass(i) / r(i)**2 *gravity_switch   &

     ! pressure
     - dtv * 4.0d0*pi*r(i)**2 * (p(i) - p(i-1)) / delta_cmass(i-1)   &

     ! artificial viscosity
     - dtv * 4.0d0*pi * (cr(i)**2 * Q(i) - cr(i-1)**2 * Q(i-1))/delta_cmass(i-1)
  enddo

  if(do_piston.and.time.ge.piston_tend) then
      vel(1) = 0.0d0
  else if(do_bomb) then
      vel(1) = 0.0d0
  endif

  ! inflow-only (no backreaction) inner boundary: if the gas above falls in,
  ! face iBC follows the momentum equation with no pressure and no artificial
  ! viscosity below it (vacuum); otherwise it is a wall. Same rule as hydro_rad.
  if (ib_inflow) then
     if (vel(iBC+1)<0 .and. innerBC == "diode") then
        ! diode (Lagrangian analogue of the Flash-X DIODE): the guard zone
        ! below copies p and Q of zone iBC, so the pressure and viscosity
        ! forces on face iBC cancel and only gravity acts on it
        vel(iBC) = vel_p(iBC) &
             - dtv * ggrav*mass(iBC) / r(iBC)**2 *gravity_switch
     else if (vel(iBC+1)<0) then
        ! (mass between face iBC and the center of its zone: delta_mass(iBC)/2)
        vel(iBC) = vel_p(iBC) &
             ! gravity
             - dtv * ggrav*mass(iBC) / r(iBC)**2 *gravity_switch   &
             ! pressure
             - dtv * 4.0d0*pi*r(iBC)**2 * (p(iBC)) / (0.5d0*delta_mass(iBC))   &
             ! artificial viscosity
             - dtv * 4.0d0*pi * (cr(iBC)**2 * Q(iBC))/ (0.5d0*delta_mass(iBC))
     else
        vel(iBC) = 0.0d0
     end if
     ! optional early rigid wall (e.g. during the bomb): nothing is excised
     if (time < ib_wall_tend) vel(iBC) = 0.0d0
     ! work/impulse of the boundary on face iBC (uses r, p, Q before the update)
     call ib_account_face(iBC, dtv)
  else
     vel(iBC) = 0.0d0
  end if


!----------------------- update the radial coordinates-------------------------
  do i=iBC,imax
   r(i) = r_p(i) + dtime * vel(i)

   if((i.gt.iBC) .and. &
        (.not. ib_inflow)) then
      if (r(i).lt.r(i-1)) then
         write(*,*) 'radius of a gridpoint', i, 'is less than preceding'
         stop
      end if
   end if
  enddo

  ! now we have updated radii and velocities: do we need to move the
  ! inner boundary index (iBC)? cut everything reaching r smaller thana
  ! the initial smaller radius, a fixed boundary
  ! Same excision rule as hydro_rad: a zone is removed as a whole once its
  ! inner face has crossed rBC_initial. Keep the two solvers in sync.
  if (ib_inflow) then
     iBC_new = iBC
     do i=iBC, imax-1
        if (r(i) < rBC_initial) iBC_new = i+1
     end do
     if (iBC_new.ge.imax-1) then
        write(*,*) "hydro: inner boundary reached the outer zones, stopping"
        stop
     end if
     if (iBC_new > iBC) call ib_account_excision(iBC, iBC_new)
     iBC = iBC_new
  end if


!------------------------- update the zone densities --------------------------
  do i=iBC,imax-1
     rho(i) = delta_mass(i) / (4.0d0*pi * (r(i+1)**3 - r(i)**3)/3.0d0)
  enddo
  rho(imax) = 0.0d0 !passive boundary condition


!------------------------- update zone center radius --------------------------
  do i=iBC,imax-1
     cr(i) = ( ( r(i)**3 + r(i+1)**3 ) / 2.0d0 )**(1.0d0/3.0d0)
  enddo
  cr(imax) = r(imax) + (r(imax) - cr(imax-1))
  !passive boundary condition, used in the expression for the velocity update,
  !but multiplied by the artificial viscosity, which is zero at the last point


  ! update the artificial viscosity
    call artificial_viscosity


!----------- update the temperature, pressure and internal energy -------------

  !calculate heating term due to Ni; recompute it also when the inner
  !boundary moved, so that swallowed Ni stops contributing at once
  if(time.ge.time_Ni) then
      time_Ni = time_Ni + Ni_period
      call nickel_heating
  else if(Ni_switch.ne.0 .and. iBC.ne.iBC_Ni) then
      call nickel_heating
  endif

  !calculate heating term due to bomb
  ! (the original code zeroed bomb_heating right after bomb_pattern, so no
  ! bomb energy was deposited without radiation; same logic as hydro_rad now)
  if(do_bomb .and. time.ge.bomb_tstart .and. time.le.bomb_tend) then
      call bomb_pattern
  else
      bomb_heating(:) = 0.0d0
  endif

  !initial guess for the temperature T_n+1 = T_n
  temp_temp(1:imax) = temp(1:imax)
  delta_temp(1:imax) = temp_temp(1:imax)
  ie=0

  if (iBC>1) then
     ! flatten everything inside the inner boundary to prevent pressure,
     ! temperature and internal energy gradients that could push back.
     ! N.B. the ghost range is 1:iBC-1. The parent version wrote 1:iBC, which
     ! overwrote the innermost ACTIVE zone iBC with the state of zone iBC+1
     ! every step, and pinned r(iBC) to rBC_initial at fixed delta_mass(iBC),
     ! which blows up rho(iBC) and collapses the CFL timestep.
     vel(1:iBC-1) = 0.0d0
     do i=1, iBC-1
        r(i) = rBC_initial*(0.10d0 + 0.85d0*dble(i-1)/dble(iBC-1))
     end do
     eps(1:iBC-1)       = eps(iBC)
     p(1:iBC-1)         = p(iBC)
     temp(1:iBC-1)      = temp(iBC)
     temp_temp(1:iBC-1) = temp_temp(iBC)
  end if
  delta_max = 1



  do while(delta_max > EPSTOL)

    keytemp = 1
    call eos(rho(1:imax-1),temp_temp(1:imax-1),ye(1:imax-1), &
             abar(1:imax-1),p_temp(1:imax-1),eps_temp(1:imax-1), &
             cs2(1:imax-1), dpdt(1:imax-1), dedt(1:imax-1), &
             entropy(1:imax-1),p_rad(1:imax-1),keyerr,keytemp,eoskey)

    delta_max = 0

    do i=iBC,imax-1

        function_star = eps_temp(i) - eps(i) + 0.5d0*(p_temp(i) + p(i)) &
            * (1.0d0/rho(i)-1.0d0/rho_p(i)) - bomb_heating(i)*dtime &
            - Ni_heating(i)*dtime &
            - Qterm(i)

        function_deriv = dedt(i) + 0.5d0 * dpdt(i)*(1.0d0/rho(i)-1.0d0/rho_p(i))
        delta_temp(i) = -function_star/function_deriv
        temp_temp(i) = temp_temp(i) + delta_temp(i)

        temp(i) = temp_temp(i)

        if(abs(delta_temp(i)/temp(i)).gt.delta_max) then
            delta_max = abs(delta_temp(i)/temp(i))
            location_max = i
        end if

    enddo

    ie=ie+1

    if(ie.gt.ITMAX) then
        write(6,*) "EOS problem", delta_max, location_max
        scratch_step = .true.
        exit
    endif

  enddo

  keytemp = 1
  call eos(rho(1:imax-1),temp(1:imax-1),ye(1:imax-1), &
           abar(1:imax-1),p(1:imax-1),eps(1:imax-1), &
           cs2(1:imax-1), dpdt(1:imax-1), dedt(1:imax-1), &
           entropy(1:imax-1),p_rad(1:imax-1),keyerr,keytemp,eoskey)

  !passive boundary conditions, does not participate in the evolution
  temp(imax) = 0.0d0
  eps(imax) = 0.0d0

  !active boundary condition, used in the velocity update
  p(imax) = 0.0d0

  call opacity(rho(:),temp_temp(:),kappa(:),kappa_table(:),dkappadt(:))

  call luminosity(r(:),temp(:),kappa(:),lambda(:),inv_kappa(:),lum(:))

  if (iBC>1) then
     ! zero-gradient extrapolation into the excised region
     tau(1:iBC-1) = 1d99
     kappa(1:iBC-1) = 1d99
     lum(1:iBC) = 0

  end if

end subroutine hydro
