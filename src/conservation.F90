subroutine conservation_compute_energies
! this routine computes the various energies to check
! for energy conservation
  
  use blmod, only: nt, delta_mass, cmass, cr, gravity_switch, eps, vel, &
                    total_initial_energy, time, tdump_scalar, iBC, &
                    mass, r, delta_cmass, e_grid0, &
                    ib_mass_acc, ib_eint_acc, ib_ekin_acc, ib_egrav_acc, &
                    ib_mom_acc, ib_work, ib_impulse, e_bomb_in, e_Ni_in, &
                    e_rad_out, e_grid, e_resid
  use parameters
  use physical_constants
  implicit none

  integer :: i
  logical :: force

  real*8 :: egrav, eint, ekin
  real*8 :: egrav_f, ekin_f

!------------------------------------------------------------------------------
  
  egrav = 0.0d0
  eint = 0.0d0
  ekin = 0.0d0

  ! Only the active zones iBC..imax carry physical state: the zones inside the
  ! moving inner boundary hold a zero-gradient ghost copy of zone iBC on an
  ! artificial radial grid, so summing over them injects a spurious, drifting
  ! internal- and gravitational-energy contribution into conservation.dat.
  ! The mass that fell through the boundary is retained in mass(iBC), i.e. it
  ! keeps gravitating as a central point mass.
  do i=iBC,imax
     egrav = egrav - ggrav*delta_mass(i)*cmass(i)/cr(i) *gravity_switch
     eint = eint + eps(i)*delta_mass(i)
  enddo

  do i=iBC,imax-1
     ekin = ekin + 0.5d0*(0.50d0*(vel(i+1)+vel(i)))**2 * delta_mass(i)
  enddo
  ekin = ekin + 0.5d0*(vel(imax))**2 * delta_mass(imax)
  
  if(time.eq.0.0d0) then
      total_initial_energy = egrav+eint+ekin
  endif

  ! face-centred kinetic and gravitational energy, consistent with the
  ! momentum equation of hydro/hydro_rad
  egrav_f = - 0.5d0*delta_mass(iBC)*mass(iBC)/r(iBC)
  ekin_f  =   0.25d0*delta_mass(iBC)*vel(iBC)**2
  do i=iBC+1,imax
     egrav_f = egrav_f - delta_cmass(i-1)*mass(i)/r(i)
     ekin_f  = ekin_f  + 0.5d0*delta_cmass(i-1)*vel(i)**2
  enddo
  egrav_f = ggrav*egrav_f*gravity_switch

  ! energy budget of the active grid:
  ! E_grid(t) - E_grid(0) = E_bomb + E_Ni + W_IB - E_acc - E_rad_out + error
  e_grid = egrav_f + eint + ekin_f
  if(time.eq.0.0d0) e_grid0 = e_grid
  e_resid = e_grid + (ib_eint_acc + ib_ekin_acc + ib_egrav_acc) + e_rad_out &
       - e_bomb_in - e_Ni_in - ib_work - e_grid0

#if 0
  if(mod(nt,1000).eq.0.or.force) then
     write(6,"(A18,A18,A18,A18)") "egrav","eint","ekin","etot"
     write(6,"(1P10E18.9)") egrav,eint,ekin,egrav+eint+ekin
  endif
#endif

  ! columns: 1 time, 2 egrav, 3 eint, 4 ekin, 5 etot, 6 etot-E0 (legacy,
  ! zone-centred), 7 egrav_f, 8 ekin_f, 9 E_grid = egrav_f+eint+ekin_f,
  ! 10 M_acc [g], 11 Eint_acc, 12 Ekin_acc, 13 Egrav_acc, 14 p_acc [g cm/s],
  ! 15 W_IB, 16 J_IB [g cm/s], 17 E_bomb, 18 E_Ni, 19 E_rad_out, 20 residual
  if(time.eq.0.0d0.or.time.gt.tdump_scalar) then
     open(666,file=trim(adjustl(outdir))//"/conservation.dat",&
          status='unknown',position='append')
     write(666,"(1P20E18.9)") time,egrav,eint,ekin,egrav+eint+ekin, &
         egrav+eint+ekin-total_initial_energy, egrav_f, ekin_f, e_grid, &
         ib_mass_acc, ib_eint_acc, ib_ekin_acc, ib_egrav_acc, ib_mom_acc, &
         ib_work, ib_impulse, e_bomb_in, e_Ni_in, e_rad_out, e_resid
     close(666)
  endif

end subroutine conservation_compute_energies

!######################## inner-boundary bookkeeping ##########################
! Per-step increments are collected in the ibs_* variables of blmod while
! hydro/hydro_rad run, and added to the cumulative ib_* totals only once the
! step is accepted (ib_step_commit, called from blstep). A scratched step is
! therefore discarded together with the rest of the state.

subroutine ib_step_reset

  use blmod, only: ibs_mass, ibs_eint, ibs_ekin, ibs_egrav, ibs_mom, &
                   ibs_work, ibs_impulse, ibs_lum_old, lum
  use parameters, only: imax
  implicit none

  ibs_mass    = 0.0d0
  ibs_eint    = 0.0d0
  ibs_ekin    = 0.0d0
  ibs_egrav   = 0.0d0
  ibs_mom     = 0.0d0
  ibs_work    = 0.0d0
  ibs_impulse = 0.0d0
  ! zone imax-1 has no flux divergence (L(imax) = L(imax-1)), so the energy
  ! leaving the grid is the luminosity at face imax-1 (see arrays.F90)
  ibs_lum_old = lum(imax-1)

end subroutine ib_step_reset


subroutine ib_account_face(ib, dtv)
! Work and impulse of the external force the boundary rule exerts on face ib.
! Call after vel(ib) has been set and BEFORE the radii are updated: the free
! (vacuum-below) update of face ib is
!   m_h (v - v_p)/dtv = - m_h G m/r^2 - 4 pi r^2 p(ib) - 4 pi cr^2 Q(ib),
! with m_h = delta_mass(ib)/2, so the extra force is
!   F_ext = m_h [(v - v_p)/dtv + G m/r^2] + 4 pi r^2 p(ib) + 4 pi cr^2 Q(ib)
! which vanishes for a free fall and is the support of a wall (v = 0, W = 0).

  use blmod, only: vel, vel_p, r, cr, p, Q, mass, delta_mass, dtime, &
                   gravity_switch, ibs_work, ibs_impulse
  use physical_constants
  implicit none
  integer, intent(in) :: ib
  real*8,  intent(in) :: dtv
  real*8 :: f_ext

  f_ext = 0.5d0*delta_mass(ib) * ( (vel(ib) - vel_p(ib))/dtv &
          + ggrav*mass(ib)/r(ib)**2 * gravity_switch ) &
          + 4.0d0*pi*r(ib)**2 * p(ib) + 4.0d0*pi*cr(ib)**2 * Q(ib)

  ibs_work    = ibs_work    + f_ext * vel(ib) * dtime
  ibs_impulse = ibs_impulse + f_ext * dtv

end subroutine ib_account_face


subroutine ib_account_excision(iold, inew)
! Book zones iold..inew-1 as accreted. They are excised before the energy
! update of this step, so their last state in E_grid is the _p state; using it
! (and the definitions of conservation_compute_energies) makes the removal
! exact in the budget. Internal energy is zone-centred; kinetic and
! gravitational energy and momentum are face-centred: faces iold..inew-1 leave
! the grid, and face inew goes from delta_cmass(inew-1) to delta_mass(inew)/2.

  use blmod, only: delta_mass, delta_cmass, mass, r_p, eps_p, vel_p, &
                   gravity_switch, ibs_mass, ibs_eint, ibs_ekin, ibs_egrav, &
                   ibs_mom
  use physical_constants
  implicit none
  integer, intent(in) :: iold, inew
  integer :: i
  real*8 :: mf

  do i=iold, inew
     if (i.eq.iold) then
        mf = 0.5d0*delta_mass(i)
     else
        mf = delta_cmass(i-1)
     end if
     if (i.eq.inew) mf = mf - 0.5d0*delta_mass(inew)
     ibs_ekin  = ibs_ekin  + 0.5d0*mf*vel_p(i)**2
     ibs_egrav = ibs_egrav - ggrav*mf*mass(i)/r_p(i)*gravity_switch
     ibs_mom   = ibs_mom   + mf*vel_p(i)
  end do

  do i=iold, inew-1
     ibs_mass  = ibs_mass  + delta_mass(i)
     ibs_eint  = ibs_eint  + eps_p(i)*delta_mass(i)
  end do

end subroutine ib_account_excision


subroutine ib_step_commit
! Called by blstep once the step is accepted: add the per-step increments to
! the totals and integrate the other source terms of the energy budget.

  use blmod, only: delta_mass, bomb_heating, Ni_heating, lum, dtime, iBC, &
                   theta, ib_mass_acc, ib_eint_acc, ib_ekin_acc, ib_egrav_acc, &
                   ib_mom_acc, ib_work, ib_impulse, e_bomb_in, e_Ni_in, &
                   e_rad_out, ibs_mass, ibs_eint, ibs_ekin, ibs_egrav, ibs_mom, &
                   ibs_work, ibs_impulse, ibs_lum_old
  use parameters, only: imax, radiation
  implicit none

  ib_mass_acc  = ib_mass_acc  + ibs_mass
  ib_eint_acc  = ib_eint_acc  + ibs_eint
  ib_ekin_acc  = ib_ekin_acc  + ibs_ekin
  ib_egrav_acc = ib_egrav_acc + ibs_egrav
  ib_mom_acc   = ib_mom_acc   + ibs_mom
  ib_work      = ib_work      + ibs_work
  ib_impulse   = ib_impulse   + ibs_impulse

  ! heating terms enter the energy equation as heating(i)*dtime per gram, in
  ! the active zones iBC..imax-1 (both are zeroed in the excised zones)
  e_bomb_in = e_bomb_in + sum(bomb_heating(iBC:imax-1)*delta_mass(iBC:imax-1))*dtime
  e_Ni_in   = e_Ni_in   + sum(Ni_heating(iBC:imax-1)*delta_mass(iBC:imax-1))*dtime

  ! theta-centred surface loss, as in the energy equation (arrays.F90)
  if (radiation) then
     e_rad_out = e_rad_out + ((1.0d0-theta)*ibs_lum_old + theta*lum(imax-1))*dtime
  end if

end subroutine ib_step_commit


subroutine ib_energy_excision(inew)
! Energy-based infall criterion, after Goldberg et al. 2019 (ApJ 879, 3),
! Appendix A, Eq. 25 (MESA remove_shells.f90, fallback_check_total_energy).
! Sum the total energy of the zones from the first active zone outward,
!   E_j = sum_i [ eps_i - G m_i / r_i + u_i^2 / 2 ] dm_i ,
! (zone centred: m_i at mid mass, r_i the zone-centre radius, u_i the mean of the
! two face velocities). If E_j < 0 for some j the inner region is bound: keep
! going outward to the first zone with positive local total energy, k, and
! excise everything below it. inew is the first active zone on input (after the
! floor test) and output. Unlike Goldberg, the face does not stop (v = 0) after
! the cut: it keeps the velocity of face k and follows innerBC (diode/vacuum).
! Uses the radii and velocities of the new time level and eps of the last step.

  use blmod, only: r, vel, eps, mass, delta_mass
  use parameters, only: imax
  use physical_constants
  implicit none
  integer, intent(inout) :: inew
  integer :: i, k0
  real*8  :: esum, e_loc

  esum = 0.0d0
  k0 = -1
  do i = inew, imax-2
     esum = esum + zone_total_energy(i)*delta_mass(i)
     if (esum < 0.0d0) then
        k0 = i
        exit
     end if
  end do
  if (k0 < 0) return       ! no bound inner region

  do i = k0+1, imax-2
     if (zone_total_energy(i) > 0.0d0) then
        inew = i
        return
     end if
  end do
  inew = imax-2            ! everything bound: leave two active zones

contains

  real*8 function zone_total_energy(i)
    integer, intent(in) :: i
    real*8 :: rc, mc, uc
    rc = ((r(i)**3 + r(i+1)**3)/2.0d0)**(1.0d0/3.0d0)
    mc = mass(i) + 0.5d0*delta_mass(i)
    uc = 0.5d0*(vel(i) + vel(i+1))
    zone_total_energy = eps(i) - ggrav*mc/rc + 0.5d0*uc*uc
  end function zone_total_energy

end subroutine ib_energy_excision
