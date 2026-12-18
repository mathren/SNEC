module bc_test
  ! Hooks for the inner-boundary backreaction test (tests/infall).
  ! Everything is inert unless a file "bc_test.nml" exists in the run directory.
  implicit none

  logical :: bct_on = .false.
  real*8  :: t_switch = 1.0d99   ! [s] hooks act from this time on
  real*8  :: rbc_factor = 1.0d0  ! excision radius -> rbc_factor*rBC_initial
  real*8  :: ghost_rho = 1.0d0   ! multiply density of excised zones
  real*8  :: ghost_temp = 1.0d0  ! multiply temperature of excised zones
  real*8  :: dt_cap = 1.0d99     ! [s] timestep cap, so runs share the same dt
  namelist /bctest/ t_switch, rbc_factor, ghost_rho, ghost_temp, dt_cap

contains

  subroutine bc_test_init
    logical :: there
    inquire(file="bc_test.nml", exist=there)
    if (.not.there) return
    open(unit=667, file="bc_test.nml", status="old", action="read")
    read(667, nml=bctest)
    close(667)
    bct_on = .true.
    write(*,*) "*** Inner boundary TEST hooks active:"
    write(*,nml=bctest)
  end subroutine bc_test_init

  logical function bct_active(time)
    real*8, intent(in) :: time
    bct_active = bct_on .and. time.ge.t_switch
  end function bct_active

end module bc_test
