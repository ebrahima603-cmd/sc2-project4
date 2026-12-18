module settings
  use iso_fortran_env, only: real64, error_unit
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: config_t, load_config, fail

  type :: config_t
    integer :: width, height, agents, steps, seed, initial_sick, snapshot_every
    real(real64) :: contagion, recovery, vaccinated_fraction
  end type config_t

contains

  subroutine fail(message)
    ! Input: diagnostic text. Effect: writes it to stderr and exits with status 1.
    character(len=*), intent(in) :: message

    write(error_unit, '(a)') trim(message)
    stop 1
  end subroutine fail

  subroutine load_config(path, cfg)
    ! Input: path to a Fortran namelist containing the simulation parameters.
    ! Output: validated settings with defaults for omitted keys.
    character(len=*), intent(in) :: path
    type(config_t), intent(out) :: cfg
    integer :: width, height, agents, steps, seed, initial_sick, snapshot_every
    real(real64) :: contagion, recovery, vaccinated_fraction
    integer :: unit, status, vaccinated_count
    character(len=256) :: message
    namelist /simulation/ width, height, agents, steps, seed, initial_sick, &
                         snapshot_every, contagion, recovery, vaccinated_fraction

    width = 30
    height = 30
    agents = 900
    steps = 750
    seed = 12001
    initial_sick = 6
    snapshot_every = 50
    contagion = 0.08_real64
    recovery = 0.01_real64
    vaccinated_fraction = 0.0_real64

    open(newunit=unit, file=path, status='old', action='read', iostat=status, iomsg=message)
    if (status /= 0) call fail('Opening input: ' // message)
    read(unit, nml=simulation, iostat=status, iomsg=message)
    close(unit)
    if (status /= 0) call fail('Reading input: ' // message)

    if (min(width, height, agents, steps, snapshot_every) < 1) &
      call fail('Grid dimensions, population, step count and snapshot interval must be positive.')
    if (seed < 0 .or. seed > 1000000000) call fail('Seed must be in [0, 1000000000].')
    if (.not. all(ieee_is_finite([contagion, recovery, vaccinated_fraction]))) &
      call fail('Probabilities and vaccination fraction must be finite.')
    if (min(contagion, recovery, vaccinated_fraction) < 0.0_real64 .or. &
        max(contagion, recovery, vaccinated_fraction) > 1.0_real64) &
      call fail('Probabilities and vaccination fraction must be in [0, 1].')
    vaccinated_count = int(vaccinated_fraction * agents)
    if (initial_sick < 0 .or. initial_sick > agents - vaccinated_count) &
      call fail('Initial sick and vaccinated groups must fit in the population.')
    cfg = config_t(width, height, agents, steps, seed, initial_sick, snapshot_every, &
                   contagion, recovery, vaccinated_fraction)
  end subroutine load_config
end module settings
