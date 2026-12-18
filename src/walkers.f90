module walkers
  use iso_fortran_env, only: real64
  use settings, only: config_t, fail
  implicit none
  private
  public :: initialize, advance, count_states
  public :: healthy, sick, immune

  integer, parameter :: healthy = 1, sick = 2, immune = 3

contains

  subroutine initialize(cfg, x, y, state)
    ! Input: validated settings. The three arrays have cfg%agents elements.
    ! Outputs: zero-based positions and initial health states, one entry per walker.
    ! Effect: resets the generator and samples disjoint initial groups.
    type(config_t), intent(in) :: cfg
    integer, intent(out) :: x(:), y(:), state(:)
    integer, allocatable :: seed_words(:), order(:)
    real(real64) :: draw
    integer :: i, j, tmp, seed_length, vaccinated, status

    call random_seed(size=seed_length)
    allocate(seed_words(seed_length), order(cfg%agents), stat=status)
    if (status /= 0) call fail('Could not allocate initialization arrays.')
    do i = 1, seed_length
      seed_words(i) = cfg%seed + 37 * i
    end do
    call random_seed(put=seed_words)
    do i = 1, cfg%agents
      call random_number(draw)
      x(i) = int(draw * cfg%width)
      call random_number(draw)
      y(i) = int(draw * cfg%height)
      order(i) = i
    end do

    vaccinated = int(cfg%vaccinated_fraction * cfg%agents)
    state = healthy
    ! Shuffle only the prefix needed for the two groups. Each draw uses a
    ! different walker, so vaccination and initial sickness cannot overlap.
    do i = 1, vaccinated + cfg%initial_sick
      call random_number(draw)
      j = i + int(draw * (cfg%agents - i + 1))
      tmp = order(i)
      order(i) = order(j)
      order(j) = tmp
    end do
    state(order(:vaccinated)) = immune
    state(order(vaccinated + 1:vaccinated + cfg%initial_sick)) = sick
  end subroutine initialize

  subroutine advance(cfg, x, y, state, sick_site)
    ! Inputs: settings and one position/state per walker at the start of the step.
    ! In/out: x, y and state are updated in place. The cfg%width-by-cfg%height
    ! work array is overwritten with exposure sites before contagion.
    type(config_t), intent(in) :: cfg
    integer, intent(inout) :: x(:), y(:), state(:)
    logical, intent(out) :: sick_site(:,:)
    integer, parameter :: dx(0:4) = [0, -1, 1, 0, 0], dy(0:4) = [0, 0, 0, -1, 1]
    integer :: i, move
    real(real64) :: draw

    do i = 1, size(state)
      call random_number(draw)
      move = int(5 * draw)
      x(i) = modulo(x(i) + dx(move), cfg%width)
      y(i) = modulo(y(i) + dy(move), cfg%height)
    end do

    ! Freeze exposure sites after movement. An infection created below
    ! cannot become an exposure source until the next step.
    sick_site = .false.
    do i = 1, size(state)
      ! Walker coordinates start at zero. Array indices start at one.
      if (state(i) == sick) sick_site(x(i) + 1, y(i) + 1) = .true.
    end do
    do i = 1, size(state)
      if (state(i) /= healthy) cycle
      if (.not. sick_site(x(i) + 1, y(i) + 1)) cycle
      call random_number(draw)
      if (draw < cfg%contagion) state(i) = sick
    end do

    ! Recovery is applied to everyone sick after contagion, including
    ! newly infected walkers.
    do i = 1, size(state)
      if (state(i) /= sick) cycle
      call random_number(draw)
      if (draw < cfg%recovery) state(i) = immune
    end do
  end subroutine advance

  function count_states(state) result(counts)
    ! Input: state code for each walker. Output: healthy, sick, immune counts.
    integer, intent(in) :: state(:)
    integer :: counts(3), i

    counts = 0
    do i = 1, size(state)
      counts(state(i)) = counts(state(i)) + 1
    end do
  end function count_states
end module walkers
