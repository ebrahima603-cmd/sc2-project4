program epidemic
  use settings, only: config_t, load_config, fail
  use walkers, only: initialize, advance, count_states
  use simulation_output, only: open_csv, write_counts, write_snapshot, close_csv
  implicit none

  type(config_t) :: cfg
  integer, allocatable :: x(:), y(:), state(:)
  logical, allocatable :: sick_site(:,:)
  integer :: count_unit, snapshot_unit, step, status
  character(len=1024) :: input_path, counts_path, snapshot_path

  if (command_argument_count() /= 3) call fail('Usage: epidemic INPUT COUNTS_CSV SNAPSHOTS_CSV')
  call get_command_argument(1, input_path, status=status)
  if (status /= 0) call fail('Input path could not be read.')
  call get_command_argument(2, counts_path, status=status)
  if (status /= 0) call fail('Counts path could not be read.')
  call get_command_argument(3, snapshot_path, status=status)
  if (status /= 0) call fail('Snapshot path could not be read.')
  if (counts_path == snapshot_path) call fail('Use distinct paths for the two output files.')

  call load_config(trim(input_path), cfg)
  allocate(x(cfg%agents), y(cfg%agents), state(cfg%agents), &
           sick_site(cfg%width, cfg%height), stat=status)
  if (status /= 0) call fail('Could not allocate walker and grid arrays.')
  call initialize(cfg, x, y, state)
  call open_csv(trim(counts_path), 'step,healthy,sick,immune', count_unit)
  call open_csv(trim(snapshot_path), 'step,x,y,state', snapshot_unit)
  call write_counts(count_unit, 0, count_states(state))
  call write_snapshot(snapshot_unit, 0, x, y, state)

  do step = 1, cfg%steps
    call advance(cfg, x, y, state, sick_site)
    call write_counts(count_unit, step, count_states(state))
    if (mod(step, cfg%snapshot_every) == 0 .or. step == cfg%steps) &
      call write_snapshot(snapshot_unit, step, x, y, state)
  end do

  call close_csv(count_unit)
  call close_csv(snapshot_unit)
end program epidemic
