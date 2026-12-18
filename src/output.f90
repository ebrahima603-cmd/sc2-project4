module simulation_output
  use settings, only: fail
  implicit none
  private
  public :: open_csv, write_counts, write_snapshot, close_csv

contains

  subroutine open_csv(path, header, unit)
    ! Inputs: destination path and CSV column names.
    ! Output: open file unit. Fails if the destination already exists.
    character(len=*), intent(in) :: path, header
    integer, intent(out) :: unit
    integer :: status
    character(len=256) :: message

    open(newunit=unit, file=path, status='new', action='write', iostat=status, iomsg=message)
    if (status /= 0) call fail('Opening output: ' // message)
    write(unit, '(a)', iostat=status, iomsg=message) header
    if (status /= 0) call fail('Writing header: ' // message)
  end subroutine open_csv

  subroutine write_counts(unit, step, counts)
    ! Inputs: open count file, zero-based step and [healthy, sick, immune].
    ! Effect: writes a single CSV row.
    integer, intent(in) :: unit, step, counts(3)
    integer :: status
    character(len=256) :: message

    write(unit, '(i0,3(",",i0))', iostat=status, iomsg=message) step, counts
    if (status /= 0) call fail('Writing counts: ' // message)
  end subroutine write_counts

  subroutine write_snapshot(unit, step, x, y, state)
    ! Inputs: open snapshot file, step and equally sized walker arrays.
    ! Effect: writes one row per walker using zero-based grid coordinates.
    integer, intent(in) :: unit, step, x(:), y(:), state(:)
    integer :: i, status
    character(len=256) :: message

    do i = 1, size(state)
      write(unit, '(i0,3(",",i0))', iostat=status, iomsg=message) step, x(i), y(i), state(i)
      if (status /= 0) call fail('Writing snapshot: ' // message)
    end do
  end subroutine write_snapshot

  subroutine close_csv(unit)
    ! Input: open output file unit. Effect: flushes and closes it.
    integer, intent(in) :: unit
    integer :: status
    character(len=256) :: message

    close(unit, iostat=status, iomsg=message)
    if (status /= 0) call fail('Closing output: ' // message)
  end subroutine close_csv
end module simulation_output
