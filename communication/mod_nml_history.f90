!> Record the namelist input parameters of every run segment in the HDF5 restart files and in
!! the file namelist.h5 in the run directory.
!!
!! Every HDF5 restart file written by [[export_hdf5_restart]] and the file namelist.h5 contain
!!
!!     /namelist/<NNNNNN>/in1    namelist &in1 as used by the run segment that started at
!!                              time step index NNNNNN (000000 = new simulation)
!!     /namelist/<NNNNNN>/date   date and time at which this run segment was started
!!
!! - A restart file contains the current run segment and all earlier ones; this history is taken
!!   over from the restart file the simulation was started from.
!! - namelist.h5 collects the run segments started in the run directory. At every start of the
!!   simulation, all entries starting at or after the start index of the new run segment are
!!   removed (a new simulation therefore starts a new file), earlier entries are kept, entries
!!   only known from the restart file's history are added, and the new run segment is added.
!!
!! The text is the compiler's own namelist output (written with delim='quote' directly after the
!! input was read, before any model-specific processing), so it contains all parameters including
!! defaults and can be used as input file again. Use util/jorek_nml_history.py to list, extract
!! and compare the stored namelists.
!!
!! All routines are meant to be called on MPI rank 0 only:
!!   - in every model's initialise_parameters, directly after the namelist was read:
!!         call nml_history_open()
!!         write(nml_history_unit, nml=in1)
!!         call nml_history_capture()
!!   - nml_history_load:         at the end of every restart file import  (import_hdf5_restart,
!!                               import_restart for binary files); ignored once the simulation
!!                               records the history, e.g. for files read later during the run
!!   - nml_history_update_file:  once at the start of the simulation  (jorek2_main, kinetic_main)
!!   - nml_history_write:        while a restart file is written  (export_hdf5_restart)
!! Restart files only receive the history after nml_history_update_file was called, i.e. in the
!! simulation itself; diagnostics and converters that also read the namelist write no history.
!! Problems never stop the simulation, they only produce a warning.
module mod_nml_history
#ifdef USE_HDF5
  use hdf5
  use hdf5_io_module
#endif
  implicit none
  private

  public :: nml_history_open, nml_history_capture, nml_history_load, nml_history_update_file
#ifdef USE_HDF5
  public :: nml_history_write
#endif

  !> Namelist of one run segment
  type :: t_nml_segment
    integer                       :: index = 0  !< time step index at which the segment started
    character(len=:), allocatable :: date       !< date and time at which the segment was started
    character(len=:), allocatable :: in1        !< verbatim text of namelist &in1
  end type t_nml_segment

  type(t_nml_segment), allocatable, save :: history(:)          !< earlier segments (from restart file)
  type(t_nml_segment),              save :: current             !< the segment that is running now
  logical,                          save :: have_current = .false.
  logical,                          save :: active       = .false.  !< write the history?

  ! Result of the last nml_history_load, reported by nml_history_update_file
  logical,                       save :: loaded         = .false.  !< restarted from a file?
  character(len=:), allocatable, save :: loaded_file              !< '' for binary restart files
  integer,                       save :: load_status    = 0
  logical,                       save :: load_unknown   = .false.  !< entries in unknown format?

  !> Unit to write the namelist to between nml_history_open and nml_history_capture
  integer, public, save :: nml_history_unit = -1

  character(len=*), parameter :: ROOT_GROUP = 'namelist'

  ! Status values of read_segments
  integer, parameter :: READ_OK = 0, READ_NO_FILE = 1, READ_NO_HISTORY = 2

contains

  !> Open a scratch file as nml_history_unit for  write(nml_history_unit, nml=in1)
  subroutine nml_history_open()
    open(newunit=nml_history_unit, status='scratch', form='formatted', action='readwrite', &
      delim='quote')
  end subroutine nml_history_open



  !> Store the namelist written to nml_history_unit as the namelist of the current run segment and
  !! close the unit. The history loaded from a restart file and the start index are not touched.
  !! Once the simulation records the history (nml_history_update_file was called), the namelist of
  !! the running segment is fixed and later captures (e.g. by a second parameter initialisation)
  !! are ignored.
  subroutine nml_history_capture()
    if (.not. active) call capture_unit(nml_history_unit)
    close(nml_history_unit)
    nml_history_unit = -1
  end subroutine nml_history_capture



  !> Store the namelist text in the formatted sequential unit u as the namelist of the current
  !! run segment. The unit is rewound and read, but not closed.
  subroutine capture_unit(u)
    integer, intent(in) :: u

    character(len=:), allocatable :: line
    character(len=8)  :: d
    character(len=10) :: t
    character(len=5)  :: z
    integer :: ios, total, pos

    ! --- First pass: total length of all lines including the newline characters
    rewind(u)
    total = 0
    do
      call read_line(u, line, ios)
      if (ios /= 0) exit
      total = total + len(line) + 1
    end do

    ! --- Second pass: copy the lines
    if (allocated(current%in1)) deallocate(current%in1)
    allocate(character(len=total) :: current%in1)
    rewind(u)
    pos = 0
    do
      call read_line(u, line, ios)
      if (ios /= 0) exit
      if (pos + len(line) + 1 > total) exit
      current%in1(pos+1:pos+len(line)+1) = line // new_line('a')
      pos = pos + len(line) + 1
    end do

    call date_and_time(d, t, z)
    current%date  = d(1:4)//'-'//d(5:6)//'-'//d(7:8)//' '//t(1:2)//':'//t(3:4)//':'//t(5:6)//' UTC'//z
    have_current  = ( total > 0 )
    if (.not. have_current) write(*,*) 'WARNING (nml_history): empty namelist, no history will be written'
  end subroutine capture_unit



  !> Called at the end of every restart file import: the run continues at time step index_start,
  !! take over the namelist history of the restart file  filename  (segments that started before
  !! index_start). Pass an empty filename for restart files without history (binary files).
  !! Ignored once the simulation records the history (files read later during the run, e.g. the
  !! fields of particle simulations). Silent; nml_history_update_file reports the result.
  subroutine nml_history_load(filename, index_start)
    character(len=*), intent(in) :: filename     !< restart file including the extension, or ''
    integer,          intent(in) :: index_start  !< time step index the run continues from

    type(t_nml_segment), allocatable :: found(:)

    if (active) return

    current%index = index_start
    if (allocated(history)) deallocate(history)
    allocate(history(0))
    loaded       = .true.
    loaded_file  = trim(filename)
    load_status  = READ_OK
    load_unknown = .false.
    if (len_trim(filename) == 0) return

    call read_segments(trim(filename), found, load_status, load_unknown)
    if (load_status == READ_OK) call keep_below(found, index_start, history)
  end subroutine nml_history_load



  !> Report what nml_history_load took over from the restart file
  subroutine report_load()
    if (.not. loaded) return
    if (len(loaded_file) == 0) then
      write(*,'(1x,a,i0,a)') 'nml_history: restart at step ', current%index, &
        ' from a binary restart file, which contains no namelist history'
      return
    end if
    select case (load_status)
    case (READ_NO_FILE)
      write(*,*) 'WARNING (nml_history): cannot read ', loaded_file, &
        ', the namelist history starts with this run.'
    case (READ_NO_HISTORY)
      write(*,*) 'nml_history: ', loaded_file, ' contains no namelist history,', &
        ' the history starts with this run.'
    case default
      write(*,'(1x,a,i0,3a,i0)') 'nml_history: carried over the namelists of ', size(history), &
        ' earlier run segment(s) from ', loaded_file, '; this run starts at step ', current%index
      if (load_unknown) write(*,*) 'WARNING (nml_history): ', loaded_file, &
        ' contains namelist entries in an unknown format, they are ignored.'
    end select
  end subroutine report_load



  !> Update the file  filename  (namelist.h5 in the run directory) at the start of the simulation:
  !! remove the entries that start at or after the current run segment (all of them for a new
  !! simulation), keep the earlier ones, add earlier segments that are only known from the
  !! restart file's history, and add the current run segment.
  subroutine nml_history_update_file(filename)
    character(len=*), intent(in) :: filename

#ifdef USE_HDF5
    type(t_nml_segment), allocatable :: existing(:), kept(:)
    integer(HID_T) :: file_id
    integer        :: status, ierr, i, n_removed
    logical        :: exists, unknown_format

    active = .true.        ! this is the simulation itself: write the history to restart files
    call report_load()
    if (.not. have_current) return
    if (.not. allocated(history)) allocate(history(0))   ! new simulation: no earlier segments

    ! --- Entries of the existing file that started before the current run segment
    allocate(kept(0))
    n_removed = 0
    inquire(file=trim(filename), exist=exists)
    if (exists) then
      call read_segments(trim(filename), existing, status, unknown_format)
      if (unknown_format) write(*,*) 'WARNING (nml_history): ', trim(filename), &
        ' contains namelist entries in an unknown format, they are removed.'
      if (status == READ_OK) then
        call keep_below(existing, current%index, kept)
        n_removed = size(existing) - size(kept)
      else
        write(*,*) 'WARNING (nml_history): ', trim(filename), &
          ' cannot be read or has an unknown format, it is replaced.'
      end if
    end if

    ! --- Add earlier run segments that are only known from the restart file
    do i = 1, size(history)
      if (.not. any(kept%index == history(i)%index)) kept = [kept, history(i)]
    end do
    call sort_segments(kept)

    ! --- Write the file anew
    call HDF5_create(trim(filename), file_id, ierr)
    if (ierr /= 0) then
      write(*,*) 'WARNING (nml_history): cannot create ', trim(filename)
      return
    end if
    call write_segments(file_id, [kept, current])
    call HDF5_close(file_id)

    write(*,'(1x,4a,i0,a,i0,a)') 'nml_history: ', trim(filename), ' updated: ', &
      'removed ', n_removed, ' later run segment(s), now contains ', size(kept)+1, ' run segment(s)'
#else
    active = .true.
    if (have_current) write(*,*) 'WARNING (nml_history): compiled without HDF5, ', trim(filename), &
      ' is not written'
#endif
  end subroutine nml_history_update_file



#ifdef USE_HDF5
  !> Write the namelist history (earlier segments and the current one) into the restart file,
  !! which must be open for writing and must not contain the group /namelist yet.
  subroutine nml_history_write(file_id)
    integer(HID_T), intent(in) :: file_id

    if ( (.not. active) .or. (.not. have_current) ) return
    if (.not. allocated(history)) allocate(history(0))
    call write_segments(file_id, [history, current])
  end subroutine nml_history_write
#endif



  !> Read all run segments stored in the HDF5 file  filename, sorted by start index.
  !! status: READ_OK, READ_NO_FILE (cannot be opened) or READ_NO_HISTORY (no group /namelist)
  !! unknown_format: the file contains segment groups that are not understood (they are skipped)
  subroutine read_segments(filename, segs, status, unknown_format)
    character(len=*),                 intent(in)  :: filename
    type(t_nml_segment), allocatable, intent(out) :: segs(:)
    integer,                          intent(out) :: status
    logical,                          intent(out) :: unknown_format

#ifdef USE_HDF5
    type(t_nml_segment), allocatable :: found(:)
    integer(HID_T)    :: file_id, group_id
    integer(SIZE_T)   :: name_size
    integer           :: ierr, storage_type, nlinks, max_corder, i, n_found, idx, ios
    character(len=64) :: name
    logical           :: exists
#endif

    allocate(segs(0))
    status         = READ_NO_FILE
    unknown_format = .false.
#ifdef USE_HDF5
    call HDF5_open(filename, file_id, ierr)
    if (ierr /= 0) return

    call h5lexists_f(file_id, ROOT_GROUP, exists, ierr)
    if ( (ierr /= 0) .or. (.not. exists) ) then
      status = READ_NO_HISTORY
      call HDF5_close(file_id)
      return
    end if
    status = READ_OK

    call h5gopen_f(file_id, ROOT_GROUP, group_id, ierr)
    call h5gget_info_f(group_id, storage_type, nlinks, max_corder, ierr)
    if (ierr /= 0) nlinks = 0
    deallocate(segs)
    allocate(segs(nlinks))
    n_found        = 0

    do i = 0, nlinks - 1
      name = ''
      call h5lget_name_by_idx_f(group_id, '.', H5_INDEX_NAME_F, H5_ITER_INC_F, int(i,kind=HSIZE_T), &
        name, ierr, name_size)
      if (ierr /= 0) cycle
      read(name, *, iostat=ios) idx
      if (ios /= 0) cycle                 ! not a run segment group

      call h5lexists_f(group_id, trim(name)//'/in1', exists, ierr)
      if ( (ierr /= 0) .or. (.not. exists) ) then
        unknown_format = .true.           ! e.g. written by the former C tool nml2h5
        cycle
      end if

      n_found = n_found + 1
      segs(n_found)%index = idx
      call HDF5_allocatable_char_reading(group_id, segs(n_found)%in1, trim(name)//'/in1')
      call h5lexists_f(group_id, trim(name)//'/date', exists, ierr)
      if ( (ierr == 0) .and. exists ) &
        call HDF5_allocatable_char_reading(group_id, segs(n_found)%date, trim(name)//'/date')
      if (.not. allocated(segs(n_found)%in1 )) segs(n_found)%in1  = ''
      if (.not. allocated(segs(n_found)%date)) segs(n_found)%date = 'unknown'
    end do

    call h5gclose_f(group_id, ierr)
    call HDF5_close(file_id)

    found = segs(1:n_found)
    call move_alloc(found, segs)
    call sort_segments(segs)
#endif
  end subroutine read_segments



  !> Return the segments of segs that started before index
  subroutine keep_below(segs, index, kept)
    type(t_nml_segment),              intent(in)  :: segs(:)
    integer,                          intent(in)  :: index
    type(t_nml_segment), allocatable, intent(out) :: kept(:)

    integer :: i, n

    allocate(kept(count(segs%index < index)))
    n = 0
    do i = 1, size(segs)
      if (segs(i)%index < index) then
        n = n + 1
        kept(n) = segs(i)
      end if
    end do
  end subroutine keep_below



  !> Sort run segments by start index (insertion sort, there are only a few segments)
  subroutine sort_segments(segs)
    type(t_nml_segment), intent(inout) :: segs(:)

    type(t_nml_segment) :: tmp
    integer :: i, j

    do i = 2, size(segs)
      tmp = segs(i)
      j   = i - 1
      do while (j >= 1)
        if (segs(j)%index <= tmp%index) exit
        segs(j+1) = segs(j)
        j = j - 1
      end do
      segs(j+1) = tmp
    end do
  end subroutine sort_segments



#ifdef USE_HDF5
  !> Write run segments as groups /namelist/<NNNNNN> into an HDF5 file open for writing
  subroutine write_segments(file_id, segs)
    integer(HID_T),      intent(in) :: file_id
    type(t_nml_segment), intent(in) :: segs(:)

    integer(HID_T) :: group_id
    integer        :: i, ierr

    call h5gcreate_f(file_id, ROOT_GROUP, group_id, ierr)
    if (ierr /= 0) then
      write(*,*) 'WARNING (nml_history): cannot create group /', ROOT_GROUP, ', no history written'
      return
    end if

    do i = 1, size(segs)
      call write_segment(group_id, segs(i))
    end do

    call h5gclose_f(group_id, ierr)
  end subroutine write_segments



  !> Write one run segment as group <NNNNNN> below group_id
  subroutine write_segment(group_id, seg)
    integer(HID_T),      intent(in) :: group_id
    type(t_nml_segment), intent(in) :: seg

    integer(HID_T)    :: seg_id
    integer           :: ierr
    character(len=16) :: name

    name = segment_name(seg%index)
    call h5gcreate_f(group_id, trim(name), seg_id, ierr)
    if (ierr /= 0) then
      write(*,*) 'WARNING (nml_history): cannot create group for segment ', trim(name)
      return
    end if
    call h5gclose_f(seg_id, ierr)

    if (allocated(seg%in1)) then
      if (len(seg%in1) > 0) call HDF5_char_saving(group_id, seg%in1, trim(name)//'/in1')
    end if
    if (allocated(seg%date)) then
      if (len(seg%date) > 0) call HDF5_char_saving(group_id, seg%date, trim(name)//'/date')
    end if
  end subroutine write_segment
#endif



  !> Group name of a run segment: the start index with at least six digits (as the restart file names)
  function segment_name(index) result(name)
    integer, intent(in) :: index
    character(len=16)   :: name

    if (index > 999999) then
      write(name, '(i0)') index
    else
      write(name, '(i6.6)') index
    end if
  end function segment_name



  !> Read one line of arbitrary length; ios = 0 on success, /= 0 at the end of the file or on error
  subroutine read_line(u, line, ios)
    use, intrinsic :: iso_fortran_env, only: iostat_eor, iostat_end
    integer,                       intent(in)  :: u
    character(len=:), allocatable, intent(out) :: line
    integer,                       intent(out) :: ios

    character(len=1024) :: buf
    integer             :: n

    line = ''
    do
      n = 0
      read(u, '(a)', advance='no', iostat=ios, size=n) buf
      if (ios > 0) return                          ! read error
      line = line // buf(1:n)
      if (ios == iostat_eor) then                  ! end of the line reached
        ios = 0
        return
      end if
      if (ios == iostat_end) then                  ! end of file
        if (len(line) > 0) ios = 0                 ! last line without newline character
        return
      end if
    end do
  end subroutine read_line

end module mod_nml_history
