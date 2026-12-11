subroutine runtable
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Write the run table: atoms and activity per nuclide state and output time, as CSV
!
! Revision    Date      Author      Quality  Description
! ======================================================
!    1     2026-12-11   StandardX               Original code
!-----------------------------------------------------------------------------------------------------------------------------------
!
! The file inventory.csv has one row per nuclide state per output time, with the columns
!   target_A     mass number of the target isotope the row comes from
!   Z, A, state  the nuclide and its state: g, m or n, or empty for the whole nuclide when its states are not split
!   kind         target_remaining for the target's own remaining atoms, produced for everything else
!   time_s       time since the start of irradiation [s]
!   atoms        number of atoms
!   activity_Bq  activity [Bq]
!
! A nuclide with isomeric states has a row per state and none for their sum. A nuclide whose states are not split
! (no isomers in the data, or the target's own remaining atoms) has a single row with an empty state. Whether the
! states are split is decided per target isotope (Nisomer is reset by reactionrates), so for a natural target a
! nuclide can have state rows from one target isotope and an empty-state row from another.
! States of the target nuclide made by the beam or by decay are produced rows of their own, apart from the
! target_remaining row: kind is part of what identifies a row.
! For a natural or enriched target, each target isotope's calculation appends its rows weighted by its abundance,
! so summing a nuclide's rows over target_A gives the merged result that natural.f90 writes.
! The atoms and activities are held in single precision: 9 significant digits reproduce them exactly.
!
! *** Use data from other modules
  use A0_isotopia_mod
!
! *** Declaration of local data
!
  implicit none
  character(len=1), parameter :: statechar(-1:2) = (/ ' ', 'g', 'm', 'n' /) ! state per isomer counter (blank: not split)
  character(len=16) :: rowkind ! target_remaining or produced
  integer           :: ia    ! mass number of nuclide
  integer           :: is    ! isotope counter: -1=total, 0=ground state 1=isomer
  integer           :: it    ! counter for time points
  integer           :: iz    ! charge number of nuclide
  real(sgl)         :: abundance ! abundance of the target isotope (1 for a single-isotope target)
  real(dbl)         :: time      ! time since the start of irradiation [s]
!
! ******************** Open the file ***********************************
!
! The first (or only) target isotope starts the file, the others of a natural target append to it.
!
  if (iso == 1) then
    open (unit = 1, file = 'inventory.csv', status = 'replace')
    write(1, '(a)') 'target_A,Z,A,state,kind,time_s,atoms,activity_Bq'
  else
    open (unit = 1, file = 'inventory.csv', status = 'old', position = 'append')
  endif
  abundance = 1.
  if (flagnatural) abundance = abun(iso)
!
! ******************** Rows ********************************************
!
  do iz = Zcomp + 1, Zcomp + 1 - Zdepth, -1
    do ia = Acomp, Acomp - Adepth, -1
      do is = -1, Nisomer(iz, ia)
        if ( .not. Yexist(iz, ia, is)) cycle
        if (iz == Ztarget .and. ia == Atarget .and. is == -1) then
          rowkind = 'target_remaining'
        else
          if (is == -1 .and. Nisomer(iz, ia) >= 0) cycle
          rowkind = 'produced'
        endif
        do it = 1, Nout
!
! The times are computed from the whole-second input times rather than taken from the single-precision Tgrid,
! so the end of irradiation is written as exactly the irradiation time (for times below 2^24 s, about 194 days,
! which single precision holds exactly).
!
          if (it <= Ntime) then
            time = dble(Tir) * it / Ntime
          else
            time = dble(Tir) + dble(Tco) * (it - Ntime) / (numtime - Ntime)
          endif
          write(1, '(i0, 2(",", i0), 2(",", a), 3(",", a))') Atarget, iz, ia, trim(statechar(is)), trim(rowkind), &
 &          trim(num(time)), trim(num(dble(abundance * Niso(iz, ia, is, it)))), &
 &          trim(num(dble(abundance * activity(iz, ia, is, it))))
        enddo
      enddo
    enddo
  enddo
  close (unit = 1)
  return
contains
!
! A number with 9 significant digits and no padding
!
  function num(x)
    real(dbl), intent(in) :: x
    character(len=15)     :: num
    write(num, '(es15.8)') x
    num = adjustl(num)
  end function num
end subroutine runtable
