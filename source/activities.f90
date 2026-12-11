subroutine activities
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose: Calculate activity
!
! Revision    Date      Author      Quality  Description
! ======================================================
!    1     2026-07-09   A.J. Koning    A     Original code
!-----------------------------------------------------------------------------------------------------------------------------------
!
! *** Use data from other modules
  use A0_isotopia_mod
!
!              sgl, &                             ! single precision kind
!              dbl                                ! double precision kind
!              activity, &                        ! activity of produced isotope in MBq
!              Atarget, &                         ! mass number of target nucleus
!              daysec, &                          ! number of seconds in a day
!              hoursec, &                         ! number of seconds in an hour
!              Niso, &                            ! number of isotopes produced after irradiation
!              Nisorel, &                         ! fraction of number of produced isotopes per ele
!              Nisotot, &                         ! number of elemental isotopes produced after irr
!              N_0, &                             ! number of original target atoms
!              Ntime, &                           ! number of time points
!              nuc, &                             ! symbol of nucleus
!              numtime, &                         ! number of time points
!              radiounit, &                       ! unit for radioactivity: Bq, kBq, MBq, Gbq, mCi,
!              rtyp, &                            ! type of beta decay, beta - : 1 , beta + : 2 (from ENDF format)
!              Tco, &                             ! cooling time per unit
!              Tmax, &                            ! irradiation time with maximal yield
!              Tmaxactivity, &                    ! time of maximum activity of produced isoto
!              Tp, &                              ! irradiation time with maximal yield per time unit
!              yearsec, &                         ! number of seconds in a year
!              yield, &                           ! yield of produced isotope in MBq / (mA.h)
!              Ztarget                            ! charge number of target nucleus
!
! *** Declaration of local data
!
  implicit none
  integer   :: ia      ! mass number from abundance table
  integer   :: is      ! isotope counter: -1=total, 0=ground state 1=isomer
  integer   :: it      ! counter for tritons
  integer   :: iz      ! charge number of residual nucleus
  real(sgl) :: acmax   ! maximum activity
  real(sgl) :: activity_factor
!
! Calculate activities from decay constants and number of nuclides
!
  if (k0 <= 1) then
    activity_factor = M_target
  else
    activity_factor = Ibeam
  endif
  activity = 0.
  yield = 0.
  specactivity = 0.
  if (iso == 1) then
    Nisonat=0.
    activitynat=0.
    specactivitynat=0.
    yieldnat=0.
    Nisorelnat=0.
    Nisototnat=0.
    reaction_ratenat=0.
  endif
  do iz = Zcomp + 1, Zcomp + 1 - Zdepth, -1
    do ia = Acomp, Acomp - Adepth, -1
      do is = -1, Nisomer(iz, ia)
        do it = 1, numtime
          activity(iz, ia, is, it) = dble(lambda(iz, ia, is)) * Niso(iz, ia, is, it)
        enddo
        do it = 1, Ntime
          yield(iz, ia, is, it) = max( (activity(iz, ia, is, it) - activity(iz, ia, is, it - 1)) / &
 &          (activity_factor * dble(Tgrid(it) - Tgrid(it - 1))), 0.)
        enddo
      enddo
    enddo
  enddo
!
! The total of a nuclide with isomeric states is the sum of its states (see equations.f90): each state decays with
! its own decay constant, so the activity and yield of the total are the sums over the states.
!
  do iz = Zcomp + 1, Zcomp + 1 - Zdepth, -1
    do ia = Acomp, Acomp - Adepth, -1
      if (Nisomer(iz, ia) < 0) cycle
      if (iz == Ztarget .and. ia == Atarget) cycle
      do it = 1, numtime
        activity(iz, ia, -1, it) = 0.
        yield(iz, ia, -1, it) = 0.
        do is = 0, Nisomer(iz, ia)
          activity(iz, ia, -1, it) = activity(iz, ia, -1, it) + activity(iz, ia, is, it)
          yield(iz, ia, -1, it) = yield(iz, ia, -1, it) + yield(iz, ia, is, it)
        enddo
      enddo
    enddo
  enddo
  do iz = Zcomp + 1, Zcomp + 1 - Zdepth, -1
    do ia = Acomp, Acomp - Adepth, -1
      do is = -1, Nisomer(iz, ia)
        acmax = 0.
        do it = 1, numtime
          if (activity(iz, ia, is, it) > acmax) then
            Tmaxactivity(iz, ia, is) = it
            acmax = activity(iz, ia, is, it)
          endif
          specactivity(iz, ia, is, it) = activity(iz, ia, is, it) / M_target
        enddo
      enddo
    enddo
  enddo
  if (flagnatural) then
    do iz = Zcomp + 1, Zcomp + 1 - Zdepth, -1
      do ia = Acomp, Acomp - Adepth, -1
        do is = -1, Nisomer(iz, ia)
          do it = 1, numtime
            activitynat(iz, ia, is, it) = activitynat(iz, ia, is, it) + abun(iso) * activity(iz, ia, is, it)
            specactivitynat(iz, ia, is, it) = specactivitynat(iz, ia, is, it) + abun(iso) * specactivity(iz, ia, is, it)
            yieldnat(iz, ia, is, it) = yieldnat(iz, ia, is, it) + abun(iso) * yield(iz, ia, is, it)
            Nisonat(iz, ia, is, it) = Nisonat(iz, ia, is, it) + abun(iso) * Niso(iz, ia, is, it)
!
! A nuclide with isomeric states is counted once, through its states, as for Nisotot in equations.f90.
!
            if (is == -1 .and. Nisomer(iz, ia) >= 0 .and. .not. (iz == Ztarget .and. ia == Atarget)) cycle
            Nisototnat(iz, it) = Nisototnat(iz, it) + abun(iso) * Niso(iz, ia, is, it)
          enddo
          reaction_ratenat(iz, ia, is) = reaction_ratenat(iz, ia, is) + abun(iso) * reaction_rate(iz, ia, is)
        enddo
      enddo
    enddo
!
! Once, after the last target isotope: the fractions need Nisototnat summed over every nuclide and target isotope.
!
    if (iso == isonum) then
      do iz = Zcomp + 1, Zcomp + 1 - Zdepth, -1
        do it = 1, numtime
          Nelrel(iz, it) = Nisototnat(iz, it) / N_0_nat
          if (Nisototnat(iz, it) == 0.) cycle
          do ia = Acomp, Acomp - Adepth, -1
!
! Every isomer slot: an earlier target isotope may have produced more states than Nisomer now holds.
!
            do is = -1, numisom
              Nisorelnat(iz, ia, is, it) = Nisonat(iz, ia, is, it) / Nisototnat(iz, it)
            enddo
          enddo
        enddo
      enddo
    endif
  endif
  return
end subroutine activities
! Copyright A.J. Koning 2026
