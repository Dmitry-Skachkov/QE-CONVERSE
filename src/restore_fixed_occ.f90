!
! Copyright (C) 2026 QE-CONVERSE contributors
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!-----------------------------------------------------------------------
SUBROUTINE restore_fixed_occ()
  !-----------------------------------------------------------------------
  !! Restore fixed occupations (occupations='from_input', e.g. Delta-SCF)
  !! after read_file.
  !!
  !! read_file sets tfixed_occ=.true. from the XML, but the array f_inp
  !! (module fixed_occ) is only filled when pw.x reads its own input
  !! (OCCUPATIONS card). QE-CONVERSE redoes the SCF, and weights() then
  !! uses f_inp: without this routine it is unallocated.
  !!
  !! f_inp is rebuilt from the occupations stored in the XML:
  !! wg(ibnd,ik) = f(ibnd,ik) * wk(ik)  =>  f = wg/wk.
  !! Fixed occupations are k-independent in pw.x, so one k-point per
  !! spin channel is enough; pools are merged with mp_max.
  !
  USE kinds,        ONLY : DP
  USE io_global,    ONLY : stdout
  USE fixed_occ,    ONLY : tfixed_occ, f_inp
  USE klist,        ONLY : nks, wk, nelec
  USE lsda_mod,     ONLY : nspin, isk
  USE wvfct,        ONLY : nbnd, wg
  USE mp,           ONLY : mp_max
  USE mp_pools,     ONLY : inter_pool_comm
  !
  IMPLICIT NONE
  !
  INTEGER  :: ik, is, nspin_occ
  REAL(DP) :: ftot
  REAL(DP), PARAMETER :: eps = 1.0d-6
  !
  IF ( .NOT. tfixed_occ ) RETURN
  IF ( ALLOCATED(f_inp) ) RETURN
  !
  ! pw.x: f_inp(nbnd,1) for nspin=1, f_inp(nbnd,nspin) otherwise
  nspin_occ = MERGE(1, nspin, nspin == 1)
  IF ( nspin == 4 ) CALL errore('restore_fixed_occ', &
       'fixed occupations with noncollinear spin not supported', 1)
  !
  ALLOCATE( f_inp(nbnd, nspin_occ) )
  f_inp(:,:) = -1.0_DP
  !
  DO ik = 1, nks
     IF ( wk(ik) <= 0.0_DP ) CYCLE
     is = MERGE(1, isk(ik), nspin == 1)
     IF ( ALL(f_inp(:,is) < 0.0_DP) ) THEN
        f_inp(:,is) = wg(:,ik) / wk(ik)
        ! weights() halves wg for nspin=1: f_inp is 0..2 there
        IF ( nspin == 1 ) f_inp(:,is) = 2.0_DP * f_inp(:,is)
     ENDIF
  ENDDO
  !
  ! mp_max has no rank-2 real version: reduce one spin column at a time
  DO is = 1, nspin_occ
     CALL mp_max( f_inp(:,is), inter_pool_comm )
  ENDDO
  !
  IF ( ANY(f_inp < 0.0_DP) ) CALL errore('restore_fixed_occ', &
       'could not recover occupations of every spin channel', 1)
  !
  ! clean round-off from the XML
  WHERE ( ABS(f_inp) < eps ) f_inp = 0.0_DP
  !
  ftot = SUM(f_inp)
  WRITE(stdout,'(/,5X,"Fixed occupations (from_input) restored from XML")')
  DO is = 1, nspin_occ
     WRITE(stdout,'(5X,"  spin ",I1,": N = ",F12.6, &
          &       ",  partially occupied bands:")') is, SUM(f_inp(:,is))
     DO ik = 1, nbnd
        IF ( f_inp(ik,is) > eps .AND. f_inp(ik,is) < 1.0_DP - eps &
             .AND. nspin /= 1 ) &
           WRITE(stdout,'(9X,"band ",I6,"  f = ",F10.6)') ik, f_inp(ik,is)
     ENDDO
  ENDDO
  !
  IF ( ABS(ftot - nelec) > 1.0d-4 ) THEN
     WRITE(stdout,'(5X,"sum(f) = ",F14.6,"  nelec = ",F14.6)') ftot, nelec
     CALL errore('restore_fixed_occ', 'restored occupations do not sum to nelec', 1)
  ENDIF
  !
END SUBROUTINE restore_fixed_occ
