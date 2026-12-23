#include "PPICLF_USER.h"
#include "PPICLF_STD.h"
      module ppiclf_slot_registry
      use ppiclf_op, only: ppiclf_exittr
      contains
!-----------------------------------------------------------------------
!
! Slot registration: the ghost, interpolated and restart rprop slots
! (from ppiclf_user_Layout) and the output fields (from
! ppiclf_user_OutputFields).
!
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_solve_AddInterpSlot(jp)
      use ppiclf_data
!
! Called from ppiclf_user_Layout, after ppiclf_lrp is set: rprop slot
! jp is interpolated from the gas every stage. The fluid solver hands
! the field over with ppiclf_solve_InterpFieldUser(jp, field).
! jp = 0 is a slot this build does not have (PPICLF_LAYOUT.h): ignored.
!
      use particle_globals
      IMPLICIT NONE
!
!
      INTEGER, intent(in) :: jp
      INTEGER k
!
      IF(jp .EQ. 0) RETURN
      IF(jp .LT. 0 .OR. jp .GT. ppiclf_lrp)&
     &   CALL ppiclf_exittr('Interpolated slot outside rprop$',0.0d0,jp)
      IF(.NOT. ALLOCATED(ppiclf_int_slots))&
     &   ALLOCATE(ppiclf_int_slots(ppiclf_lrp))
      DO k=1,ppiclf_lrp_int
        IF(ppiclf_int_slots(k) .EQ. jp)&
     &    CALL ppiclf_exittr('Interpolated slot listed twice$',0.0d0,jp)
      END DO
      ppiclf_lrp_int = ppiclf_lrp_int + 1
      ppiclf_int_slots(ppiclf_lrp_int) = jp

      RETURN
      END
!-----------------------------------------------------------------------
! An rprop slot a restart needs (ppiclf_user_Layout): saved in the
! particle dump (ppiclf_io_WriteRestart). A slot of a group not built
! (0) is skipped.
      SUBROUTINE ppiclf_solve_AddRestartSlot(jp)
      use ppiclf_data
!
      use particle_globals
      IMPLICIT NONE
!
!
      INTEGER, intent(in) :: jp
      INTEGER k
!
      IF(jp .EQ. 0) RETURN
      IF(jp .LT. 0 .OR. jp .GT. ppiclf_lrp)&
     &   CALL ppiclf_exittr('Restart slot outside rprop$',0.0d0,jp)
      IF(.NOT. ALLOCATED(ppiclf_restart_slots))&
     &   ALLOCATE(ppiclf_restart_slots(ppiclf_lrp))
      DO k=1,ppiclf_lrp_restart
        IF(ppiclf_restart_slots(k) .EQ. jp)&
     &    CALL ppiclf_exittr('Restart slot listed twice$',0.0d0,jp)
      END DO
      ppiclf_lrp_restart = ppiclf_lrp_restart + 1
      ppiclf_restart_slots(ppiclf_lrp_restart) = jp

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_solve_AddGhostSlot(jp)
      use ppiclf_data
!
! Called from ppiclf_user_Layout, after ppiclf_lrp is set: rprop slot
! jp is sent with ghost particles, because the neighbour routine
! (ppiclf_user_EvalNearestNeighbor) reads it from the neighbour
! (rpropj). A ghost's other rprop slots are zero in that routine.
! jp = 0 is a slot this build does not have (PPICLF_LAYOUT.h): ignored.
!
      use particle_globals
      IMPLICIT NONE
!
!
      INTEGER, intent(in) :: jp
      INTEGER k
!
      IF(jp .EQ. 0) RETURN
      IF(jp .LT. 0 .OR. jp .GT. ppiclf_lrp)&
     &   CALL ppiclf_exittr('Ghost slot outside rprop$',0.0d0,jp)
      IF(.NOT. ALLOCATED(ppiclf_ghost_slots))&
     &   ALLOCATE(ppiclf_ghost_slots(ppiclf_lrp))
      DO k=1,ppiclf_lrp_ghost
        IF(ppiclf_ghost_slots(k) .EQ. jp)&
     &    CALL ppiclf_exittr('Ghost slot listed twice$',0.0d0,jp)
      END DO
      ppiclf_lrp_ghost = ppiclf_lrp_ghost + 1
      ppiclf_ghost_slots(ppiclf_lrp_ghost) = jp

      RETURN
      END
!-----------------------------------------------------------------------
      subroutine ppiclf_io_AddOutputField(isource,islot,fname)
!
! Appends one field to the particle output (par*.vtu): slot islot of
! ppiclf_y (isource = PPICLF_OUT_Y), ppiclf_rprop (PPICLF_OUT_RPROP)
! or ppiclf_iprop (PPICLF_OUT_TAG), written under the name fname.
! Called from ppiclf_user_OutputFields. Slot 0 of y or rprop is a slot
! this build does not have (PPICLF_LAYOUT.h): the field is left out.
!
      use ppiclf_data
!
      use particle_globals
      implicit none
!
!
! Input:
!
      integer, intent(in) :: isource
      integer, intent(in) :: islot
      character (len = *), intent(in) :: fname
!
! Internal:
!
      integer k, nslot
!
      if (islot .eq. 0 .and. isource .ne. PPICLF_OUT_TAG) return
      if (ppiclf_nout .ge. ppiclf_max_out) call ppiclf_exittr(&
     &   'AddOutputField: too many output fields$',0.0d0,ppiclf_nout)

      if (isource .eq. PPICLF_OUT_Y) then
         nslot = ppiclf_lrs
      elseif (isource .eq. PPICLF_OUT_RPROP) then
         nslot = ppiclf_lrp
      elseif (isource .eq. PPICLF_OUT_TAG) then
         nslot = PPICLF_LIP
      else
         call ppiclf_exittr('AddOutputField: unknown source$',0.0d0,&
     &                      isource)
      endif
      if (islot .lt. 1 .or. islot .gt. nslot) call ppiclf_exittr(&
     &   'AddOutputField: slot out of range$',0.0d0,islot)

      if (len_trim(fname) .lt. 1 .or. len_trim(fname) .gt.&
     &    len(ppiclf_out_name(1))) call ppiclf_exittr(&
     &   'AddOutputField: empty or too long name$',0.0d0,islot)
      do k=1,ppiclf_nout
         if (ppiclf_out_name(k) .eq. fname) call ppiclf_exittr(&
     &      'AddOutputField: name used twice$',0.0d0,k)
      enddo

      ppiclf_nout = ppiclf_nout + 1
      ppiclf_out_source(ppiclf_nout) = isource
      ppiclf_out_slot(ppiclf_nout)   = islot
      ppiclf_out_name(ppiclf_nout)   = fname

      return
      end
      end module ppiclf_slot_registry
