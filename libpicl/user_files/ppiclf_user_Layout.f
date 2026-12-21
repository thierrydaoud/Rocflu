!-----------------------------------------------------------------------
!
! Field layout of a run: how many entries each particle carries in y
! and rprop, how many gas fields are interpolated to the particles and
! how many particle fields are projected to the gas, and which rprop
! slots are interpolated or sent with ghost particles.
!
! Called once by ppiclf_solve_InitLayout, after the PICL flags of the
! input file are set (/RFLU_ppiclF/, PPICLF_USER_COMMON.h) and before
! any particle array is allocated. The slot numbers are the PPICLF_J*,
! PPICLF_R_* and PPICLF_P_* names of PPICLF_USER.h.
!
!   ppiclf_lrs     : y, y1, ydot, ydotc
!   ppiclf_lrp     : rprop
!   ppiclf_lrp_pro : projected fields (PPICLF_P_*)
!   ppiclf_solve_AddInterpSlot(jp): rprop slot jp is interpolated from
!       the gas every stage; rocpicl/PICL_Runge*.F90 hands it over
!       with ppiclf_solve_InterpFieldUser(jp, field). A slot that is not
!       listed is not interpolated and stays zero: list every slot a
!       model that is on reads.
!   A slot this build does not have is 0 (PPICLF_LAYOUT.h); the Add*Slot
!   routines and ppiclf_io_AddOutputField ignore it.
!   ppiclf_solve_AddGhostSlot(jp): rprop slot jp is sent with ghost
!       particles, because ppiclf_user_EvalNearestNeighbor reads it
!       from the neighbour (rpropj)
!
!-----------------------------------------------------------------------
      subroutine ppiclf_user_Layout
      use ppiclf_data
!
      implicit none
!
      include "PPICLF"
!
      integer*4 jp
!
! Sizes: the slots this build has (PPICLF_LAYOUT.h, from
! ppiclf_slots.txt and the case the build is for)
      ppiclf_lrs = PPICLF_NSLOTS_Y
      ppiclf_lrp = PPICLF_NSLOTS_RPROP
!
! Projected fields: volume fraction, force and energy feedback, and the
! fields the probes read (PPICLF_P_JPHIPD to PPICLF_P_JPHIPT); the
! pseudo-turbulence stresses and heat flux only with PSEUDOTURB
!
      if (pseudoTurb_flag .gt. 0) then
         ppiclf_lrp_pro = PPICLF_NSLOTS_PRO
      else
         ppiclf_lrp_pro = PPICLF_P_JPHIPT
      endif
!
! Gas at the particle, interpolated every stage. Only the fields a model
! that is on reads; Rocflu hands over all of them and ppiclF ignores the
! others (ppiclf_solve_InterpFieldUser).
!
!     read by the drag, heat transfer and every other model
      call ppiclf_solve_AddInterpSlot(PPICLF_R_JRHOG)
      call ppiclf_solve_AddInterpSlot(PPICLF_R_JPHIP)
      call ppiclf_solve_AddInterpSlot(PPICLF_R_JUX)
      call ppiclf_solve_AddInterpSlot(PPICLF_R_JUY)
      call ppiclf_solve_AddInterpSlot(PPICLF_R_JUZ)
      call ppiclf_solve_AddInterpSlot(PPICLF_R_JCS)
      call ppiclf_solve_AddInterpSlot(PPICLF_R_JTG)
!     pressure gradient: pressure-gradient force, Parmar added mass
      if (pg_flag .eq. 1 .or. am_flag .eq. 1) then
         do jp = PPICLF_R_JDPDX, PPICLF_R_JDPDZ
            call ppiclf_solve_AddInterpSlot(jp)
         end do
      endif
!     Du/Dt, d(rho phi_g)/dt, grad(rho phi_g), grad(rho): added mass
!     and viscous unsteady force
      if (am_flag .ge. 1 .or. ViscousUnsteady_flag .ge. 1) then
         do jp = PPICLF_R_JDUDTX, PPICLF_R_JDPHIRHODZ
            call ppiclf_solve_AddInterpSlot(jp)
         end do
         do jp = PPICLF_R_JDRHODX, PPICLF_R_JDRHODZ
            call ppiclf_solve_AddInterpSlot(jp)
         end do
      endif
!     vorticity and its substantial derivative: torque and lift
!     (COLLISIONS 2 and above)
      if (collisional_flag .ge. 2) then
         do jp = PPICLF_R_JVORX, PPICLF_R_JVORZ
            call ppiclf_solve_AddInterpSlot(jp)
         end do
         do jp = PPICLF_R_JDVORDTX, PPICLF_R_JDVORDTZ
            call ppiclf_solve_AddInterpSlot(jp)
         end do
      endif
!     divergence of the viscous stress: pressure-gradient force with
!     the Navier-Stokes flow model
      if (pg_flag .eq. 1 .and. flow_model .eq. 1) then
         do jp = PPICLF_R_JDIVTAUX, PPICLF_R_JDIVTAUZ
            call ppiclf_solve_AddInterpSlot(jp)
         end do
      endif
!
! Read from the neighbour by the collision and binary added-mass
! models
!
      call ppiclf_solve_AddGhostSlot(PPICLF_R_JDP)
      call ppiclf_solve_AddGhostSlot(PPICLF_R_JRHOP)
      call ppiclf_solve_AddGhostSlot(PPICLF_R_JVOLP)
      call ppiclf_solve_AddGhostSlot(PPICLF_R_WDOTX)
      call ppiclf_solve_AddGhostSlot(PPICLF_R_WDOTY)
      call ppiclf_solve_AddGhostSlot(PPICLF_R_WDOTZ)

! What a restart needs (saved in the particle dump, with the slots of
! the particle output): the properties and the state carried from step
! to step. The gas values at the particle are interpolated again before
! every stage. Slots of groups not built are 0 and skipped.
      do jp = PPICLF_R_JRHOP, PPICLF_R_JSPL
         call ppiclf_solve_AddRestartSlot(jp)
      end do
      call ppiclf_solve_AddRestartSlot(PPICLF_R_FLUCTFX)
      call ppiclf_solve_AddRestartSlot(PPICLF_R_FLUCTFY)
      call ppiclf_solve_AddRestartSlot(PPICLF_R_FLUCTFZ)
      call ppiclf_solve_AddRestartSlot(PPICLF_R_SEED)
      call ppiclf_solve_AddRestartSlot(PPICLF_R_XIPAR)
      call ppiclf_solve_AddRestartSlot(PPICLF_R_XIPERP)
      call ppiclf_solve_AddRestartSlot(PPICLF_R_XIT)
      call ppiclf_solve_AddRestartSlot(PPICLF_R_WDOTX)
      call ppiclf_solve_AddRestartSlot(PPICLF_R_WDOTY)
      call ppiclf_solve_AddRestartSlot(PPICLF_R_WDOTZ)

      return
      end
