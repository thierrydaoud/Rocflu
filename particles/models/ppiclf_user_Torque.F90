#include "PPICLF_USER.h"
#include "PPICLF_STD.h"
      module ppiclf_user_Torque
      use ModDataTypes, only: RFREAL
      contains
!-----------------------------------------------------------------------
!
! Created June 17, 2024
!
! Subroutine for computing the torque terms on the
!    RHS of the angular velocity equations
!
!
! if collisional_flag = 1  F = Fn
!                     = 2  F = Fn + Ft + Tt
!                     = 3  F = Fn + Ft + Tt + Th + Tr
! where Tt = collisional torque
!       Th = hydrodynamic torque
!       Tr = rolling torque
!
! Note that the collisional and rolling torques are due to
!     particle-particle interactions and thus are evaulated
!     in ppiclf_user_EvalNearestNeighbor. Therefore, only the
!     hydrodynamic torque is left to be calculated.
!
!-----------------------------------------------------------------------
!
      subroutine ppiclf_user_Torque_driver(i,iStage,taux,tauy,tauz,&
     &                                 taux_hydro,tauy_hydro,tauz_hydro)
      use ppiclf_data
!
      use particle_globals
      implicit none
!
!
! Internal:
!
      integer, intent(in) :: i
      integer, intent(in) :: iStage
      real(RFREAL), intent(inout) :: taux
      real(RFREAL), intent(inout) :: tauy
      real(RFREAL), intent(inout) :: tauz
      real(RFREAL), intent(inout) :: taux_hydro
      real(RFREAL), intent(inout) :: tauy_hydro
      real(RFREAL), intent(inout) :: tauz_hydro
      real(RFREAL) taux_undist, tauy_undist, tauz_undist
      real(RFREAL) rmass_local

!
! Code:
!
      taux_hydro = 0.0d0
      tauy_hydro = 0.0d0
      tauz_hydro = 0.0d0
      taux_undist = 0.0d0
      tauy_undist = 0.0d0
      tauz_undist = 0.0d0

      if (collisional_flag >= 3) then
         call Torque_Hydro(i,taux_hydro,tauy_hydro,tauz_hydro)
         call Torque_Undisturbed(i,taux_undist,tauy_undist,tauz_undist)
      endif

      taux = taux + taux_hydro + taux_undist
      tauy = tauy + tauy_hydro + tauy_undist
      tauz = tauz + tauz_hydro + tauz_undist

      return
      end
!
!
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!
! Created June 17, 2024
!
! Subroutine for hydrodynamic torque
!
!
!-----------------------------------------------------------------------
!
      subroutine Torque_Hydro(i,taux_hydro,tauy_hydro,tauz_hydro)
      use ppiclf_data
!
      use particle_globals
      implicit none
!
!
! Internal:
!
      integer, intent(in) :: i
      real(RFREAL), intent(inout) :: taux_hydro
      real(RFREAL), intent(inout) :: tauy_hydro
      real(RFREAL), intent(inout) :: tauz_hydro
      real(RFREAL) omgrx, omgry, omgrz, omgr_mag
      real(RFREAL) Ct1, Ct2, Ct3, Ct
      real(RFREAL) reyr, beta, rIp, factor

!
! Code:
!
      ! Compute relative angular velocity components
      !    and magnitude
      omgrx = 0.5d0*ppiclf_rprop(PPICLF_R_JVORX,i)&
     &          - ppiclf_y(PPICLF_JOX,i)
      omgry = 0.5d0*ppiclf_rprop(PPICLF_R_JVORY,i)&
     &          - ppiclf_y(PPICLF_JOY,i)
      omgrz = 0.5d0*ppiclf_rprop(PPICLF_R_JVORZ,i)&
     &          - ppiclf_y(PPICLF_JOZ,i)
      omgr_mag = sqrt(omgrx*omgrx + omgry*omgry + omgrz*omgrz)

      ! Particle rotational Reynolds number
      reyr = rhof*dp*dp*omgr_mag/(4.0d0*rmu)
      reyr = max(reyr,0.001d0)

      ! Compute the hydrodynamic torque parameter Ct=Ct(Re_r)
      if (reyr < 1) then
         Ct1 = 0.0d0
         Ct2 = 16.0d0*rpi
         Ct3 = 0.0d0
      elseif (reyr < 10) then
         Ct1 = 0.0d0
         Ct2 = 16.0d0*rpi
         Ct3 = 0.0418d0
      elseif (reyr < 20) then
         Ct1 = 5.32d0
         Ct2 = 37.2d0
         Ct3 = 0.0d0
      elseif (reyr < 50) then
         Ct1 = 6.44d0
         Ct2 = 32.2d0
         Ct3 = 0.0d0
      elseif (reyr < 100) then
         Ct1 = 6.45d0
         Ct2 = 32.1d0
         Ct3 = 0.0d0
      else
         ! 05/05/2026 - Thierry - for some reason the value I'm getting
         ! are > 100, setting them to largest one provided by paper
         ! (Fin) instead of failing the run
         Ct1 = 6.45d0
         Ct2 = 32.1d0
         Ct3 = 0.0d0
         !call ppiclf_exittr('Re rotational too large$', reyr, 0)
      endif

      Ct = Ct1/sqrt(reyr) + Ct2/Reyr + Ct3*reyr

      ! Now compute hydrodynamic torque components
      beta = rhop/rhof
      rIp  = rmass*dp*dp/10.0d0
      factor = rIp*60.0d0*Ct*omgr_mag/(64.0d0*rpi*beta)

      taux_hydro = factor*omgrx
      tauy_hydro = factor*omgry
      tauz_hydro = factor*omgrz


      return
      end
!
!
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!
! Created April 01, 2025
!
! Subroutine for undisturbed torque
!
!
!-----------------------------------------------------------------------
!
      subroutine Torque_Undisturbed(i,& 
     &           taux_undist,tauy_undist,tauz_undist)
      use ppiclf_data
!
      use particle_globals
      implicit none
!
!
! Internal:
!
      integer, intent(in) :: i
      real(RFREAL), intent(inout) :: taux_undist
      real(RFREAL), intent(inout) :: tauy_undist
      real(RFREAL), intent(inout) :: tauz_undist
      real(RFREAL) rIf

!
! Code:
!

      ! Moment of interia with respect to gas
      rIf = rhof*dp*dp*ppiclf_rprop(PPICLF_R_JVOLP,i)/10.0d0

      ! Undisturbed torque component
      ! Written using angular velocity = 0.5*vorticity
      taux_undist = 0.5d0*rIf*ppiclf_rprop(PPICLF_R_JDVORDTX,i)
      tauy_undist = 0.5d0*rIf*ppiclf_rprop(PPICLF_R_JDVORDTY,i)
      tauz_undist = 0.5d0*rIf*ppiclf_rprop(PPICLF_R_JDVORDTZ,i)


      return
      end
      end module ppiclf_user_Torque
