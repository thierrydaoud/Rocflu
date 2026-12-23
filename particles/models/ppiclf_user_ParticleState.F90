#include "PPICLF_USER.h"
#include "PPICLF_STD.h"
      module ppiclf_user_ParticleState_mod
      use ModDataTypes, only: RFREAL
      use ppiclf_op, only: ppiclf_exittr
      contains
!-----------------------------------------------------------------------
!
! Gas and slip quantities at one particle, shared by the models.
!
!-----------------------------------------------------------------------
!
! Gas and slip quantities at particle i, shared by the models
! (/RFLU_user/)
!
!-----------------------------------------------------------------------
      subroutine ppiclf_user_ParticleState(i)
      use ppiclf_data
!
      use particle_globals
      implicit none
!
!
      integer, intent(in) :: i
      real(RFREAL) temp
!
      if (rmu_flag==rmu_fixed_param) then
         rmu = rmu_ref
      elseif (rmu_flag==rmu_suth_param) then
         ! Sutherland law
         temp = ppiclf_rprop(PPICLF_R_JTG,i)
         rmu  = rmu_ref*sqrt(temp/tref)&
     &             *(1.0d0+suth/tref)/(1.0d0+suth/temp)
      else
         call ppiclf_exittr('Unknown viscosity law$', 0.0d0, 0)
      endif
      rkappa = rcp_fluid*rmu/rpr

      rhop   = ppiclf_rprop(PPICLF_R_JRHOP,i)
      dp     = ppiclf_rprop(PPICLF_R_JDP,i)
      rmass  = ppiclf_rprop(PPICLF_R_JVOLP,i)*rhop

      rhof   = ppiclf_rprop(PPICLF_R_JRHOG,i)
      asndf  = ppiclf_rprop(PPICLF_R_JCS,i)
      rnu    = rmu/rhof

      ! Volume fractions, capped so that phi_p <= 0.62
      rphip  = min(ppiclf_rprop(PPICLF_R_JPHIP,i),0.62d0)
      rphif  = 1.0d0-rphip

      ! Slip velocity, Reynolds and Mach numbers
      vx     = ppiclf_rprop(PPICLF_R_JUX,i) - ppiclf_y(PPICLF_JVX,i)
      vy     = ppiclf_rprop(PPICLF_R_JUY,i) - ppiclf_y(PPICLF_JVY,i)
      vz     = ppiclf_rprop(PPICLF_R_JUZ,i) - ppiclf_y(PPICLF_JVZ,i)
      vmag   = sqrt(vx*vx + vy*vy + vz*vz)
      rep    = vmag*dp*rhof/rmu
      rem    = (1.0d0-rphip)*rep
      rmachp = vmag/asndf

      return
      end
      end module ppiclf_user_ParticleState_mod
