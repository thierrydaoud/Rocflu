!-----------------------------------------------------------------------
! Per-particle values shared between the model routines of one particle
! (set in ppiclf_user_SetYdot, read by the force and heat models), and
! the work values of the fluctuation and added-mass models.
!-----------------------------------------------------------------------
      module particle_model_scratch
      implicit none
      real*8 rpi,rmu,rkappa,rmass,vmag,rhof,dp,rep,rphip,&
     &   rphif,asndf,rmachp,rhop,rhoMixt,reyL,rnu,fac,&
     &   vx,vy,vz,&
     &   rcp_part,rpr,&
     &   mp, re, rem, rcp_fluid
! ppiclf_user_Fluctuations
      integer*4 icpmean
      real*8 upmean, vpmean, wpmean, phipmean
      real*8 u2pmean, v2pmean, w2pmean
      real*8 UnifRnd(6)
! ppiclf_user_AddedMass
      integer*4 nneighbors
      real*8 Fam(3), Wdot_neighbor_mean(3), R_pair(6,6)
      end module particle_model_scratch
