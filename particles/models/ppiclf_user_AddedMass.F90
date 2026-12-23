#include "PPICLF_USER.h"
#include "PPICLF_STD.h"
      module ppiclf_user_AddedMass
      use ModDataTypes, only: RFREAL
      use ppiclf_user_AddedMass_functions, only: IA_analytical,&
           &  IA_numerical, II_analytical, II_numerical
      use ppiclf_user_ParticleState_mod, only: ppiclf_user_ParticleState
      contains
!-----------------------------------------------------------------------
!
! Created Feb. 1, 2024
!
! Subroutine for added mass
!   also called the quasi-unsteady force,
!   or the inviscid unsteady force in case of the Euler equations
!      
! ADDED from rocflu
! Added mass force (phi corrections):
!   On the dispersed two-phase flow in the laminar flow regime
!   - Zuber (1964), Chem. Engng Sci.
!
!-----------------------------------------------------------------------
!
      subroutine ppiclf_user_AM_Parmar(i,iStage,&
     &                 famx,famy,famz,rmass_add)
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
      real(RFREAL), intent(inout) :: famx
      real(RFREAL), intent(inout) :: famy
      real(RFREAL), intent(inout) :: famz
      real(RFREAL), intent(inout) :: rmass_add
      real(RFREAL) rcd_am
      real(RFREAL) SDrho
      real(RFREAL) ug,vg,wg,vgradrho
      real(RFREAL) famx_Ling
      real(RFREAL) famx_Brad

!
! Code:
!
      ! Mach number correction
      if (rmachp .gt. 0.6) then        
         rcd_am = 1.0 + 1.8*((0.6)**2)  + 7.6*((0.6)**4)
      else
         rcd_am = 1.0 + 1.8*(rmachp**2) + 7.6*(rmachp**4)
      endif
      rcd_am = rcd_am * 0.5

      ! Sangani's volume fraction correction for dilute random arrays
      ! Capping volume fraction at 0.5 
      ! 09/20/2025 - Thierry - Sangani's volume fraction correction
      ! overshoots Unary added-mass term A LOT. 
      !rcd_am = rcd_am*(1.0+3.32*min(rphip,0.5))

      ! Adopting the volume fraction correction from Beguin & Etienne
      ! (2016).
      rcd_am = rcd_am*(1.0+0.68*rphip**2)
      rmass_add = rhof*ppiclf_rprop(PPICLF_R_JVOLP,i)*rcd_am

      !NEW Added mass, using how rocflu does it
      !1st Derivative, substantial how rocflu does it
      SDrho = ppiclf_rprop(PPICLF_R_JDPHIRHODT,i)& 
     &      + ppiclf_y(PPICLF_JVX,i)*ppiclf_rprop(PPICLF_R_JDPHIRHODX,i)&
     &      + ppiclf_y(PPICLF_JVY,i)*ppiclf_rprop(PPICLF_R_JDPHIRHODY,i)&
     &      + ppiclf_y(PPICLF_JVZ,i)*ppiclf_rprop(PPICLF_R_JDPHIRHODZ,i)

      ! 03/11/2025 - Thierry - substantial derivative from Rocflu is 
      !              weighted by \phi^g.
      ! d(rho^g phi^g)/dt = rho^g * d(phi^g)/dt + phi^g * d(rho^g)/dt
      !                   = phi^g * d(rho^g)/dt
      !  
      !     d(rho^g)/dt   = SDrho = d(rho phi^g)/dt / phi^g
      SDrho = SDrho / (rphif) 

      ! 03/23/2025 - TLJ - added extra term involving grad(rhog)
      vgradrho = vx*ppiclf_rprop(PPICLF_R_JDRHODX,i) +&
     &           vy*ppiclf_rprop(PPICLF_R_JDRHODY,i) +&
     &           vz*ppiclf_rprop(PPICLF_R_JDRHODZ,i)

      ug = ppiclf_rprop(PPICLF_R_JUX,i)
      vg = ppiclf_rprop(PPICLF_R_JUY,i)
      wg = ppiclf_rprop(PPICLF_R_JUZ,i)

      famx = rcd_am*ppiclf_rprop(PPICLF_R_JVOLP,i) *&
     &   (vx*SDrho + rhof*ppiclf_rprop(PPICLF_R_JDUDTX,i) + ug*vgradrho)

      famy = rcd_am*ppiclf_rprop(PPICLF_R_JVOLP,i) *&
     &   (vy*SDrho + rhof*ppiclf_rprop(PPICLF_R_JDUDTY,i) + vg*vgradrho)

      famz = rcd_am*ppiclf_rprop(PPICLF_R_JVOLP,i) *&
     &   (vz*SDrho + rhof*ppiclf_rprop(PPICLF_R_JDUDTZ,i) + wg*vgradrho)


      if (1==2) then
      ! This is Ling's 2012 formulation where he replaced
      !   D(rhog*ug) with -grad(pg)
      famx_Ling = rcd_am*ppiclf_rprop(PPICLF_R_JVOLP,i)*&
     & (-ppiclf_rprop(PPICLF_R_JDPDX,i) - ppiclf_y(PPICLF_JVX,i)*SDrho)

      ! Original version
      ! /home/tlj/Codes_Rocflu/Rocflu_picl_tlj/ppiclf/source/ppiclf_user.f
      ! In the original version JSDRX was assumed to be D(rhog*ug)/Dt,
      !    but this was before we realized that the conserved Rocflu
      !    variable was phig*rhog*ug
      famx_Brad = rcd_am*ppiclf_rprop(PPICLF_R_JVOLP,i) *&
     &   (ppiclf_rprop(PPICLF_R_JDUDTX,i)-ppiclf_y(PPICLF_JVX,i)*SDrho)

      ! writing data only for the median particle
      if((ppiclf_iprop(5,i).eq.29.0) .and. (ppiclf_iprop(6,i).eq.0.0)&
     &   .and. (ppiclf_iprop(7,i).eq.151.0)) then
      
      open(unit=20,file='fort.20',position='append') 
      write(20,*) ppiclf_time,famx-rmass_add*ppiclf_ydot(PPICLF_JVX,i),&
     &            rcd_am, ppiclf_rprop(PPICLF_R_JVOLP,i),&
     &            rcd_am*ppiclf_rprop(PPICLF_R_JVOLP,i),&
     &            vx, SDrho, vx*SDrho,&
     &            rhof, ppiclf_rprop(PPICLF_R_JDUDTX,i),&
     &            rhof*ppiclf_rprop(PPICLF_R_JDUDTX,i),&
     &            ug, vgradrho,&
     &            ug*vgradrho,&
     &            famx_Ling-rmass_add*ppiclf_ydot(PPICLF_JVX,i),&
     &            famx_Brad-rmass_add*ppiclf_ydot(PPICLF_JVX,i)
      flush(20)
      endif
      endif


      return
      end
!
!
!-----------------------------------------------------------------------
!
! Created May 20, 2024
!
! Subroutine for added mass
!   also called the quasi-unsteady force,
!   or the inviscid unsteady force in case of the Euler equations
!      
! Implementing Added Mass Algorithm from S.Briney (2025)
!  
! n       = number of points
! alpha   = volume fraction
! rad     = particle radius
! d       = center-to-center distance
! rmax    = center-to-center max neighbor distance
! R       = resistance matrix (output)
! dr_max  = max interaction distance between particles considered 
! poins   = 3xn array of points x, y, z. Initialized as points(3,n)
!
! correction_analytical_always = 
!    if true, always use the analytical distant neighbor correction
!    if false, use numerical when dr_max/rad < 3.49
! 
! This subroutine corresponds to the flag:  am_flag = 2 
!
!
! IMPORTANT NOTE: THIS SUBROUTINE IS CURRENTLY ONLY 
!    VALID FOR MONODISPERSE PARTICLE BEDS 
!
!-----------------------------------------------------------------------
!
!-----------------------------------------------------------------------
!                          Unary part 
!-----------------------------------------------------------------------
!
!
!
      subroutine ppiclf_user_AM_Briney_Unary(i,iStage,&
     &                 famx,famy,famz,rmass_add)
      use ppiclf_data
!
      use particle_globals
      implicit none
!
!
      integer, intent(in) :: i
      integer j, k, l, n, jj
      integer, intent(in) :: iStage
      real(RFREAL) rad
      real(RFREAL), intent(inout) :: famx
      real(RFREAL), intent(inout) :: famy
      real(RFREAL), intent(inout) :: famz
      real(RFREAL), intent(inout) :: rmass_add
      real(RFREAL) rcd_am, rho_accel(3)

!
! Code:
!
      ! Thierry - need to decide if we want to keep 
      !    1) Mach no. correction  - yes, according to Bala
      !    2) Vol frac. correction - no, this is in binary term
      !

      ! Mach number correction
      if (rmachp .gt. 0.6) then
         rcd_am = 1.0 + 1.8*((0.6)**2)  + 7.6*((0.6)**4)
      else
         rcd_am = 1.0 + 1.8*(rmachp**2) + 7.6*(rmachp**4)
      endif
      rcd_am = rcd_am * 0.5

      ! Volume fraction correction - In the Briney model the
      !    volume fraction correction is in the binary term,
      !    not the unary term
      !rcd_am = rcd_am*(1.0+2.0*rphip)

      rmass_add = rhof*ppiclf_rprop(PPICLF_R_JVOLP,i)*rcd_am

      call ppiclf_user_AM_GasAccel(i,rho_accel)

      ! Take care of volume in Binary subroutine
      famx = rcd_am*rho_accel(1)
      famy = rcd_am*rho_accel(2)
      famz = rcd_am*rho_accel(3)

      ! Do not multiply by volume for Fam, as this is done
      ! in user file (if nneighbors=0) or Binary subroutine (if nneighbors>0)
      Fam(1) = famx
      Fam(2) = famy
      Fam(3) = famz

      return
      end
!
!-----------------------------------------------------------------------
!
!
! IMPORTANT NOTE: THIS SUBROUTINE IS CURRENTLY ONLY 
!    VALID FOR MONODISPERSE PARTICLE BEDS 
!
!-----------------------------------------------------------------------
!
!-----------------------------------------------------------------------
!                          Binary part 
!-----------------------------------------------------------------------
!
!
      subroutine ppiclf_user_AM_Briney_Binary(i,iStage,&
     &                 famx,famy,famz,rmass_add)
      use ppiclf_data
!
      use particle_globals
      implicit none
!
!
      integer, intent(in) :: i
      integer j, k, l, n, jj
      integer, intent(in) :: iStage
      real(RFREAL) rad
      real(RFREAL) dr_max
      real(RFREAL) IA, II
      real(RFREAL), intent(inout) :: famx
      real(RFREAL), intent(inout) :: famy
      real(RFREAL), intent(inout) :: famz
      real(RFREAL), intent(in) :: rmass_add
      real(RFREAL) alpha

! Declare functions
!
! Code:
!
      ! particle radius
      rad = ppiclf_rprop(PPICLF_R_JDP,i) * 0.5d0
      
      ! ppiclf_nndist is neighbor width - MIN(user defined,4*P_dia)
      dr_max = ppiclf_nndist 

      ! In the example program binary_model.f90, the nearest
      ! neighbor calculations are done here at this point to
      ! calculate wdot. However, these have been previously 
      ! calculated in ppiclf_user.F90 in a separate do loop
      ! over 1 <= i <= ppiclf_npart

      ! Model only valid for local volume fraction
      ! less than 0.4, so we limit it here without
      ! over riding rphip
      alpha = min(0.4, rphip) ! limit alpha to mitigate misuse

      ! we need to make the numerical integration more efficient
      ! do it in a table and save it 
      if (dr_max / rad >= 3.49) then
         IA = IA_analytical(dr_max, rad, alpha) ! self acceleration
         II = II_analytical(dr_max, rad, alpha) ! neighbor acceleration (induced)
      else
         if (ppiclf_nid==0 .and. iStage==1) then
             print*, "***WARNING*** - NUMERICAL                         &
     &               FUNCTIONS USED IN ADDED MASS"
         endif
         IA = IA_numerical(dr_max, rad, alpha)
         II = II_numerical(dr_max, rad, alpha)
      end if

      do j=1,3
         jj = PPICLF_R_WDOTX + (j-1)
         Fam(j) = Fam(j) + IA*ppiclf_rprop(jj, i) ! added mass
         if (nneighbors .gt. 0)&
     &   Fam(j) = Fam(j) + II*Wdot_neighbor_mean(j)& 
     &                               / nneighbors ! induced added mass
      end do

      ! multiply by volume before adding unary term
      ! doing so here implies that the particle volume is
      ! the same for all particles; i.e., monodisperse packs
      do j=1,3
         Fam(j) = ppiclf_rprop(PPICLF_R_JVOLP,i)*Fam(j) 
      end do

      famx = Fam(1)
      famy = Fam(2)
      famz = Fam(3)
        

      return
      end
!
!-----------------------------------------------------------------------
!
! Density-weighted gas acceleration seen by particle i, with its state
! (rhof, rphif, vx, vy, vz) in /RFLU_user/:
!   (u_g-u_p) drho/dt + rho Du_g/Dt + u_g (u_g-u_p).grad(rho)
!
!-----------------------------------------------------------------------
      subroutine ppiclf_user_AM_GasAccel(i,rho_accel)
      use ppiclf_data
!
      use particle_globals
      implicit none
!
!
      integer, intent(in) :: i
      integer k
      real(RFREAL), intent(inout) :: rho_accel(3)
      real(RFREAL) slip(3), SDrho, vgradrho
!
      ! drho/dt following the particle: Rocflu's is weighted by phi_g
      SDrho = ppiclf_rprop(PPICLF_R_JDPHIRHODT,i)&
     &      + ppiclf_y(PPICLF_JVX,i)*ppiclf_rprop(PPICLF_R_JDPHIRHODX,i)&
     &      + ppiclf_y(PPICLF_JVY,i)*ppiclf_rprop(PPICLF_R_JDPHIRHODY,i)&
     &      + ppiclf_y(PPICLF_JVZ,i)*ppiclf_rprop(PPICLF_R_JDPHIRHODZ,i)
      SDrho = SDrho / rphif

      vgradrho = vx*ppiclf_rprop(PPICLF_R_JDRHODX,i) +&
     &           vy*ppiclf_rprop(PPICLF_R_JDRHODY,i) +&
     &           vz*ppiclf_rprop(PPICLF_R_JDRHODZ,i)

      slip(1) = vx
      slip(2) = vy
      slip(3) = vz
      do k=1,3
         rho_accel(k) = slip(k)*SDrho&
     &                + rhof*ppiclf_rprop(PPICLF_R_JDUDTX+k-1,i)&
     &                + ppiclf_rprop(PPICLF_R_JUX+k-1,i)*vgradrho
      enddo

      return
      end
!
!-----------------------------------------------------------------------
!
! Density-weighted relative acceleration of every particle,
! Wdot = D(rho u_g)/Dt - d(rho u_p)/dt, read by the binary term at the
! next stage (its own and, through the ghosts, the neighbours')
!
!-----------------------------------------------------------------------
      subroutine ppiclf_user_AM_Briney_Wdot
      use ppiclf_data
!
      use particle_globals
      implicit none
!
!
      integer i, k
      real(RFREAL) rho_accel(3)
!
      do i=1,ppiclf_npart
         call ppiclf_user_ParticleState(i)
         call ppiclf_user_AM_GasAccel(i,rho_accel)
         do k=1,3
            ppiclf_rprop(PPICLF_R_WDOTX+k-1,i) = rho_accel(k)&
     &                         - rhof*ppiclf_ydot(PPICLF_JVX+k-1,i)
         enddo
      enddo

      return
      end
      end module ppiclf_user_AddedMass
