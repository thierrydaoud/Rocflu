#include "PPICLF_USER.h"
#include "PPICLF_STD.h"
      module ppiclf_user_EvalNearestNeighbor_mod
      use ModDataTypes, only: RFREAL
      use ppiclf_user_AddedMass_subroutines, only: resistance_pair
      contains
!-----------------------------------------------------------------------
!
! Created Feb. 1, 2024
!
! Subroutine to find nearest neighbor for particle-particle and
!     particle-wall interactions. Subroutine also includes
!     the new added-mass binary terms, developed by Sam Briney.
!
! Added: if collisional_flag = 1  F = Fn
!                            = 2  F = Fn + Ft + Tt
!                            = 3  F = Fn + Ft + Tt + Th + Tr
! where Tt = collisional torque
!       Th = hydrodynamic torque
!       Tr = rolling torque
!
! Note that the collisional and rolling torques are due to
!     particle-particle interactions and thus are evaulated
!     in ppiclf_user_EvalNearestNeighbor. Therefore, only the
!     hydrodynamic torque is left to be calculated.
!-----------------------------------------------------------------------
!
      subroutine ppiclf_user_EvalNearestNeighbor&
     &    (i,j,yi,rpropi,yj,rpropj)
      use ppiclf_data
!
      use particle_globals
      implicit none
!
!
! Input:
!

      integer, intent(in) :: i
      integer, intent(in) :: j
      real(RFREAL), intent(in) :: yi    (ppiclf_lrs)
      real(RFREAL), intent(in) :: rpropi(ppiclf_lrp)
      real(RFREAL), intent(in) :: yj    (ppiclf_lrs)
      real(RFREAL), intent(in) :: rpropj(ppiclf_lrp)
!
! Internal:
!
      real(RFREAL) pi2, rthresh, rxdiff, rydiff, rzdiff, rdiff, rm1, rm2,&
     &       rmult, eta_n, rbot, rn_12x, rn_12y, rn_12z, rdelta12,&
     &       rv12_mag, rv12_mage, rksp_max, rnmag, rksp_wall, rextra,&
     &       JDP_i,JDP_j
      real(RFREAL) eps

      ! Sam - from TLJ for box filter
      integer ifilt
      real(RFREAL) adptfilter, dpl, phip, dist2, xdist2, ydist2, zdist2
      real(RFREAL) dist, rsig
      real(RFREAL) sig2, gkern, pi

      ! 06/06/2024 - Thierry - Added Mass code
      integer k, l, kk, ll
      real(RFREAL) alpha_local, rad
      real(RFREAL) rxdiff1, rydiff1, rzdiff1

      ! 07/16/2024 - TLJ added tangential component
      ! - does not take into account angular velocity
      real(RFREAL) unx, uny, unz, utx, uty, utz, ut_mag, rn_mag
      real(RFREAL) rt_12x, rt_12y, rt_12z
      real(RFREAL) Fn_mag, Ftmin
      real(RFREAL) eta_t, mu_c
      real(RFREAL) A12x, A12y, A12z 
      real(RFREAL) rad1, rad2
      real(RFREAL) u12x, u12y, u12z
      real(RFREAL) tcx, tcy, tcz
      real(RFREAL) trx, try, trz
      real(RFREAL) thetar, dp1, dp2, r12
      real(RFREAL) omgrx, omgry, omgrz, omgr_mag
      real(RFREAL) Ftx, Fty, Ftz
      
      ! 04/03/2025 - TLJ added for spring stiffness coefficient
      real(RFREAL) nu1, nu2
      real(RFREAL) E1, E2, Estar
      real(RFREAL) r1, r2, Rstar 
      real(RFREAL) ksp1, ksp2, ksp_min

!
! Code:
!
      pi2  = rpi*rpi

      ! other particles
      if (j .ne. 0) then
         !Added spload and radius factor

         ! Compute mean particle diameter between i and j; delta_{ij}
         rthresh  = 0.5d0*(rpropi(PPICLF_R_JDP) + rpropj(PPICLF_R_JDP))

         ! Compute vector components and distance between 
         !    centers of particles i and j; D_{ij}
         rxdiff = yj(PPICLF_JX) - yi(PPICLF_JX)
         rydiff = yj(PPICLF_JY) - yi(PPICLF_JY)
         rzdiff = yj(PPICLF_JZ) - yi(PPICLF_JZ)
         
         rdiff = rxdiff**2 + rydiff**2 + rzdiff**2
         rdiff = sqrt(rdiff)

!-----------------------------------------------------------------------
!
         ! For binary added-mass for Briney model

         ! 06/06/2024 - Thierry - Added Mass code continues here
         ! 07/09/2024 - TLJ - Updated
         ! 07/14/2024 - Thierry - Updated overlapping particles if statement

         ! Filter widths are set to be equal to 2*cell length in x,y,z
         ! directions (1:3)
         ! ppiclf_nndist is neighbor width - user defined
         !   = max(NEIGHBORWIDTH,4*Dp)
        
         if (am_flag == 2 .and. rdiff <= ppiclf_nndist) then
            ! Do not overwrite rxdiff, rydiff, rzdiff
            rxdiff1 = rxdiff
            rydiff1 = rydiff
            rzdiff1 = rzdiff

            ! Overlapping pair: taken at contact, same direction
            if (rdiff < rthresh) then
               if (rdiff > 0.0d0) then
                  rxdiff1 = rxdiff*rthresh/rdiff
                  rydiff1 = rydiff*rthresh/rdiff
                  rzdiff1 = rzdiff*rthresh/rdiff
               else
                  rxdiff1 = rthresh
                  rydiff1 = 0.0d0
                  rzdiff1 = 0.0d0
               endif
            endif

            ! Model only valid for local volume fraction
            ! less than 0.4, so we limit it here without
            ! over riding rphip
            ! limit alpha to mitigate misuse
            alpha_local = min(0.4, rphip) 
            
            ! Compute the resistance matrix
            ! Only valid for monodispersed particles
            rad = 0.5d0*rpropi(PPICLF_R_JDP)

            call resistance_pair(rxdiff1, rydiff1, rzdiff1,& 
     &           alpha_local, rad, R_pair)
            
            ! accumulate number of neighbors
            nneighbors = nneighbors + 1
            
            do k=1,3
               do l=1,3
                 ll = PPICLF_R_WDOTX + (l-1)
                 ! added mass
                 Fam(k) = Fam(k) + R_pair(k,l)   * rpropi(ll)
                 ! induced added mass
                 Fam(k) = Fam(k) + R_pair(k,l+3) * rpropj(ll)
               end do ! l-loop

               ! accumulate neighbor acceleration
               kk = PPICLF_R_WDOTX + (k-1)
               Wdot_neighbor_mean(k) = Wdot_neighbor_mean(k)&
     &                               + rpropj(kk)
            end do ! k-loop
         end if ! am_flag==2 .and. rdiff <= ppiclf_nndist

!-----------------------------------------------------------------------
!
         ! For particle-particle collision

         ! Cycle if rdiff > rthresh
         eps = 0.0d0
         if (rdiff .lt. rthresh+eps) then

            ! Effective mass of the pair, the same seen from i and j
            rm1 = rpropi(PPICLF_R_JRHOP)*rpropi(PPICLF_R_JVOLP)
            rm2 = rpropj(PPICLF_R_JRHOP)*rpropj(PPICLF_R_JVOLP)
            rmult = (rm1*rm2)/(rm1+rm2)

            ! Effective (Hertz) radius and rolling radius of the pair
            r1 = 0.5d0*rpropi(PPICLF_R_JDP)
            r2 = 0.5d0*rpropj(PPICLF_R_JDP)
            Rstar = r1*r2/(r1+r2)
            dp1 = rpropi(PPICLF_R_JDP)
            dp2 = rpropj(PPICLF_R_JDP)
            r12 = 0.5d0*(dp1*dp2)/(dp1+dp2)

            ! Compute unit normal vector along line of contact 
            !   pointing from particle i to particle j
            rbot = 1.0d0/rdiff
            rn_12x = rxdiff*rbot
            rn_12y = rydiff*rbot
            rn_12z = rzdiff*rbot
         
            ! Relative velocity
            u12x = yi(PPICLF_JVX)-yj(PPICLF_JVX)
            u12y = yi(PPICLF_JVY)-yj(PPICLF_JVY)
            u12z = yi(PPICLF_JVZ)-yj(PPICLF_JVZ)

            if (collisional_flag>=2) then
               ! Add contribution from angular velocity
               rad1 = 0.5d0*rpropi(PPICLF_R_JDP)
               rad2 = 0.5d0*rpropj(PPICLF_R_JDP)
               A12x = rad1*yi(PPICLF_JOX) + rad2*yj(PPICLF_JOX)
               A12y = rad1*yi(PPICLF_JOY) + rad2*yj(PPICLF_JOY)
               A12z = rad1*yi(PPICLF_JOZ) + rad2*yj(PPICLF_JOZ)

               u12x = u12x + (A12y*rn_12z - A12z*rn_12y)
               u12y = u12y + (A12z*rn_12x - A12x*rn_12z)
               u12z = u12z + (A12x*rn_12y - A12y*rn_12x)
            endif

            ! Relative angular velocity (rolling torque)
#if PPICLF_JOX > 0
            omgrx = yi(PPICLF_JOX) - yj(PPICLF_JOX)
            omgry = yi(PPICLF_JOY) - yj(PPICLF_JOY)
            omgrz = yi(PPICLF_JOZ) - yj(PPICLF_JOZ)
#else
            omgrx = 0.0d0
            omgry = 0.0d0
            omgrz = 0.0d0
#endif

            rdelta12 = rthresh - rdiff
            call ppiclf_user_ContactForce(i,rn_12x,rn_12y,rn_12z,&
     &           rdelta12,u12x,u12y,u12z,rmult,Rstar,r1,r12,&
     &           omgrx,omgry,omgrz)

         end if ! rdiff lt rthresh


!-----------------------------------------------------------------------
!
         ! Feedback fluctuation mean

         dist2 = MAX(ppiclf_filter(1),ppiclf_filter(2),ppiclf_filter(3))

         ! Box filter half-width dist2
         IF(qs_fluct_filter_adapt_flag.NE.0) THEN
            ! Adaptive filter defined wrt particle i
            ! Used for adaptive box or gaussian
            dpl = rpropi(PPICLF_R_JDP)
            phip = rpropi(PPICLF_R_JPHIP)
            adptfilter = ( 10.*(dpl**3)/max(1.e-4,phip) )**(1./3.)
            adptfilter = adptfilter/2.0
            IF(adptfilter .GT. dist2) dist2 = adptfilter
         END IF

         ! Check if particle lies inside box or gaussian filter
         xdist2 = abs(yi(PPICLF_JX)-yj(PPICLF_JX))
         if (xdist2 .gt. dist2) return

         ydist2 = abs(yi(PPICLF_JY)-yj(PPICLF_JY))
         if (ydist2 .gt. dist2) return

         zdist2 = 0.0d0
         if (ppiclf_ndim .eq. 3) then
           zdist2 = abs(yi(PPICLF_JZ)-yj(PPICLF_JZ))
           if (zdist2 .gt. dist2) return
         endif

         !
         ! The mean is calcuated according to Lattanzi etal,
         !   Physical Review Fluids, 2022.
         !
         if (j.ne.0) then
         if (qs_fluct_filter_flag==0) then
            upmean   = upmean + yj(PPICLF_JVX)
            vpmean   = vpmean + yj(PPICLF_JVY)
            wpmean   = wpmean + yj(PPICLF_JVZ)
            u2pmean  = u2pmean + yj(PPICLF_JVX)**2
            v2pmean  = v2pmean + yj(PPICLF_JVY)**2
            w2pmean  = w2pmean + yj(PPICLF_JVZ)**2
            icpmean  = icpmean + 1
         else if (qs_fluct_filter_flag==1) then
            ! See https://dpzwick.github.io/ppiclF-doc/algorithms/overlap_mesh.html
            dist = sqrt(xdist2**2 + ydist2**2 + zdist2**2)
            gkern = sqrt(pi*dist2**2/&
     &              (4.0d0*log(2.0d0)))**(-ppiclf_ndim) *& 
     &              exp(-dist**2/(dist2**2/(4.0d0*log(2.0d0))))

            phipmean = phipmean + gkern*rpropj(PPICLF_R_JVOLP)
            upmean   = upmean +&
     &                 gkern*yj(PPICLF_JVX)*rpropj(PPICLF_R_JVOLP)
            vpmean   = vpmean +&
     &                 gkern*yj(PPICLF_JVY)*rpropj(PPICLF_R_JVOLP)
            wpmean   = wpmean +&
     &                 gkern*yj(PPICLF_JVZ)*rpropj(PPICLF_R_JVOLP)
            u2pmean  = u2pmean +&
     &                gkern*(yj(PPICLF_JVX)**2)*rpropj(PPICLF_R_JVOLP)
            v2pmean  = v2pmean +&
     &                gkern*(yj(PPICLF_JVY)**2)*rpropj(PPICLF_R_JVOLP)
            w2pmean  = w2pmean +&
     &                gkern*(yj(PPICLF_JVZ)**2)*rpropj(PPICLF_R_JVOLP)
            icpmean = icpmean + 1
         end if
         end if
      endif


      return
      end

!-----------------------------------------------------------------------
!
! Contact between particle i and a wall triangle, found by
!     ppiclf_solve_WallContacts. The wall is a partner of infinite
!     mass and radius at rest, made of the particle's material, so
!     the force law is the pair law with m_eff = m_i and R* = r_i.
!
! rn     : unit normal from the particle centre into the wall
! rdelta : overlap (radius minus the centre's distance to the wall
!          on the fluid side; larger than the radius when the
!          centre has crossed the wall)
!
!-----------------------------------------------------------------------
!
      subroutine ppiclf_user_EvalWallContact(i,yi,rpropi,rn,rdelta)
      use ppiclf_data
!
      use particle_globals
      implicit none
!
!
! Input:
!
      integer, intent(in) :: i
      real(RFREAL), intent(in) :: yi    (ppiclf_lrs)
      real(RFREAL), intent(in) :: rpropi(ppiclf_lrp)
      real(RFREAL), intent(in) :: rn(3)
      real(RFREAL), intent(in) :: rdelta
!
! Internal:
!
      real(RFREAL) rm1, rad1, u12x, u12y, u12z, A12x, A12y, A12z
!
! Code:
!
      rm1  = rpropi(PPICLF_R_JRHOP)*rpropi(PPICLF_R_JVOLP)
      rad1 = 0.5d0*rpropi(PPICLF_R_JDP)

      ! Velocity of the contact point relative to the wall
      u12x = yi(PPICLF_JVX)
      u12y = yi(PPICLF_JVY)
      u12z = yi(PPICLF_JVZ)

      if (collisional_flag>=2) then
         A12x = rad1*yi(PPICLF_JOX)
         A12y = rad1*yi(PPICLF_JOY)
         A12z = rad1*yi(PPICLF_JOZ)

         u12x = u12x + (A12y*rn(3) - A12z*rn(2))
         u12y = u12y + (A12z*rn(1) - A12x*rn(3))
         u12z = u12z + (A12x*rn(2) - A12y*rn(1))
      endif

#if PPICLF_JOX > 0
      call ppiclf_user_ContactForce(i,rn(1),rn(2),rn(3),&
     &     rdelta,u12x,u12y,u12z,rm1,rad1,rad1,rad1,&
     &     yi(PPICLF_JOX),yi(PPICLF_JOY),yi(PPICLF_JOZ))
#else
      call ppiclf_user_ContactForce(i,rn(1),rn(2),rn(3),&
     &     rdelta,u12x,u12y,u12z,rm1,rad1,rad1,rad1,&
     &     0.0d0,0.0d0,0.0d0)
#endif

      return
      end
!-----------------------------------------------------------------------
!
! Soft-sphere contact force on particle i, added to ppiclf_ydotc.
!     Used for particle pairs and particle-wall contacts.
!
! rn_12  : unit normal from particle i towards the partner
! rdelta12: overlap
! u12    : velocity of i relative to the partner at the contact
!          (translation, plus rotation for collisional_flag >= 2)
! rmult  : effective mass;  Rstar: effective radius (Hertz)
! rad1   : lever arm of the contact force about the centre of i
! r12    : rolling radius;  omgr: angular velocity of i relative to
!          the partner (rolling torque, collisional_flag >= 3)
!
!-----------------------------------------------------------------------
!
      subroutine ppiclf_user_ContactForce(i,rn_12x,rn_12y,rn_12z,&
     &     rdelta12,u12x,u12y,u12z,rmult,Rstar,rad1,r12,&
     &     omgrx,omgry,omgrz)
      use ppiclf_data
!
      use particle_globals
      implicit none
!
!
! Input:
!
      integer, intent(in) :: i
      real(RFREAL), intent(in) :: rn_12x
      real(RFREAL), intent(in) :: rn_12y
      real(RFREAL), intent(in) :: rn_12z
      real(RFREAL), intent(in) :: rdelta12
      real(RFREAL), intent(in) :: u12x
      real(RFREAL), intent(in) :: u12y
      real(RFREAL), intent(in) :: u12z
      real(RFREAL), intent(in) :: rmult
      real(RFREAL), intent(in) :: Rstar
      real(RFREAL), intent(in) :: rad1
      real(RFREAL), intent(in) :: r12
      real(RFREAL), intent(in) :: omgrx
      real(RFREAL), intent(in) :: omgry
      real(RFREAL), intent(in) :: omgrz
!
! Internal:
!
      real(RFREAL) pi2, ksp1, ksp2, ksp_min, eta_n, E1, E2, nu1, nu2, Estar,&
     &       rv12_mag, rksp_max, rv12_mage, rnmag, Fn_mag,&
     &       unx, uny, unz, utx, uty, utz, ut_mag,&
     &       rt_12x, rt_12y, rt_12z, Ftmin, mu_c, eta_t,&
     &       tcx, tcy, tcz, trx, try, trz, thetar, omgr_mag,&
     &       Ftx, Fty, Ftz
!
! Code:
!
      pi2  = rpi*rpi

      ! Compute spring stiffness constant dynamically.
      ! k1 = k_{n,limit}: a linear spring-dashpot contact with this
      ! stiffness lasts exactly ksp time steps with restitution
      ! erest (the soft-sphere model in MFC's m_collisions). The
      ! softer of k1 and the Hertzian k2 is used, so ksp is the
      ! minimum number of steps per contact.
      ksp1 = rmult*(pi2 + log(erest)**2)/((ksp*ppiclf_dt)**2)
      ! k2 = k_{hertzian}
      E1  = youngs
      E2  = youngs
      nu1 = poisson
      nu2 = poisson
      Estar = (1.0d0-nu1*nu1)/E1 + (1.0d0-nu2*nu2)/E2
      Estar = 1.0d0/Estar
      ksp2 = (4.0d0/3.0d0)*Estar*sqrt(Rstar)
      ksp2 = ksp2*sqrt(rdelta12)
      ! kn = min(k1,k2)
      ksp_min = min(ksp1,ksp2)

      eta_n = -2.0d0*sqrt(ksp_min)*log(erest)&
     &        /sqrt(log(erest)**2+pi2)&
     &        *sqrt(rmult)

      ! Compute (u_ij \cdot n_ij)
      rv12_mag = u12x*rn_12x&
     &         + u12y*rn_12y&
     &         + u12z*rn_12z
         
      ! Normal force: spring and dashpot. While the pair separates
      ! the dashpot term can exceed the spring term near the end of
      ! the contact, so the force turns slightly attractive (kept,
      ! as in MFC; see docs/PseudoTurb_fixes.md).
      rksp_max  = ksp_min*rdelta12
      rv12_mage = rv12_mag*eta_n
      rnmag     = -rksp_max - rv12_mage

      ! Normal collision force Fn = -rnmag*n_{ij}
      ! Scalar magnitude |Fn| = abs(rnmag)
      Fn_mag = abs(rnmag)

      ! Compute tangential unit vector
      unx = rv12_mag*rn_12x
      uny = rv12_mag*rn_12y
      unz = rv12_mag*rn_12z
      utx = u12x - unx
      uty = u12y - uny
      utz = u12z - unz
      ut_mag = sqrt(utx*utx + uty*uty + utz*utz)
      ut_mag = max(ut_mag,1.0d-8)
      rt_12x = utx/ut_mag
      rt_12y = uty/ut_mag
      rt_12z = utz/ut_mag

      ! Compute tangential collision force
      Ftmin = 0.0d0
      if (collisional_flag>=2) then ! Tangential component
         if (ut_mag > 0) then
            mu_c  = mu_slide  ! Coulomb
            eta_t = eta_n  ! Set to normal; damping
            Ftmin  = -min(mu_c*Fn_mag,eta_t*ut_mag)  
         endif
      endif

      ! Compute contributions to angular velocities
      tcx = 0.0d0; tcy = 0.0d0; tcz = 0.0d0;
      trx = 0.0d0; try = 0.0d0; trz = 0.0d0;

      if (collisional_flag>=2) then

         ! Tangential force and Collision torque contributions
         Ftx = Ftmin*rt_12x
         Fty = Ftmin*rt_12y
         Ftz = Ftmin*rt_12z
         tcx = rad1*(rn_12y*Ftz - rn_12z*Fty)
         tcy = rad1*(rn_12z*Ftx - rn_12x*Ftz)
         tcz = rad1*(rn_12x*Fty - rn_12y*Ftx)

         if (collisional_flag>=3) then
            ! Add Rolling torque contribution
            thetar = theta_roll
            omgr_mag = sqrt(omgrx*omgrx+omgry*omgry+omgrz*omgrz)
            omgr_mag = max(omgr_mag,1.d-8)
            trx = -thetar*Fn_mag*r12*omgrx/omgr_mag
            try = -thetar*Fn_mag*r12*omgry/omgr_mag
            trz = -thetar*Fn_mag*r12*omgrz/omgr_mag
         endif
      endif

      ! Now update that part of the RHS of equations 
      !   that involve nearest neighbors

      ! Particle velocities
      ppiclf_ydotc(PPICLF_JVX,i) = ppiclf_ydotc(PPICLF_JVX,i)&
     &                           + rnmag*rn_12x&
     &                           + Ftmin*rt_12x
      ppiclf_ydotc(PPICLF_JVY,i) = ppiclf_ydotc(PPICLF_JVY,i)&
     &                           + rnmag*rn_12y&
     &                           + Ftmin*rt_12y
      ppiclf_ydotc(PPICLF_JVZ,i) = ppiclf_ydotc(PPICLF_JVZ,i)&
     &                           + rnmag*rn_12z&
     &                           + Ftmin*rt_12z

      ! Particle angular velocities
#if PPICLF_JOX > 0
      ppiclf_ydotc(PPICLF_JOX,i) = ppiclf_ydotc(PPICLF_JOX,i)&
     &                           + tcx + trx
      ppiclf_ydotc(PPICLF_JOY,i) = ppiclf_ydotc(PPICLF_JOY,i)&
     &                           + tcy + try
      ppiclf_ydotc(PPICLF_JOZ,i) = ppiclf_ydotc(PPICLF_JOZ,i)&
     &                           + tcz + trz
#endif

      return
      end
      end module ppiclf_user_EvalNearestNeighbor_mod
