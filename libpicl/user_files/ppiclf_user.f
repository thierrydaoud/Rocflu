!-----------------------------------------------------------------------
!
! Right-hand side of the particle equations, ydot = F(y,t), and the
! feedback of the particles to the gas. Called at every RK3 stage.
!
! Model flags (0 = off):
!   velocity_model       0: particles keep their position, velocity,
!                           temperature and spin; forces and feedback
!                           are still computed
!                        1: particles move under the forces
!   qs_flag              1 Gidaspow, 2 Parmar, 3 Osnes
!   qs_fluct_flag        1 Osnes
!   am_flag              1 Parmar, 2 Briney
!   pg_flag              1 pressure gradient (and viscous stress with
!                          the Navier-Stokes flow model)
!   collisional_flag     1 normal force, 2 + tangential force and
!                          torque, 3 + hydrodynamic and rolling
!                          torque, 4 + lift
!   ViscousUnsteady_flag 1 trapezoidal (uniform dt), 2 trapezoidal
!                          (variable dt), 3 modified trapezoidal,
!                          4 Hinsberg
!   heattransfer_flag    1 Stokes, 2 RM, 3 Gunn, 4 Fox, 5 Sun
!   HTUnsteady_flag      1 diffusive-unsteady heat transfer
!   pseudoTurb_flag      1 Reynolds stress, 2 + heat flux and triple
!                          velocity correlation
!   feedback_flag        1 feedback to the gas
!
!-----------------------------------------------------------------------
!
      subroutine ppiclf_user_SetYdot
      use ppiclf_data
!
      implicit none
!
      include "PPICLF"
!
! Internal:
!
      real*8 ppiclf_rcp_part
      common /RFLU_ppiclf_misc01/ ppiclf_rcp_part

! Forces (x,y,z) and torques of a particle
      real*8 f_qs(3), f_fluct(3), f_am(3), f_pg(3), f_vu(3),
     >       f_lift(3), f_coll(3), tau(3), tau_hydro(3)
      real*8 beta, rmass_add, rmass_therm, rmass_omega

! Heat transfer
      real*8 qq, qq_du, Nuss, Nu_bulk, theta_f

! Pseudo-turbulence: Reynolds stress, its energy flux, diffusivity
      real*8 Rsg(3,3), Tsg(3), alpha_PT(3,3), xi_par, xi_perp, xi_T

      integer*4 i, k

! RK3 stage
      integer*4 nstage, iStage
      integer*4 icallb
      save      icallb
      data      icallb /0/

! Neighbour search: subbin s holds
! SBin_list(SBin_start(s):SBin_start(s+1)-1), ghosts as negative
! indices; filled by ppiclf_user_subbinMap
      logical search_neighbors
      integer*4, allocatable :: SBin_start(:), SBin_list(:)
      integer*4 i_Bin(3), n_SBin(3), tot_SBin
!
! Code:
!
      icallb = icallb + 1
      nstage = 3
      iStage = mod(icallb,nstage)
      if (iStage .eq. 0) iStage = 3

      ! Print dt and time every time step (from -v 2 on)
      if (ppiclf_nid==0 .and. ppiclf_verbose>0) then
        if (iStage .eq. 1) then
          write(6,'(a,2x,2(1pe14.6),2x,i3)') '*** PPICLF dt, time = ',
     >      ppiclf_dt,ppiclf_time
        endif
      endif

      rpi         = acos(-1.0d0)
      rcp_part    = ppiclf_rcp_part
      rpr         = 0.70d0    ! Prandtl number
      rcp_fluid   = 1004.64d0 ! gas specific heat at constant pressure
      OneThird    = 1.0d0/3.0d0

      fac = ppiclf_rk3dtrk(iStage)*ppiclf_dt

      if (ViscousUnsteady_flag>=1) call ppiclf_user_prop2plag

      search_neighbors = am_flag==2 .or. collisional_flag>=1
     >                   .or. qs_fluct_flag>=1
      if (search_neighbors) then
        allocate(SBin_start(0:
     >   (FLOOR((ppiclf_bins_dx(1)+2*ppiclf_nndist)/ppiclf_nndist)+1)*
     >   (FLOOR((ppiclf_bins_dx(2)+2*ppiclf_nndist)/ppiclf_nndist)+1)*
     >   (FLOOR((ppiclf_bins_dx(3)+2*ppiclf_nndist)/ppiclf_nndist)+1)),
     >   SBin_list(MAX(ppiclf_npart+ppiclf_npart_gp,1)))
        call ppiclf_user_subbinMap(i_Bin, n_SBin, tot_SBin
     >                               ,SBin_start ,SBin_list)
        if (collisional_flag>=1 .and. ppiclf_nwall>0
     >      .and. ppiclf_npart>0)
     >     call ppiclf_solve_WallSubbins(i_Bin, n_SBin, tot_SBin)
      endif

      do i=1,ppiclf_npart

         call ppiclf_user_ParticleState(i)

         f_qs = 0.0d0; f_fluct = 0.0d0; f_am = 0.0d0; f_pg = 0.0d0
         f_vu = 0.0d0; f_lift = 0.0d0; f_coll = 0.0d0
         tau = 0.0d0; tau_hydro = 0.0d0
         rmass_add = 0.0d0; qq = 0.0d0; qq_du = 0.0d0; Nuss = 0.0d0
!
! Neighbours: contacts, Briney pair terms, velocity means
!
         call ppiclf_user_ZeroNeighborSums
         ! Before the search, which adds the pair terms to Fam
         if (am_flag==2) call ppiclf_user_AM_Briney_Unary(i,iStage,
     >                        f_am(1),f_am(2),f_am(3),rmass_add)
         if (search_neighbors) then
            if (qs_fluct_flag>=1) call ppiclf_user_StartFluctMeans(i)
            call ppiclf_solve_NearestNeighborSB(
     >           i,tot_SBin,SBin_start,SBin_list,n_SBin)
            if (collisional_flag>=1 .and. ppiclf_nwall>0)
     >         call ppiclf_solve_WallContacts(i)
            if (qs_fluct_flag>=1) call ppiclf_user_DivideFluctMeans
         endif
!
! Quasi-steady force and its fluctuation
!
         call ppiclf_user_QS_driver(i,beta)
         if (qs_fluct_flag==1)
     >      call ppiclf_user_QS_fluct_Osnes(i,iStage,f_fluct)
         f_qs(1) = beta*vx + f_fluct(1)
         f_qs(2) = beta*vy + f_fluct(2)
         f_qs(3) = beta*vz + f_fluct(3)
#if PPICLF_R_FLUCTFX > 0
         do k=1,3
            ppiclf_rprop(PPICLF_R_FLUCTFX+k-1,i) = f_fluct(k)
         enddo
#endif
!
! Added mass
!
         if (am_flag==1) then
            call ppiclf_user_AM_Parmar(i,iStage,
     >           f_am(1),f_am(2),f_am(3),rmass_add)
         elseif (am_flag==2) then
            call ppiclf_user_AM_Briney_Binary(i,iStage,
     >           f_am(1),f_am(2),f_am(3),rmass_add)
         endif
!
! Pressure gradient, and viscous stress with Navier-Stokes
!
         if (pg_flag==1) then
            do k=1,3
               f_pg(k) = -ppiclf_rprop(PPICLF_R_JVOLP,i)*
     >                    ppiclf_rprop(PPICLF_R_JDPDX+k-1,i)
               if (flow_model==1) f_pg(k) = f_pg(k) +
     >                    ppiclf_rprop(PPICLF_R_JVOLP,i)*
     >                    ppiclf_rprop(PPICLF_R_JDIVTAUX+k-1,i)
            enddo
         endif
!
! Collisions (soft-sphere spring and dashpot), summed in the search
!
         if (collisional_flag>=1) then
            do k=1,3
               f_coll(k) = ppiclf_ydotc(PPICLF_JVX+k-1,i)
            enddo
         endif
!
! Viscous-unsteady force and diffusive-unsteady heat transfer
!
         call ppiclf_user_VU_driver(i,iStage,f_vu,qq_du)
         if (HTUnsteady_flag==0) qq_du = 0.0d0
!
! Heat transfer
!
         Nu_bulk = 0.0d0; theta_f = 0.0d0
         if (heattransfer_flag>=1)
     >      call ppiclf_user_HT_driver(i,Nuss,qq,Nu_bulk,theta_f)
!
! Torque and lift
!
         if (collisional_flag>=2) then
            do k=1,3
               tau(k) = ppiclf_ydotc(PPICLF_JOX+k-1,i)
            enddo
            call ppiclf_user_Torque_driver(i,iStage,
     >           tau(1),tau(2),tau(3),
     >           tau_hydro(1),tau_hydro(2),tau_hydro(3))
         endif
         if (collisional_flag==4) call ppiclf_user_Lift_driver(i,iStage,
     >                                 f_lift(1),f_lift(2),f_lift(3))
!
! Pseudo-turbulence, from the mean drag beta*v
!
         Rsg = 0.0d0; Tsg = 0.0d0; alpha_PT = 0.0d0
         xi_par = 0.0d0; xi_perp = 0.0d0; xi_T = 0.0d0
         if (pseudoTurb_flag>=1)
     >      call ppiclf_user_PseudoTurb(i,iStage,Nu_bulk,theta_f,
     >                                  beta*vx,beta*vy,beta*vz,
     >                                  xi_par,xi_perp,xi_T,
     >                                  Rsg,Tsg,alpha_PT)
#if PPICLF_R_XIPAR > 0
         ppiclf_rprop(PPICLF_R_XIPAR,i)  = xi_par
         ppiclf_rprop(PPICLF_R_XIPERP,i) = xi_perp
         ppiclf_rprop(PPICLF_R_XIT,i)    = xi_T
#endif
!
! Equations of motion
!
         rmass_therm = rmass*rcp_part
         rmass_omega = rmass*dp*dp/10.0d0
         do k=1,3
            ppiclf_ydot(PPICLF_JX+k-1,i)  = ppiclf_y(PPICLF_JVX+k-1,i)
            ppiclf_ydot(PPICLF_JVX+k-1,i) =
     >         (f_qs(k)+f_am(k)+f_pg(k)+f_vu(k)+f_lift(k)+f_coll(k))/
     >         (rmass+rmass_add)
#if PPICLF_JOX > 0
            ppiclf_ydot(PPICLF_JOX+k-1,i) = tau(k)/rmass_omega
#endif
         enddo
         ppiclf_ydot(PPICLF_JT,i) = (qq+qq_du)/rmass_therm

         ! 2D: particles stay in the plane and spin only about z
         if (ppiclf_ndim .eq. 2) then
            ppiclf_ydot(PPICLF_JZ, i) = 0.0d0
            ppiclf_ydot(PPICLF_JVZ,i) = 0.0d0
#if PPICLF_JOX > 0
            ppiclf_ydot(PPICLF_JOX,i) = 0.0d0
            ppiclf_ydot(PPICLF_JOY,i) = 0.0d0
#endif
         endif

         if (ViscousUnsteady_flag>=1)
     >      call ppiclf_user_UpdatePlag(i,iStage)

         call ppiclf_user_Feedback(i,f_qs,f_pg,f_coll,tau_hydro,
     >                             qq+qq_du)
         if (feedback_flag==1 .and. pseudoTurb_flag>=1)
     >      call ppiclf_user_PTFeedback(i,Rsg,Tsg,alpha_PT)

         ! Frozen particles; their feedback stays on
         if (velocity_model==0) then
            do k=1,ppiclf_lrs
               ppiclf_ydot(k,i) = 0.0d0
            enddo
         endif

      enddo

      if (am_flag==2) call ppiclf_user_AM_Briney_Wdot

      if (ViscousUnsteady_flag>=1) then
         if (iStage==3) call ppiclf_user_ShiftUnsteadyData
         call ppiclf_user_plag2prop
      endif

      if (allocated(SBin_start)) deallocate(SBin_start, SBin_list)

      return
      end

!-----------------------------------------------------------------------
!
! Gas and slip quantities at particle i, shared by the models
! (/RFLU_user/)
!
!-----------------------------------------------------------------------
      subroutine ppiclf_user_ParticleState(i)
      use ppiclf_data
!
      implicit none
!
      include "PPICLF"
!
      integer*4 i
      real*8 temp
!
      if (rmu_flag==rmu_fixed_param) then
         rmu = rmu_ref
      elseif (rmu_flag==rmu_suth_param) then
         ! Sutherland law
         temp = ppiclf_rprop(PPICLF_R_JTG,i)
         rmu  = rmu_ref*sqrt(temp/tref)
     >             *(1.0d0+suth/tref)/(1.0d0+suth/temp)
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

!-----------------------------------------------------------------------
!
! Zero the sums ppiclf_user_EvalNearestNeighbor adds to
!
!-----------------------------------------------------------------------
      subroutine ppiclf_user_ZeroNeighborSums
      use ppiclf_data
!
      implicit none
!
      include "PPICLF"
!
      nneighbors = 0
      Fam = 0.0d0
      Wdot_neighbor_mean = 0.0d0

      upmean  = 0.0d0; vpmean  = 0.0d0; wpmean  = 0.0d0
      u2pmean = 0.0d0; v2pmean = 0.0d0; w2pmean = 0.0d0

      return
      end

!-----------------------------------------------------------------------
!
! Start the velocity sums of the fluctuation models with particle i;
! ppiclf_user_EvalNearestNeighbor adds the neighbours.
!   qs_fluct_filter_flag 0: box filter, arithmetic mean
!                        1: Gaussian filter, weighted by kernel times
!                           particle volume
!
!-----------------------------------------------------------------------
      subroutine ppiclf_user_StartFluctMeans(i)
      use ppiclf_data
!
      implicit none
!
      include "PPICLF"
!
      integer*4 i
      real*8 maxFilter, gkern, volp
!
      volp    = ppiclf_rprop(PPICLF_R_JVOLP,i)
      upmean  = ppiclf_y(PPICLF_JVX,i)
      vpmean  = ppiclf_y(PPICLF_JVY,i)
      wpmean  = ppiclf_y(PPICLF_JVZ,i)
      u2pmean = upmean**2
      v2pmean = vpmean**2
      w2pmean = wpmean**2
      phipmean = volp
      icpmean = 1

      if (qs_fluct_filter_flag==1) then
         maxFilter = MAX(ppiclf_filter(1),ppiclf_filter(2),
     >                   ppiclf_filter(3))
         gkern = sqrt(rpi*maxFilter**2/
     >                (4.0d0*log(2.0d0)))**(-ppiclf_ndim)
         phipmean = gkern*phipmean
         upmean   = gkern*upmean*volp
         vpmean   = gkern*vpmean*volp
         wpmean   = gkern*wpmean*volp
         u2pmean  = gkern*u2pmean*volp
         v2pmean  = gkern*v2pmean*volp
         w2pmean  = gkern*w2pmean*volp
      endif

      return
      end

!-----------------------------------------------------------------------
!
! Neighbour sums of the fluctuation models -> means
!
!-----------------------------------------------------------------------
      subroutine ppiclf_user_DivideFluctMeans
      use ppiclf_data
!
      implicit none
!
      include "PPICLF"
!
      real*8 sum_weight
!
      if (qs_fluct_filter_flag==0) then
         sum_weight = max(dfloat(icpmean),1.d0) ! arithmetic mean
      else
         sum_weight = max(phipmean,1.0e-6)      ! volume mean
      endif
      upmean  = upmean /sum_weight
      vpmean  = vpmean /sum_weight
      wpmean  = wpmean /sum_weight
      u2pmean = u2pmean/sum_weight
      v2pmean = v2pmean/sum_weight
      w2pmean = w2pmean/sum_weight

      return
      end

!-----------------------------------------------------------------------
!
! Fields particle i projects to the gas: force and energy feedback
! (without the collision force), volume fraction and the probe fields.
!
! Energy: Ling et al. (2016), Physics of Fluids;
!         Durant et al. (2022), Journal of Applied Physics
!
!-----------------------------------------------------------------------
      subroutine ppiclf_user_Feedback(i,f_qs,f_pg,f_coll,tau_hydro,
     >                                q_gp)
      use ppiclf_data
!
      implicit none
!
      include "PPICLF"
!
      integer*4 i, k
      real*8 f_qs(3), f_pg(3), f_coll(3), tau_hydro(3), q_gp
      real*8 spl, volp, work, f_gas, up, ug
!
      spl  = ppiclf_rprop(PPICLF_R_JSPL,i)
      volp = ppiclf_rprop(PPICLF_R_JVOLP,i)

      if (feedback_flag==1) then
         ! Work of the force without its pressure-gradient part, Daoud
         ! et al. (2026). Eq. 17, with the PT model: all at the
         ! particle velocity, plus the torque. Eq. 18, without: the
         ! quasi-steady force at the particle velocity, the others at
         ! the gas velocity
         work = 0.0d0
         do k=1,3
            up = ppiclf_y(PPICLF_JVX+k-1,i)
            ug = ppiclf_rprop(PPICLF_R_JUX+k-1,i)
            f_gas = ppiclf_ydot(PPICLF_JVX+k-1,i)*rmass - f_coll(k)
            ppiclf_feedbk(PPICLF_P_JFX+k-1,i) = spl*f_gas
            if (pseudoTurb_flag>=1) then
               work = work + (f_gas - f_pg(k))*up
#if PPICLF_JOX > 0
               work = work + tau_hydro(k)*ppiclf_y(PPICLF_JOX+k-1,i)
#endif
            else
               work = work + (f_gas - f_pg(k))*ug - f_qs(k)*(ug - up)
            endif
         enddo
         ppiclf_feedbk(PPICLF_P_JE,i) = spl*(work + q_gp)
      else
         do k=1,3
            ppiclf_feedbk(PPICLF_P_JFX+k-1,i) = 0.0d0
         enddo
         ppiclf_feedbk(PPICLF_P_JE,i) = 0.0d0
      endif

      ppiclf_feedbk(PPICLF_P_JPHIP,i)  = volp*spl
      ppiclf_feedbk(PPICLF_P_JPHIPD,i) =
     >   volp*ppiclf_rprop(PPICLF_R_JRHOP,i)
      do k=1,3
         ppiclf_feedbk(PPICLF_P_JPHIPU+k-1,i) =
     >      volp*ppiclf_y(PPICLF_JVX+k-1,i)
      enddo
      ppiclf_feedbk(PPICLF_P_JPHIPT,i) = volp*ppiclf_y(PPICLF_JT,i)

      return
      end

!-----------------------------------------------------------------------
!
! Pseudo-turbulence fields particle i projects to the gas, weighted by
! its volume (slots of a tensor: 11, 12, 13, 21, ...)
!
!-----------------------------------------------------------------------
      subroutine ppiclf_user_PTFeedback(i,Rsg,Tsg,alpha_PT)
      use ppiclf_data
!
      implicit none
!
      include "PPICLF"
!
      integer*4 i, k, l, n
      real*8 Rsg(3,3), Tsg(3), alpha_PT(3,3), spl, volp
!
      spl  = ppiclf_rprop(PPICLF_R_JSPL,i)
      volp = ppiclf_rprop(PPICLF_R_JVOLP,i)
      do k=1,3
         do l=1,3
            n = 3*(k-1) + l-1
            ppiclf_feedbk(PPICLF_P_JRSG11+n,i) = Rsg(k,l)*volp*spl
            ppiclf_feedbk(PPICLF_P_JAlphaPT11+n,i) =
     >         alpha_PT(k,l)*volp*spl
         enddo
         ppiclf_feedbk(PPICLF_P_JTSG1+k-1,i) = Tsg(k)*volp*spl
      enddo

      return
      end

!-----------------------------------------------------------------------
!
! Number of local particles whose density (read from the restart dump)
! differs from the input density rhop_in, and the largest such density.
!
!-----------------------------------------------------------------------
      subroutine ppiclf_user_RestartDensity(rhop_in,nbad,rhop_bad)
      use ppiclf_data
!
      implicit none
!
      include "PPICLF"
!
      real*8 rhop_in, rhop_bad
      integer*4 nbad, i
!
      nbad = 0
      rhop_bad = -1.0d0
      do i=1,ppiclf_npart
         if (abs(ppiclf_rprop(PPICLF_R_JRHOP,i)-rhop_in) .gt.
     >       1.0d-9*rhop_in) then
            nbad = nbad + 1
            rhop_bad = max(rhop_bad,ppiclf_rprop(PPICLF_R_JRHOP,i))
         endif
      enddo
!
      return
      end
