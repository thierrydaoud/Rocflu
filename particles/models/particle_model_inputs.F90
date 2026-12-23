!-----------------------------------------------------------------------
! Model switches and material values, set from the Rocflu input by
! PICL_InitSolver.
!-----------------------------------------------------------------------
      module particle_model_inputs
      use ModDataTypes, only: RFREAL
      implicit none
      integer :: velocity_model, qs_flag, am_flag, pg_flag,&
     &   collisional_flag, heattransfer_flag, feedback_flag,&
     &   qs_fluct_flag, rmu_flag,&
     &   rmu_fixed_param, rmu_suth_param, qs_fluct_filter_flag,&
     &   qs_fluct_filter_adapt_flag,&
     &   ViscousUnsteady_flag, ppiclf_nUnsteadyData,ppiclf_nTimeBH,&
     &   sbNearest_flag, flow_model,&
     &   HTUnsteady_flag, out_particle_flag, out_gas_flag,&
     &   out_gradgas_flag, out_model_flag
      real(RFREAL) :: rmu_ref, tref, suth, ksp, erest, youngs, poisson,&
     &   mu_slide, theta_roll
! Particle specific heat
      real(RFREAL) ppiclf_rcp_part
      real(RFREAL) OneThird
      end module particle_model_inputs
