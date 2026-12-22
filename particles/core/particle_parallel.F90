!-----------------------------------------------------------------------
! MPI communicator, rank and gslib handles of ppiclF.
!-----------------------------------------------------------------------
      module particle_parallel
      implicit none
      INTEGER*4 :: PPICLF_COMM, PPICLF_NP, PPICLF_NID = 0, PPICLF_CR_HNDL,&
     &         PPICLF_FP_HNDL, PPICLF_COMM_NID
! Rocflu's verbosity: 0 run log only, 1 detailed messages, 2 debugging
      INTEGER*4 PPICLF_VERBOSE
      end module particle_parallel
