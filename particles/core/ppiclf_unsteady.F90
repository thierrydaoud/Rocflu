!-----------------------------------------------------------------------
!
! History of the viscous-unsteady and diffusive-unsteady heat transfer
! models, sized at run time (ppiclf_data_Allocate) from the input:
! ppiclf_nUnsteadyData past steps when VISCOUSUNSTEADY >= 1, none
! otherwise. ppiclf_rprop3 packs the per-particle history so it moves
! with the particle between ranks (ppiclf_user_plag2prop/prop2plag).
!
! Must come first in ppiclf.F90 (before ppiclf_data.F90): the routines
! below USE it.
!
!-----------------------------------------------------------------------
      module ppiclf_unsteady
      use ModDataTypes, only: RFREAL
      implicit none
      ! number of rprop3 entries per particle (10*ppiclf_nUnsteadyData)
      integer ppiclf_lrp3
      real(RFREAL), allocatable :: ppiclf_rprop3(:,:)
      real(RFREAL), allocatable :: ppiclf_TimeBH(:)
      real(RFREAL), allocatable :: ppiclf_drudtPlag(:,:,:)
      real(RFREAL), allocatable :: ppiclf_drudtMixt(:,:,:)
      real(RFREAL), allocatable :: ppiclf_dTdtPlag(:,:)
      real(RFREAL), allocatable :: ppiclf_dTdtMixt(:,:)
      real(RFREAL), allocatable :: ppiclf_TMixt(:,:)
      real(RFREAL), allocatable :: ppiclf_TPlag(:,:)
      end module ppiclf_unsteady
