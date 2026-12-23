!-----------------------------------------------------------------------
! Domain range and cell counts of the overlap grid (the overlap-grid
! arrays are in ppiclf_data).
!-----------------------------------------------------------------------
      module particle_overlap_grid
      use ModDataTypes, only: RFREAL
      implicit none
      REAL(RFREAL)  PPICLF_XDRANGE(2,3)
      INTEGER PPICLF_NCELLS_FV2PICL, PPICLF_NCELLS_FV2PICL_ORIG,&
     &         PPICLF_NCELLS_INTERP, PPICLF_NCELLS_PROJ
      INTEGER PPICLF_NFVCELLS
      end module particle_overlap_grid
