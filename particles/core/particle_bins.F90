!-----------------------------------------------------------------------
! Bins: their number, size and extent.
!-----------------------------------------------------------------------
      module particle_bins
      implicit none
      INTEGER*4 PPICLF_N_BINS(3)
      REAL*8 PPICLF_BINS_DX(3), PPICLF_BINB(6), PPICLF_BIN_POS(2,3),&
     &       PPICLF_PREVIOUSBINB(6)
      end module particle_bins
