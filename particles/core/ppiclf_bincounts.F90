      module ppiclf_bincounts
      use ModDataTypes, only: RFREAL
      contains
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_BinCounts(length,minLen,nRanks,nBins)
!
! Number of bins in x, y, z for a bin box of the given lengths: start
! from one bin and keep splitting the direction with the longest bins,
! among the directions where one more bin keeps the total within nRanks
! and the bins at least minLen long. Every step keeps the layout valid.
! No MPI and no global data (tested by tests/bin_counts).
!
      IMPLICIT NONE
!
! Input:
!
      REAL(RFREAL), intent(in) :: length(3)
      REAL(RFREAL), intent(in) :: minLen(3)
      INTEGER, intent(in) :: nRanks
!
! Output:
!
      INTEGER, intent(inout) :: nBins(3)
!
! Internal:
!
      INTEGER i, longest, total
      REAL(RFREAL)    maxLen
!
      nBins(1) = 1
      nBins(2) = 1
      nBins(3) = 1
      DO
        total   = nBins(1)*nBins(2)*nBins(3)
        longest = 0
        maxLen  = 0.0D0
        DO i = 1,3
          IF((total/nBins(i))*(nBins(i)+1) .GT. nRanks) CYCLE
          IF(length(i)/(nBins(i)+1) .LT. minLen(i)) CYCLE
          IF(length(i)/nBins(i) .GT. maxLen) THEN
            maxLen  = length(i)/nBins(i)
            longest = i
          END IF
        END DO
        IF(longest .EQ. 0) EXIT
        nBins(longest) = nBins(longest) + 1
      END DO

      RETURN
      END
      end module ppiclf_bincounts
