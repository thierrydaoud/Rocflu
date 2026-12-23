      module ppiclf_user_subbinMap_mod
      use ModDataTypes, only: RFREAL
      use ppiclf_neighbor, only: ppiclf_solve_SortSubbins
      contains
!-----------------------------------------------------------------------
!
! Created Oct. 18, 2024
!
! Subroutine to map both real and ghost particles to subbins
! for nearest neighbor search
!
!-----------------------------------------------------------------------
!
      SUBROUTINE ppiclf_user_subbinMap(i_Bin, n_SBin, tot_SBin,&
     &                                  SBin_start, SBin_list)
      use ppiclf_data
!
      use particle_globals
      IMPLICIT NONE
!
!
! Input:
!
      ! On return, particles of subbin s are
      ! SBin_list(SBin_start(s):SBin_start(s+1)-1): real particles in
      ! index order, then ghosts as negative indices
      INTEGER, intent(inout) :: SBin_start( 0 : (&
     & (FLOOR((ppiclf_bins_dx(1)+2*ppiclf_nndist)/ppiclf_nndist)&
     &        + 1) *&
     & (FLOOR((ppiclf_bins_dx(2)+2*ppiclf_nndist)/ppiclf_nndist)&
     &        + 1) *&
     & (FLOOR((ppiclf_bins_dx(3)+2*ppiclf_nndist)/ppiclf_nndist)&
     &       + 1) ))
      INTEGER, intent(inout) :: SBin_list(ppiclf_npart+ppiclf_npart_gp)
      INTEGER, intent(inout) :: i_Bin(3)
      INTEGER, intent(inout) :: n_SBin(3)
      INTEGER, intent(inout) :: tot_SBin
!
! Internal:
!
      REAL(RFREAL)    xp(3), bin_xMin(3)
      INTEGER temp_SBin, i_SBin(3),ibinTemp, i, j, k, l 
      INTEGER nent, entSB(ppiclf_npart+ppiclf_npart_gp),&
     &          entID(ppiclf_npart+ppiclf_npart_gp)

!
! Code:
!
        ! Determine ppiclf bin in each dimension for this processor
        ! All real particles are in the same bin.  Look at 1st r particle
        DO l = 1,3
            i_Bin(l) = FLOOR((ppiclf_y(l,1) - ppiclf_binb(2*l-1))&
     &                 /ppiclf_bins_dx(l))
            bin_xMin(l) = ppiclf_binb(2*l-1)+i_Bin(l)*ppiclf_bins_dx(l) 
        END DO 
        ! Determine the number of subbins in each dimension
        DO l = 1,3
          n_SBin(l) = FLOOR((ppiclf_bins_dx(l)+2*ppiclf_nndist)&
     &                     /ppiclf_nndist) + 1
        END DO

        ! Determine total number of subbins
        tot_SBin = n_SBin(1)*n_SBin(2)*n_SBin(3)
        nent = 0

        ! Map each real particle to a subbin
        DO i = 1 , ppiclf_npart
           DO l = 1,3
              xp(l) = ppiclf_y(l,i)
           END DO 
           ! Determine subbin
           DO l = 1,3
              i_SBin(l) = FLOOR((xp(l) - (bin_xMin(l)& 
     &        - ppiclf_nndist))/ppiclf_nndist) 
           END DO
           temp_SBin = i_SBin(1) + n_SBin(1)*i_SBin(2) +&
     &                n_SBin(1)*n_SBin(2)*i_SBin(3)
           nent = nent + 1
           entSB(nent) = temp_SBin
           entID(nent) = i
        END DO ! real particle loop


        ! Map each ghost particle to a subbin
        DO i = 1 , ppiclf_npart_gp
          DO l = 1,3
            xp(l) = ppiclf_rprop_gp(l,i)
          END DO
          ! Only map ghost particles within one neighborwidth
          ! from bin edge to subbins. All others are outside
          ! of collision search distance.
          IF (xp(1) .GT. (bin_xMin(1)-ppiclf_nndist)&
     &  .AND. xp(2) .GT. (bin_xMin(2)-ppiclf_nndist)&
     &  .AND. xp(3) .GT. (bin_xMin(3)-ppiclf_nndist)&
     &  .AND. xp(1) .LT. (bin_xMin(1)+ppiclf_bins_dx(1)+ppiclf_nndist)&
     &  .AND. xp(2) .LT. (bin_xMin(2)+ppiclf_bins_dx(2)+ppiclf_nndist)&
     &  .AND. xp(3) .LT. (bin_xMin(3)+ppiclf_bins_dx(3)+ppiclf_nndist)&
     &        ) THEN
            ! Determine subbin
            DO l = 1,3
              i_SBin(l) = FLOOR((xp(l) - (bin_xMin(l)& 
     &        - ppiclf_nndist))/ppiclf_nndist) 
            END DO
            temp_SBin = i_SBin(1) + n_SBin(1)*i_SBin(2) +&
     &                 n_SBin(1)*n_SBin(2)*i_SBin(3)
            nent = nent + 1
            entSB(nent) = temp_SBin
            ! negative in subbin map means it is ghost particle
            entID(nent) = -i
          END IF 
        END DO ! gp loop

        CALL ppiclf_solve_SortSubbins(nent,entSB,entID,tot_SBin,&
     &                                SBin_start,SBin_list)

      RETURN
      END 
      end module ppiclf_user_subbinMap_mod
