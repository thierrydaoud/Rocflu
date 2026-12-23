      module ppiclf_neighbor
      use ModDataTypes, only: RFREAL
      use ppiclf_user_EvalNearestNeighbor_mod, only: ppiclf_user_EvalNearestNeighbor
      contains
!-----------------------------------------------------------------------
!
! Neighbour search over the collision subbins.
!
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_solve_NearestNeighborSB(i,SBt,SBs,SBl,SBn)
      use ppiclf_data
!
      use particle_globals
      IMPLICIT NONE
!
! 
! Input:
!
      INTEGER, intent(in) :: i
      INTEGER, intent(in) :: SBt
      INTEGER, intent(in) :: SBn(3)
      ! Particles of subbin s: SBl(SBs(s):SBs(s+1)-1); ghosts negative
      INTEGER, intent(in) :: SBs(0:SBt)
      INTEGER, intent(in) :: SBl(*)
! 
! Internal: 
! 
      REAL(RFREAL) xp(3), bin_xMin(3), distSQ, xdistSQ, ydistSQ, zdistSQ,&
     &       dist_total
      ! a ghost's rprop, unpacked to full length (slots a ghost does
      ! not carry stay zero)
      REAL(RFREAL) rpropj(ppiclf_lrp)
      INTEGER k, j, jp, l, iSB, jSB, kSB, loopSB, tempSB, iSBin(3)
! 
      distSQ = ppiclf_nndist**2
      rpropj = 0.0D0
      
      ! find ith particle subbin (tempSB)
      DO l = 1,3
        xp(l) = ppiclf_y(l,i)
        bin_xMin(l) = ppiclf_bin_pos(1,l)
      END DO
      DO l = 1,3
        iSBin(l) = FLOOR((xp(l) - (bin_xMin(l)&
     &         - ppiclf_nndist))/ppiclf_nndist)
      END DO
      tempSB = iSBin(1) + iSBin(2)*SBn(1) + iSBin(3)*SBn(1)*SBn(2)
      ! Loop through real particles
      DO iSB = 1,3     !to look at -1,current,+1 x-dir subbins
        DO jSB = 1,3   !to look at -1,current,+1 x-dir subbins
          DO kSB = 1,3 !to look at -1,current,+1 x-dir subbins
          ! Loops through 27 adjacent subbins
          loopSB = tempSB + (-2+iSB) + (-2+jSB)*SBn(1)& 
     &             + (-2+kSB)*SBn(1)*SBn(2)
          IF (loopSB .GT. -1 .AND. loopSB .LT. SBt) THEN
            DO k = SBs(loopSB),SBs(loopSB+1)-1
              j = SBl(k)
              IF (j .GT. 0) THEN ! Real particle
                IF (j .EQ. i) CYCLE ! Same particle
                xdistSQ = (ppiclf_cp_map(1,i)-ppiclf_cp_map(1,j))**2
                IF (xdistSQ .GT. distSQ) CYCLE
                ydistSQ = (ppiclf_cp_map(2,i)-ppiclf_cp_map(2,j))**2
                IF (ydistSQ .GT. distSQ) CYCLE
                dist_total = xdistSQ + ydistSQ
                IF (ppiclf_ndim .EQ. 3) THEN
                zdistSQ = (ppiclf_cp_map(3,i)-ppiclf_cp_map(3,j))**2
                IF (zdistSQ .GT. distSQ) CYCLE
                dist_total = dist_total+zdistSQ
                END IF
                IF (dist_total .GT. distSQ) CYCLE
                CALL ppiclf_user_EvalNearestNeighbor(i,j&
     &                                   ,ppiclf_cp_map(1,i)&
     &                                   ,ppiclf_cp_map(1+ppiclf_lrs,i)&
     &                                   ,ppiclf_cp_map(1,j)&
     &                                   ,ppiclf_cp_map(1+ppiclf_lrs,j))
              ELSE IF (j .LT. 0) THEN ! Ghost Particle
                ! Negative was just use for ghost particle indicator
                ! in subbin mapping array. Need to flip sign
                j = - j                 
                xdistSQ = (ppiclf_cp_map(1,i)-ppiclf_rprop_gp(1,j))**2
                IF (xdistSQ .GT. distSQ) CYCLE
                ydistSQ = (ppiclf_cp_map(2,i)-ppiclf_rprop_gp(2,j))**2
                IF (ydistSQ .GT. distSQ) CYCLE
                dist_total = xdistSQ + ydistSQ
                IF (ppiclf_ndim .EQ. 3) THEN
                zdistSQ = (ppiclf_cp_map(3,i)-ppiclf_rprop_gp(3,j))**2
                IF (zdistSQ .GT. distSQ) CYCLE
                dist_total = dist_total+zdistSQ
                END IF
                IF (dist_total .GT. distSQ) CYCLE
                jp = -1*j
                DO l = 1,ppiclf_lrp_ghost
                  rpropj(ppiclf_ghost_slots(l)) =&
     &              ppiclf_rprop_gp(ppiclf_lrs+l,j)
                END DO
                CALL ppiclf_user_EvalNearestNeighbor(i,jp&
     &                                 ,ppiclf_cp_map(1,i)&
     &                                 ,ppiclf_cp_map(1+ppiclf_lrs,i)&
     &                                 ,ppiclf_rprop_gp(1,j)&
     &                                 ,rpropj)
              END IF
            END DO !k
          END IF ! if loopSB is valid
        END DO !kSB
      END DO !jSB
      END DO !iSB

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_solve_SortSubbins(nent,entSB,entID,nSB,&
     &                                    SBstart,SBlist)
!
! Stable counting sort of nent (subbin, id) entries. On return the ids
! of subbin s are SBlist(SBstart(s):SBstart(s+1)-1), in entry order.
!
      IMPLICIT NONE
!
! Input:
!
      INTEGER, intent(in) :: nent
      INTEGER, intent(inout) :: nSB
      INTEGER, intent(in) :: entSB(nent)
      INTEGER, intent(in) :: entID(nent)
!
! Output:
!
      INTEGER, intent(inout) :: SBstart(0:nSB)
      INTEGER, intent(inout) :: SBlist(*)
!
! Internal:
!
      INTEGER e, sb
      INTEGER, ALLOCATABLE :: next(:)
!
      ALLOCATE(next(0:MAX(nSB-1,0)))
      DO sb = 0,nSB
        SBstart(sb) = 0
      END DO
      DO e = 1,nent
        SBstart(entSB(e)+1) = SBstart(entSB(e)+1) + 1
      END DO
      SBstart(0) = 1
      DO sb = 1,nSB
        SBstart(sb) = SBstart(sb) + SBstart(sb-1)
      END DO
      DO sb = 0,nSB-1
        next(sb) = SBstart(sb)
      END DO
      DO e = 1,nent
        sb = entSB(e)
        SBlist(next(sb)) = entID(e)
        next(sb) = next(sb) + 1
      END DO
      DEALLOCATE(next)

      RETURN
      END
      end module ppiclf_neighbor
