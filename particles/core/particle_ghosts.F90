!-----------------------------------------------------------------------
! Ghost-particle counts and flags (the ghost arrays are in ppiclf_data).
!-----------------------------------------------------------------------
      module particle_ghosts
      implicit none
      INTEGER*4 PPICLF_PARTICLEMOVED
      INTEGER*4 PPICLF_NPART_GP
      LOGICAL PPICLF_GPREQUIRED
      end module particle_ghosts
