!-----------------------------------------------------------------------
! Ghost-particle counts and flags (the ghost arrays are in ppiclf_data).
!-----------------------------------------------------------------------
      module particle_ghosts
      implicit none
      INTEGER PPICLF_PARTICLEMOVED
      INTEGER PPICLF_NPART_GP
      LOGICAL PPICLF_GPREQUIRED
      end module particle_ghosts
