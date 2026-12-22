!-----------------------------------------------------------------------
! All ppiclF module variables, for routines that do not yet list the
! modules they use.
!-----------------------------------------------------------------------
      module particle_globals
      use particle_options
      use particle_parallel
      use particle_bins
      use particle_ghosts
      use particle_overlap_grid
      use particle_walls
      use particle_state
      use particle_model_inputs
      use particle_model_scratch
      implicit none
      end module particle_globals
