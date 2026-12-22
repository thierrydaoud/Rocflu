#include "PPICLF_USER.h"
#include "PPICLF_STD.h"
! Grid
      REAL*8  PPICLF_XDRANGE(2,3)
      COMMON /PPICLF_GRID_RANGE_R/ PPICLF_XDRANGE

! Overlap-grid arrays (fluid_grid, picl_grid, int_fld*, pro_fld*,
! cell_map*, part2cell_*, npart2cell) are allocatable, in module
! ppiclf_data (ppiclf_data.F90)
      COMMON /PPICLF_GRID_BIN_MAP_I/ PPICLF_NCELLS_FV2PICL,&
     &         PPICLF_NCELLS_FV2PICL_ORIG,PPICLF_NCELLS_INTERP,&
     &         PPICLF_NCELLS_PROJ
      INTEGER*4 PPICLF_NCELLS_FV2PICL, PPICLF_NCELLS_FV2PICL_ORIG,&
     &         PPICLF_NCELLS_INTERP, PPICLF_NCELLS_PROJ

      INTEGER*4 PPICLF_NFVCELLS
      COMMON /PPICLF_GRID_ORIG_CELL_N/ PPICLF_NFVCELLS

