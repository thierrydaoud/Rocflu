#include "PPICLF_USER.h"
#include "PPICLF_STD.h"
! Particle options
      LOGICAL PPICLF_RESTART, PPICLF_OVERLAP, PPICLF_LCOMM&
     &       ,PPICLF_LINIT, PPICLF_LINTP, PPICLF_LPROJ&
     &       ,PPICLF_LSUBSUBBIN,PPICLF_EQUALDOMAIN(3)&
     &       ,PPICLF_LINPERIODIC(3), PPICLF_REMOVE_PARTICLE&
     &       ,PPICLF_BINCHANGED, PPICLF_PRINTBINVTU&
     &       ,PPICLF_READYTOSOLVE, PPICLF_ROTPERIODIC
      COMMON /PPICLF_OPT_PARAM_L/ PPICLF_RESTART, PPICLF_OVERLAP&
     &                           ,PPICLF_LCOMM, PPICLF_LINIT&
     &                           ,PPICLF_LINTP&
     &                           ,PPICLF_LPROJ& 
     &                           ,PPICLF_LSUBSUBBIN&
     &                           ,PPICLF_EQUALDOMAIN&
     &                           ,PPICLF_LINPERIODIC&
     &                           ,PPICLF_REMOVE_PARTICLE&
     &                           ,PPICLF_BINCHANGED&
     &                           ,PPICLF_PRINTBINVTU&
     &                           ,PPICLF_READYTOSOLVE&
     &                           ,PPICLF_ROTPERIODIC
      DATA PPICLF_LCOMM /.false./
      DATA PPICLF_RESTART /.false./

      INTEGER*4 PPICLF_NDIM, PPICLF_IMETHOD& 
     &         ,PPICLF_NGRIDS, PPICLF_CYCLE, PPICLF_IOSTEP&
     &         ,PPICLF_IENDIAN, PPICLF_IWALLM
      COMMON /PPICLF_OPT_PARAM_I/ PPICLF_NDIM, PPICLF_IMETHOD&
     &                           ,PPICLF_NGRIDS&
     &                           ,PPICLF_CYCLE, PPICLF_IOSTEP&
     &                           ,PPICLF_IENDIAN, PPICLF_IWALLM
      REAL*8 PPICLF_FILTER(3), PPICLF_RK3COEF(3,3),&
     &       PPICLF_DT, PPICLF_TIME, PPICLF_NNDIST,&
     &       PPICLF_INTERP_DCHK(3)
      REAL*8 PPICLF_RK3ARK(3), PPICLF_RK3DTRK(3)
! Rotational periodic planes: outward unit normal, and the rotation
! that takes a particle past the plane back in through the other one
      REAL*8 PPICLF_ROTNORMAL(3,2), PPICLF_ROTMATRIX(3,3,2)
! and the in-plane direction pointing away from the axis, the axis,
! and the sector angle
      REAL*8 PPICLF_ROTRADIAL(3,2), PPICLF_ROTAXIS(3), PPICLF_ROTANGLE
      COMMON /PPICLF_OPT_PARAM_R/ PPICLF_FILTER&
     &                           ,PPICLF_RK3COEF, PPICLF_DT&
     &                           ,PPICLF_TIME, PPICLF_NNDIST&
     &                           ,PPICLF_RK3ARK&
     &                           ,PPICLF_INTERP_DCHK&
     &                           ,PPICLF_RK3DTRK&
     &                           ,PPICLF_ROTNORMAL, PPICLF_ROTMATRIX&
     &                           ,PPICLF_ROTRADIAL, PPICLF_ROTAXIS&
     &                           ,PPICLF_ROTANGLE
