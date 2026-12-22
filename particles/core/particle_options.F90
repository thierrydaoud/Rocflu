!-----------------------------------------------------------------------
! Run options, time integration and rotational periodicity of ppiclF.
!-----------------------------------------------------------------------
      module particle_options
      implicit none
      LOGICAL :: PPICLF_RESTART = .false., PPICLF_OVERLAP,&
     &       PPICLF_LCOMM = .false.,&
     &       PPICLF_LINIT, PPICLF_LINTP, PPICLF_LPROJ,&
     &       PPICLF_LSUBSUBBIN, PPICLF_EQUALDOMAIN(3),&
     &       PPICLF_LINPERIODIC(3), PPICLF_REMOVE_PARTICLE,&
     &       PPICLF_BINCHANGED, PPICLF_PRINTBINVTU,&
     &       PPICLF_READYTOSOLVE, PPICLF_ROTPERIODIC
      INTEGER*4 PPICLF_NDIM, PPICLF_IMETHOD,&
     &         PPICLF_NGRIDS, PPICLF_CYCLE, PPICLF_IOSTEP,&
     &         PPICLF_IENDIAN, PPICLF_IWALLM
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
! Number of the next restart dump (ppiclf_io)
      integer*4 istartout
      end module particle_options
