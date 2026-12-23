#include "PPICLF_USER.h"
#include "PPICLF_STD.h"
      module ppiclf_comm
      use ModDataTypes, only: RFREAL
      use ppiclf_bincounts, only: ppiclf_comm_BinCounts
      use ppiclf_data, only: ppiclf_data_GrowCell, ppiclf_data_GrowFV,&
           &  ppiclf_data_GrowGhost, ppiclf_data_GrowPart,&
           &  ppiclf_data_SetGridRows
      use ppiclf_io, only: ppiclf_io_OutputDiagGrid
      use ppiclf_op, only: ppiclf_copy, ppiclf_exittr, ppiclf_gop,&
           &  ppiclf_icopy, ppiclf_iglmax, ppiclf_iglsum, ppiclf_prints,&
           &  ppiclf_vlmax, ppiclf_vlmin
      contains
!-----------------------------------------------------------------------
#ifdef PPICLC
      SUBROUTINE ppiclf_comm_InitMPI(comm,id,np,verbose)&
     & bind(C, name="ppiclc_comm_InitMPI")
#else
      SUBROUTINE ppiclf_comm_InitMPI(comm,id,np,verbose)
#endif
      use ppiclf_data
!
!     This subroutine is called from rocflu/RFLU_InitFlowSolver.F90
!
      use particle_globals
      IMPLICIT NONE
!
!
! Input: 
!
      INTEGER, intent(in) :: comm
      INTEGER, intent(in) :: id
      INTEGER, intent(in) :: np
      INTEGER, intent(in) :: verbose
!
! Code:
!
      ! Ensures a later subroutine init wasn't called out of order
      IF (PPICLF_LINIT .OR. PPICLF_OVERLAP)&
     &   CALL ppiclf_exittr('InitMPI must be called first$',0.0d0,0)

      ! set ppiclf_processor information
      ppiclf_comm = comm
      ppiclf_nid  = id
      ppiclf_np   = np
      ppiclf_verbose = verbose

      ! GSlib call
      CALL ppiclf_prints('   *Begin InitCrystal$')
         CALL ppiclf_comm_InitCrystal
      CALL ppiclf_prints('    End InitCrystal$')

      ! check to make sure subroutine is called in correct order later
      ! on in the code sequence
      PPICLF_LCOMM = .TRUE.

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_InitCrystal
      use ppiclf_data
!
!     This subroutine is called form ppiclf_comm_InitMPI
!
      use particle_globals
      IMPLICIT NONE
!

!
! Code:
!
      ! GSlib call to setup crystal router for communication across
      ! processors
      CALL pfgslib_crystal_setup(ppiclf_cr_hndl,ppiclf_comm,ppiclf_np)

      RETURN
      END
!-----------------------------------------------------------------------
#ifdef PPICLC
      SUBROUTINE ppiclf_comm_InitOverlapGrid(ncell,nrow,fluidGrid,&
     &                                       domainRange,periodic)&
     & bind(C, name="ppiclc_comm_InitOverlapGrid")
#else
      SUBROUTINE ppiclf_comm_InitOverlapGrid(ncell,nrow,fluidGrid,&
     &                                       domainRange,periodic)
#endif
      use ppiclf_data
!
! This subroutine is called from particles/coupling/PICL_InitSolver.F90
!
      use particle_globals
      IMPLICIT NONE
!
!
! Input:
!
      INTEGER, intent(inout) :: ncell
      INTEGER, intent(inout) :: nrow
      REAL(RFREAL), intent(in) :: fluidGrid(nrow,ncell)
      ! Indicies 1-3: Centroid x,y,z position
      ! Indicies 4-6: Max cell dx,dy,dz based on any vertex combination
      ! Index      7: Cell Volume 
      ! Index      8: number of boundary faces of the cell, then per
      !               face (ppiclf_bflen): outward normal, centroid,
      !               patch (negative for a particle wall)
      REAL(RFREAL), intent(in) :: domainRange(2,3)
      ! min, max of the whole fluid domain in x, y, z
      LOGICAL, intent(in) :: periodic(3)
      ! .TRUE.: the domain is periodic in x, y, z
!
! External:
!
      INTEGER ie, i, ierr
!
      ppiclf_overlap = .TRUE.

      IF(.NOT. PPICLF_LCOMM)&
     & CALL ppiclf_exittr('InitMPI must be before InitOverlap$',0.0d0,0)
      IF(.NOT. PPICLF_LINIT)&
     & CALL ppiclf_exittr('InitParticle must be before InitOverlap$'&
     &                  ,0.0d0,0)

      IF(ncell .LT. 0)&
     &  CALL ppiclf_exittr('InitOverlap: negative cell count$',0.0d0,&
     &                     ncell)
      ! Domain extent: limits the bins, and the periodic shift
      ! (InitParticle set no limits and no periodicity)
      DO i = 1,3
        ppiclf_xdrange(1,i) = domainRange(1,i)
        ppiclf_xdrange(2,i) = domainRange(2,i)
        IF(periodic(i)) THEN
          IF(domainRange(1,i) .GE. domainRange(2,i))&
     &      CALL ppiclf_exittr('Periodic direction needs min < max$',&
     &                         domainRange(1,i),i)
          ppiclf_linperiodic(i) = .TRUE.
        END IF
      END DO

      IF(nrow .LT. 8 .OR. MOD(nrow-8,ppiclf_bflen) .NE. 0)&
     &  CALL ppiclf_exittr('InitOverlap: bad row count$',0.0d0,nrow)
      CALL ppiclf_data_SetGridRows(nrow)

      ! Arrays indexed by the fluid solver's cells: exactly ncell
      CALL ppiclf_data_GrowFV(ncell)

      ! Number of finite volume cells from fluid solver
      ppiclf_nFVCells = ncell

      DO ie=1,ppiclf_nFVCells
        DO i = 1,nrow
          ppiclf_fluid_grid(i,ie) = fluidGrid(i,ie)
        END DO
      END DO

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_InitRotPeriodic(normal,rotation,radial,&
     &                                       axis)
      use ppiclf_data
!
! This subroutine is called from particles/coupling/PICL_InitSolver.F90
!
      use particle_globals
      IMPLICIT NONE
!
!
! Input:
!
      REAL(RFREAL), intent(in) :: normal(3,2)
      ! outward unit normal of each rotational periodic plane
      REAL(RFREAL), intent(in) :: rotation(3,3,2)
      ! rotation taking each plane onto the other one
      REAL(RFREAL), intent(in) :: radial(3,2)
      ! unit vector in each plane, perpendicular to the axis, pointing
      ! away from it
      REAL(RFREAL), intent(in) :: axis(3)
      ! unit vector of the rotation axis
!
! Internal:
!
      REAL(RFREAL) prod(3,3)
      INTEGER i
!
      ppiclf_rotnormal   = normal
      ppiclf_rotmatrix   = rotation
      ppiclf_rotradial   = radial
      ppiclf_rotaxis     = axis
      ppiclf_rotperiodic = .TRUE.
      ! The two rotations must be inverse to each other
      prod = MATMUL(rotation(:,:,1),rotation(:,:,2))
      DO i = 1,3
        prod(i,i) = prod(i,i) - 1.0D0
      END DO
      IF(MAXVAL(ABS(prod)) .GT. 1.0D-12) CALL ppiclf_exittr(&
     &  'Rotational periodic planes: rotations not inverse$',&
     &  MAXVAL(ABS(prod)),0)
      ppiclf_rotangle = ACOS(MIN(1.0D0,MAX(-1.0D0,&
     &  0.5D0*(rotation(1,1,1)+rotation(2,2,1)+rotation(3,3,1)-1.0D0))))

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_RotMatrix(m,rot)
      use ppiclf_data
!
! Rotation of image m: plane-1 rotation applied m times (m > 0), plane-2
! rotation -m times (m < 0), identity for m = 0
!
      use particle_globals
      IMPLICIT NONE
!
!
      INTEGER, intent(in) :: m
      INTEGER k, i
      REAL(RFREAL), intent(inout) :: rot(3,3)
!
      rot = 0.0D0
      DO i = 1,3
        rot(i,i) = 1.0D0
      END DO
      DO k = 1,ABS(m)
        IF(m .GT. 0) THEN
          rot = MATMUL(ppiclf_rotmatrix(:,:,1),rot)
        ELSE
          rot = MATMUL(ppiclf_rotmatrix(:,:,2),rot)
        END IF
      END DO

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_RotImageGeom(m,grid,center,celllen)
      use ppiclf_data
!
! Centroid and axis-aligned cell lengths of image m of a fluid cell
! (grid: centroid, lengths, volume as in ppiclf_fluid_grid)
!
      use particle_globals
      IMPLICIT NONE
!
!
      INTEGER, intent(in) :: m
      REAL(RFREAL), intent(in) :: grid(7)
      REAL(RFREAL), intent(inout) :: center(3)
      REAL(RFREAL), intent(inout) :: celllen(3)
      REAL(RFREAL) rot(3,3)
!
      CALL ppiclf_comm_RotMatrix(m,rot)
      center  = MATMUL(rot,grid(1:3))
      celllen = MATMUL(ABS(rot),grid(4:6))

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_RotImageFaces(m,grid)
      use ppiclf_data
!
! Boundary faces of image m of a cell (rows 9 on of ppiclf_picl_grid):
! normals and centroids rotated
!
      use particle_globals
      IMPLICIT NONE
!
!
      INTEGER, intent(in) :: m
      INTEGER k, b
      REAL(RFREAL), intent(inout) :: grid(*)
      REAL(RFREAL) rot(3,3)
!
      IF(NINT(grid(8)) .EQ. 0) RETURN
      CALL ppiclf_comm_RotMatrix(m,rot)
      DO k = 1,NINT(grid(8))
        b = 8 + (k-1)*ppiclf_bflen
        grid(b+1:b+3) = MATMUL(rot,grid(b+1:b+3))
        grid(b+4:b+6) = MATMUL(rot,grid(b+4:b+6))
      END DO

      RETURN
      END
!-----------------------------------------------------------------------
      REAL(RFREAL) FUNCTION ppiclf_comm_SectorDist(q)
      use ppiclf_data
!
! Distance from point q to the periodic sector (0 inside), ignoring the
! coordinate along the axis
!
      use particle_globals
      IMPLICIT NONE
!
!
      REAL(RFREAL), intent(in) :: q(3)
      REAL(RFREAL) p(3), d(2), t
      INTEGER i
!
      p = q - DOT_PRODUCT(q,ppiclf_rotaxis)*ppiclf_rotaxis
      IF(DOT_PRODUCT(p,ppiclf_rotnormal(:,1)) .LE. 0.0D0 .AND.&
     &   DOT_PRODUCT(p,ppiclf_rotnormal(:,2)) .LE. 0.0D0) THEN
        ppiclf_comm_SectorDist = 0.0D0
        RETURN
      END IF
      ! Outside: the nearest point is on one of the two half-planes
      DO i = 1,2
        t = DOT_PRODUCT(p,ppiclf_rotradial(:,i))
        IF(t .GE. 0.0D0) THEN
          d(i) = ABS(DOT_PRODUCT(p,ppiclf_rotnormal(:,i)))
        ELSE
          d(i) = SQRT(DOT_PRODUCT(p,p))
        END IF
      END DO
      ppiclf_comm_SectorDist = MIN(d(1),d(2))

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_RotImages(ie,reach,nimg,mimg,maximg)
      use ppiclf_data
!
! Images of fluid cell ie to map (ppiclf_comm_RotImagesOf its centroid)
!
      use particle_globals
      IMPLICIT NONE
!
!
      INTEGER, intent(in) :: ie
      INTEGER, intent(inout) :: nimg
      INTEGER, intent(in) :: maximg
      INTEGER, intent(inout) :: mimg(maximg)
      REAL(RFREAL), intent(in) :: reach
!
      CALL ppiclf_comm_RotImagesOf(ppiclf_fluid_grid(1:3,ie),reach,&
     &                             nimg,mimg,maximg)

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_RotImagesOf(x,reach,nimg,mimg,maximg)
      use ppiclf_data
!
! Images of point x: m = 0 (x itself), then every rotation (m > 0 by
! plane 1, m < 0 by plane 2, up to 180 degrees) that puts x within reach
! of the sector
!
      use particle_globals
      IMPLICIT NONE
!
!
      INTEGER, intent(inout) :: nimg
      INTEGER, intent(in) :: maximg
      INTEGER, intent(inout) :: mimg(maximg)
      INTEGER k, isgn, iplane
      REAL(RFREAL), intent(in) :: x(3)
      REAL(RFREAL), intent(in) :: reach
      REAL(RFREAL) q(3)
!
      nimg = 1
      mimg(1) = 0
      IF(.NOT. ppiclf_rotperiodic) RETURN
      DO isgn = 1,-1,-2
        iplane = 1
        IF(isgn .LT. 0) iplane = 2
        q = x
        DO k = 1,maximg
          IF(k*ppiclf_rotangle .GT. ACOS(-1.0D0) + 1.0D-9) EXIT
          ! 180 degrees: one image, from plane 1
          IF(isgn .LT. 0 .AND. k*ppiclf_rotangle .GT.&
     &       ACOS(-1.0D0) - 1.0D-9) EXIT
          q = MATMUL(ppiclf_rotmatrix(:,:,iplane),q)
          IF(ppiclf_comm_SectorDist(q) .GT. reach) EXIT
          nimg = nimg + 1
          IF(nimg .GT. maximg) CALL ppiclf_exittr(&
     &      'Too many rotational images of a point$',0.0d0,nimg)
          mimg(nimg) = isgn*k
        END DO
      END DO

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_CreateBin
      use ppiclf_data
!
! This subroutine is called from ppiclf_solve_InitSolve
!
      use particle_globals
      IMPLICIT NONE
!
!
! Internal:
!
      INTEGER ix, iy, iz, npt_total, i, j, k, idum, jdum, kdum,&
     &          BinCheck, myBin, b
      REAL(RFREAL)    xmin, ymin, zmin, xmax, ymax, zmax, temp1, temp2,&
     &          binb_length(3), BinMinLen(3), periodicDistCheck,&
     &          BinBuffer(3), extent(6), work(6)
      LOGICAL   lowNear, highNear
!

      ix = 1
      iy = 2
      iz = 3
        
      ! iglsum is integer global sum across MPI ranks.
      npt_total = ppiclf_iglsum((/ppiclf_npart/),1)

      ! Bin must be larger than nearest neighbor search distance
      ! and the ppiclf_filter(1:3).  This makes a buffer around the bin
      ! domain. Increase if you desire to bin less frequently.
      ! ppiclf_filter is 2x cell length in each direction
      DO i = 1,3
        BinMinLen(i) = MAX(ppiclf_filter(i),ppiclf_nndist)
        ! Need ppiclf_filter to make sure you have 1 layer
        ! of outer fluid cells
        ! Need ppiclf_nndist/2 to ensure BinMinLen is never violated.
        ! Use 0.51 rather than 0.5 so a single-particle bin domain
        ! (2*BinBuffer) is strictly larger than BinMinLen; at exactly
        ! 0.5, round-off can make FLOOR(binb_length/BinMinLen) = 0.
        BinBuffer(i) = 0.51D0*BinMinLen(i)
      END DO

      xmin =  1D10
      ymin =  1D10
      zmin =  1D10
      xmax = -1D10
      ymax = -1D10
      zmax = -1D10

      ! Looping through particles on this processor
      ! to find bin boundary locations
      DO i=1,ppiclf_npart
         ! Finding min/max particle extremes.
         ! Add buffer so that layers of outer cells 
         ! are available for interpolation/projection.
         temp1 = ppiclf_y(ix,i) - BinBuffer(ix)
         temp2 = ppiclf_y(ix,i) + BinBuffer(ix)
         IF(temp1 .LT. xmin) xmin = temp1
         IF(temp2 .GT. xmax) xmax = temp2

         temp1 = ppiclf_y(iy,i) - BinBuffer(iy)
         temp2 = ppiclf_y(iy,i) + BinBuffer(iy)
         IF(temp1 .LT. ymin) ymin = temp1
         IF(temp2 .GT. ymax) ymax = temp2

         temp1 = ppiclf_y(iz,i) - BinBuffer(iz)
         temp2 = ppiclf_y(iz,i) + BinBuffer(iz)
         IF(temp1 .LT. zmin) zmin = temp1
         IF(temp2 .GT. zmax) zmax = temp2
      END DO

      ! Finds global bin domain boundaries across MPI ranks, in one
      ! reduction: the minimum of the mins and of the negated maxes
      extent(1) =  xmin
      extent(2) =  ymin
      extent(3) =  zmin
      extent(4) = -xmax
      extent(5) = -ymax
      extent(6) = -zmax
      CALL ppiclf_gop(extent,work,'m  ',6)
      ppiclf_binb(1) =  extent(1)
      ppiclf_binb(2) = -extent(4)
      ppiclf_binb(3) =  extent(2)
      ppiclf_binb(4) = -extent(5)
      ppiclf_binb(5) =  extent(3)
      ppiclf_binb(6) = -extent(6)

      ! Restart: the box of the dump (ppiclf_restart_bins), then the bins
      ! are built from it as below
      IF(ppiclf_restart_bins) THEN
        ppiclf_binb(1:6) = ppiclf_restart_binb(1:6)
        ppiclf_restart_bins = .FALSE.
        ppiclf_previousbinb(1) =  1.0D9
        ppiclf_previousbinb(2) = -1.0D9
        ppiclf_previousbinb(3) =  1.0D9
        ppiclf_previousbinb(4) = -1.0D9
        ppiclf_previousbinb(5) =  1.0D9
        ppiclf_previousbinb(6) = -1.0D9
      END IF

      ! If all particles within last RK Stage binbound, do not calculate
      ! bins again and do not remap overlap grid.
      BinCheck = 0
      DO i = 1,3
        IF((ppiclf_binb(2*i-1) + BinBuffer(i)) .LT.&
     &                             ppiclf_previousbinb(2*i-1)) THEN
          BinCheck = 1
          EXIT
        END IF
        IF((ppiclf_binb(2*i)   - BinBuffer(i)) .GT.&
     &                             ppiclf_previousbinb(2*i)) THEN
          BinCheck = 1
          EXIT
        END IF
      END DO

      ! A particle in a bin without a rank (ppiclf_solve_InitSolve)
      IF(ppiclf_forcebins) BinCheck = 1

      ! Same on every rank (global bin boxes), so no reduction needed
      IF(BinCheck .EQ. 0) THEN
        DO i = 1,3
          ppiclf_binb(2*i-1) = ppiclf_previousbinb(2*i-1)
          ppiclf_binb(2*i)   = ppiclf_previousbinb(2*i)
        END DO
        ppiclf_binchanged = .FALSE.
        RETURN
      ELSE
        ppiclf_binchanged  = .TRUE.
        ppiclf_printbinvtu = .TRUE.
      END IF

      ! Ensuring ppiclf_binb not greater than 
      ! cartesian fluid domain extremes.
      ! If dist within ppiclf_nndist, set ppiclf_binb
      ! equal to fluid domain for periodic ghost particles.
      ! Needed to know when to use linear periodic
      
      ppiclf_EqualDomain(1) = .FALSE.
      ppiclf_EqualDomain(2) = .FALSE.
      ppiclf_EqualDomain(3) = .FALSE.

      ! Linear periodic: the box is the whole period as soon as one
      ! edge is near a face (the wrap needs box length = period), else
      ! it stays clear of both faces.
      ! Non-periodic: snapped outwards only, since a particle can be
      ! just outside the fluid domain (its centre pushed past a wall in
      ! a soft contact) and cutting the box back would leave it in no
      ! bin.
      DO i = 1,3
        periodicDistCheck = MAX(ppiclf_nndist,ppiclf_filter(i))
        lowNear  = ppiclf_binb(i*2-1) - periodicDistCheck .LE.&
     &             ppiclf_xdrange(1,i)
        highNear = ppiclf_binb(i*2) + periodicDistCheck .GE.&
     &             ppiclf_xdrange(2,i)
        IF(ppiclf_linperiodic(i)) THEN
          IF(lowNear .OR. highNear) THEN
            ppiclf_binb(i*2-1) = ppiclf_xdrange(1,i)
            ppiclf_binb(i*2)   = ppiclf_xdrange(2,i)
          END IF
          ppiclf_EqualDomain(i) = lowNear .OR. highNear
        ELSE
          IF(lowNear) ppiclf_binb(i*2-1) =&
     &      MIN(ppiclf_binb(i*2-1),ppiclf_xdrange(1,i))
          IF(highNear) ppiclf_binb(i*2) =&
     &      MAX(ppiclf_binb(i*2),ppiclf_xdrange(2,i))
          ppiclf_EqualDomain(i) = lowNear .AND. highNear
        END IF
      END DO

      ! Set previous bin bound for next RK Stage check
      DO i = 1,6
        ppiclf_previousbinb(i) = ppiclf_binb(i)
      END DO

      ! Return from subroutine if no particles present      
      IF(npt_total .LT. 1) RETURN

      ! Find ppiclf bin domain lengths
      DO i = 1,3
        binb_length(i) = ppiclf_binb(2*i) - ppiclf_binb(2*i-1)
        ! 2D: z is inactive, so it is never split and sets no minimum
        IF(i .EQ. 3 .AND. ppiclf_ndim .EQ. 2)&
     &    BinMinLen(3) = binb_length(3)
        IF(binb_length(i) .LT. BinMinLen(i)) THEN
          CALL ppiclf_exittr('BinMinLen() criteria violated.',0.0D0,0)
        END IF
      END DO

      CALL ppiclf_comm_BinCounts(binb_length,BinMinLen,ppiclf_np,&
     &                           ppiclf_n_bins)
      DO i = 1,3
        ppiclf_bins_dx(i) = binb_length(i)/ppiclf_n_bins(i)
      END DO
      CALL ppiclf_comm_SetBinRanks(binb_length,BinMinLen)

! CALL ActiveBinCounter
! End active bin check loop
! CALL BinToProcessorMap
      ! *** AVERY
      ! Find this processor's x,y,z bin indicies
      ! This rank's bin; without one, an empty box
      myBin = -1
      DO b = 0,UBOUND(ppiclf_bin_rank,1)
        IF(ppiclf_bin_rank(b) .EQ. ppiclf_nid) myBin = b
      END DO
      IF(myBin .LT. 0) THEN
        DO i = 1,3
          ppiclf_bin_pos(1,i) =  1.0D30
          ppiclf_bin_pos(2,i) = -1.0D30
        END DO
        RETURN
      END IF
      idum = modulo(myBin,ppiclf_n_bins(1))
      jdum = modulo(myBin/ppiclf_n_bins(1),ppiclf_n_bins(2))
      kdum = myBin/(ppiclf_n_bins(1)*ppiclf_n_bins(2))

      ! Calculate this processor's bin min/max position in each dimension.
      ! Note that this value stays with this MPI rank.
      ppiclf_bin_pos(1,1) = ppiclf_binb(1) + idum    *ppiclf_bins_dx(1)
      ppiclf_bin_pos(2,1) = ppiclf_binb(1) + (idum+1)*ppiclf_bins_dx(1)
      ppiclf_bin_pos(1,2) = ppiclf_binb(3) + jdum    *ppiclf_bins_dx(2)
      ppiclf_bin_pos(2,2) = ppiclf_binb(3) + (jdum+1)*ppiclf_bins_dx(2)
      ppiclf_bin_pos(1,3) = ppiclf_binb(5) + kdum    *ppiclf_bins_dx(3)
      ppiclf_bin_pos(2,3) = ppiclf_binb(5) + (kdum+1)*ppiclf_bins_dx(3)

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_SetBinRanks(length,minLen)
      use ppiclf_data
!
! Bin -> rank table for the bin box of the given lengths: the finest
! layout (bin budgets from the rank count up to 4x, within the minimum
! bin lengths) whose bins with particles fit the ranks; only those bins
! get a rank, numbered in bin order.
!
      use particle_globals
      IMPLICIT NONE
!
!
! Input:
!
      REAL(RFREAL), intent(in) :: length(3)
      REAL(RFREAL), intent(in) :: minLen(3)
!
! Internal:
!
      INTEGER nbins, b, l, budget, maxBins, nActive, nTry(3),&
     &          nBest(3)
      INTEGER, ALLOCATABLE :: counts(:)
!
      maxBins = 1
      DO l = 1,3
        maxBins = maxBins*MAX(1,INT(length(l)/minLen(l)))
      END DO
      maxBins = MIN(maxBins,4*ppiclf_np)
      nBest = ppiclf_n_bins
      budget = ppiclf_np
      DO
        budget = MAX(budget+1,NINT(1.05D0*budget))
        IF(budget .GT. maxBins) EXIT
        CALL ppiclf_comm_BinCounts(length,minLen,budget,nTry)
        nbins = nTry(1)*nTry(2)*nTry(3)
        IF(nbins .LE. nBest(1)*nBest(2)*nBest(3)) CYCLE
        ALLOCATE(counts(0:nbins-1))
        CALL ppiclf_comm_CountBinParticles(length,nTry,counts)
        nActive = COUNT(counts .GT. 0)
        DEALLOCATE(counts)
        IF(nActive .LE. ppiclf_np) nBest = nTry
      END DO
      ppiclf_n_bins = nBest
      DO l = 1,3
        ppiclf_bins_dx(l) = length(l)/ppiclf_n_bins(l)
      END DO

      nbins = ppiclf_n_bins(1)*ppiclf_n_bins(2)*ppiclf_n_bins(3)
      IF(ALLOCATED(ppiclf_bin_rank)) DEALLOCATE(ppiclf_bin_rank)
      ALLOCATE(ppiclf_bin_rank(0:nbins-1))
      ALLOCATE(counts(0:nbins-1))
      CALL ppiclf_comm_CountBinParticles(length,ppiclf_n_bins,counts)
      nActive = 0
      DO b = 0,nbins-1
        ppiclf_bin_rank(b) = -1
        IF(counts(b) .GT. 0) THEN
          ppiclf_bin_rank(b) = nActive
          nActive = nActive + 1
        END IF
      END DO
      DEALLOCATE(counts)

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_CountBinParticles(length,nb,counts)
      use ppiclf_data
!
! Particles of all ranks in each bin of an nb(1) x nb(2) x nb(3) layout
! of the bin box (ppiclf_binb, lengths given), bins numbered from 0.
!
      use particle_globals
      use mpi
      IMPLICIT NONE
!
! Input:
!
      REAL(RFREAL), intent(in) :: length(3)
      INTEGER, intent(in) :: nb(3)
!
! Output:
!
      INTEGER, intent(inout) :: counts(0:*)
!
! Internal:
!
      INTEGER i, l, b, ib(3), nbins, ierr
      INTEGER, ALLOCATABLE :: local(:)
!
      nbins = nb(1)*nb(2)*nb(3)
      ALLOCATE(local(0:nbins-1))
      local = 0
      DO i = 1,ppiclf_npart
        DO l = 1,3
          ib(l) = FLOOR((ppiclf_y(l,i)-ppiclf_binb(2*l-1))&
     &                  /(length(l)/nb(l)))
          ib(l) = MAX(0,MIN(nb(l)-1,ib(l)))
        END DO
        b = ib(1) + nb(1)*ib(2) + nb(1)*nb(2)*ib(3)
        local(b) = local(b) + 1
      END DO
      CALL MPI_ALLREDUCE(local,counts,nbins,MPI_INTEGER,MPI_SUM,&
     &                   ppiclf_comm,ierr)
      DEALLOCATE(local)

      RETURN
      END
!-----------------------------------------------------------------------
      INTEGER FUNCTION ppiclf_comm_BinRank(ii,jj,kk)
      use ppiclf_data
!
! Rank of bin (ii,jj,kk) from the table, -1 if the bin has no rank.
! Indices past the bins give the bin number itself (no table entry).
!
      use particle_globals
      IMPLICIT NONE
!
!
! Input:
!
      INTEGER, intent(in) :: ii
      INTEGER, intent(in) :: jj
      INTEGER, intent(in) :: kk
!
! Internal:
!
      INTEGER b
!
      b = ii + ppiclf_n_bins(1)*jj&
     &  + ppiclf_n_bins(1)*ppiclf_n_bins(2)*kk
      ppiclf_comm_BinRank = b
      IF(.NOT. ALLOCATED(ppiclf_bin_rank)) RETURN
      IF(b .LT. LBOUND(ppiclf_bin_rank,1) .OR.&
     &   b .GT. UBOUND(ppiclf_bin_rank,1)) RETURN
      ppiclf_comm_BinRank = ppiclf_bin_rank(b)

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_FindParticle
      use ppiclf_data
!
! This subroutine is called from ppiclf_solve_InitSolve
!
      use particle_globals
      IMPLICIT NONE
!
!
! Internal:
!
      INTEGER  i, ii, jj, kk, nrank, partcheck
!
      partcheck = 0
      DO i=1,ppiclf_npart
         ! Calculates particle's bin index
         ii  = FLOOR((ppiclf_y(1,i)-ppiclf_binb(1))/ppiclf_bins_dx(1))
         jj  = FLOOR((ppiclf_y(2,i)-ppiclf_binb(3))/ppiclf_bins_dx(2)) 
         kk  = FLOOR((ppiclf_y(3,i)-ppiclf_binb(5))/ppiclf_bins_dx(3)) 
        
         ! Calculates particle's bin
         nrank  = ppiclf_comm_BinRank(ii,jj,kk)
         IF(nrank .NE. ppiclf_iprop(4,i)) partcheck = MAX(partcheck,1)
         ! A bin without a rank: new bins (ppiclf_solve_InitSolve)
         IF(nrank .LT. 0) partcheck = 2

         ! Maps particle to correct processor based on active bin number
         ! ***Use BinToProcMap for active/inactive bin***
         ppiclf_iprop(4,i) = nrank ! Processor to send to
         ppiclf_iprop(5,i) = ii    ! x bin #
         ppiclf_iprop(6,i) = jj    ! y bin #
         ppiclf_iprop(7,i) = kk    ! z bin #
         ppiclf_iprop(8,i) = nrank ! total bin number
      END DO
      ppiclf_particleMoved = ppiclf_iglmax((/partcheck/),1)

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_MoveParticle
      use ppiclf_data
!
! This subroutine is called from ppiclf_solve_InitSolve
!
      USE ppiclf_unsteady
      use particle_globals
      IMPLICIT NONE
!
!
! Internal:
!
      LOGICAL   partl ! dummy variable    
      ! rprop3 and the particle capacity are set at run time, so the
      ! send buffer is too
      INTEGER rtempLim, ierr, nin
      REAL(RFREAL), ALLOCATABLE, SAVE :: rtemp(:,:)
      INTEGER i, icount, j0
!
      j0 = 4 ! index of ppiclf_iprop that contains rank to send to

      ! Grow the particle arrays to what this rank will receive
      CALL ppiclf_comm_NumIncoming(ppiclf_npart, PPICLF_LIP,&
     &                             ppiclf_iprop, j0, nin)
      CALL ppiclf_data_GrowPart(nin)

      rtempLim = ppiclf_lrs*4 + ppiclf_lrp + ppiclf_lrp3&
     &         + ppiclf_lrp_pro
      IF (ALLOCATED(rtemp)) THEN
        IF (SIZE(rtemp,2) .NE. ppiclf_maxpart .OR.&
     &      SIZE(rtemp,1) .NE. rtempLim) DEALLOCATE(rtemp)
      END IF
      IF (.NOT. ALLOCATED(rtemp)) THEN
        ALLOCATE(rtemp(rtempLim,ppiclf_maxpart), STAT=ierr)
        IF (ierr .NE. 0) CALL ppiclf_exittr(&
     &     'MoveParticle: cannot allocate the send buffer$',0.0d0,ierr)
      END IF
!
      ! copy particle y, rprop, rprop3 arrays into rtemp
      ! array for communication
      DO i=1,ppiclf_npart
        icount = 1
        CALL ppiclf_copy(rtemp(icount,i),ppiclf_y(1,i),ppiclf_lrs)
        icount = icount + ppiclf_lrs
        CALL ppiclf_copy(rtemp(icount,i),ppiclf_y1(1,i),ppiclf_lrs)
        icount = icount + ppiclf_lrs
        CALL ppiclf_copy(rtemp(icount,i),ppiclf_ydot(1,i),ppiclf_lrs)
        icount = icount + ppiclf_lrs
        CALL ppiclf_copy(rtemp(icount,i),ppiclf_ydotc(1,i),ppiclf_lrs)
        icount = icount + ppiclf_lrs
        CALL ppiclf_copy(rtemp(icount,i),ppiclf_rprop(1,i),ppiclf_lrp)
        icount = icount + ppiclf_lrp
        IF(ppiclf_lrp3 .GT. 1) THEN
          CALL ppiclf_copy(rtemp(icount,i),&
     &                     ppiclf_rprop3(1,i),ppiclf_lrp3)
          icount = icount + ppiclf_lrp3
        END IF
        CALL ppiclf_copy(rtemp(icount,i),&
     &                   ppiclf_feedbk(1,i),ppiclf_lrp_pro)
      END DO

      CALL pfgslib_crystal_tuple_transfer(ppiclf_cr_hndl&
     &             ,ppiclf_npart,ppiclf_maxpart& ! Setup
     &             ,ppiclf_iprop,PPICLF_LIP&   ! Integer Comm
     &             ,partl,0&                   ! Logical Comm
     &             ,rtemp,rtempLim&            ! Real Comm
     &             ,j0)                       ! Receiver processor index

      ! Cannot happen after NumIncoming; kept as a guard against losing
      ! particles silently
      IF(ppiclf_npart .GT. ppiclf_maxpart .OR. ppiclf_npart .LT. 0) THEN
        PRINT*,'Particles received:',ppiclf_npart,' rank:',ppiclf_nid
        CALL ppiclf_exittr('MoveParticle: more particles received '//&
     &    'than allocated$',0.0d0,ppiclf_npart)
      END IF
 
      ! Update processor particle values with newly transfered rtemp
      ! array from communication
      DO i=1,ppiclf_npart
        icount = 1
        CALL ppiclf_copy(ppiclf_y(1,i),rtemp(icount,i),ppiclf_lrs)
        icount = icount + ppiclf_lrs
        CALL ppiclf_copy(ppiclf_y1(1,i),rtemp(icount,i),ppiclf_lrs)
        icount = icount + ppiclf_lrs
        CALL ppiclf_copy(ppiclf_ydot(1,i),rtemp(icount,i),ppiclf_lrs)
        icount = icount + ppiclf_lrs
        CALL ppiclf_copy(ppiclf_ydotc(1,i),rtemp(icount,i),ppiclf_lrs)
        icount = icount + ppiclf_lrs
        CALL ppiclf_copy(ppiclf_rprop(1,i),rtemp(icount,i),ppiclf_lrp)
        icount = icount + ppiclf_lrp
        IF(ppiclf_lrp3 .GT. 1) THEN
          CALL ppiclf_copy(ppiclf_rprop3(1,i),rtemp(icount,i),&
     &                     ppiclf_lrp3)
          icount = icount + ppiclf_lrp3
        END IF
        CALL ppiclf_copy(ppiclf_feedbk(1,i),rtemp(icount,i),&
     &           ppiclf_lrp_pro)
      END DO
        
      RETURN
      END

!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_NumIncoming(n, ld, list, irow, nin)
!
! Number of columns this rank will receive in a crystal-router transfer
! in which every rank sends columns 1..n of list, list(irow,i) being
! the receiving rank. gslib drops the columns that do not fit in the
! receiving arrays, so the arrays must be grown to nin beforehand.
!
      use ppiclf_data
      use particle_globals
      use mpi
      IMPLICIT NONE
!
! Input:
!
      INTEGER, intent(in) :: n
      INTEGER, intent(in) :: ld
      INTEGER, intent(in) :: irow
      INTEGER, intent(in) :: list(ld,*)
!
! Output:
!
      INTEGER, intent(inout) :: nin
!
! Internal:
!
      INTEGER i, ierr
      INTEGER, ALLOCATABLE :: cnt(:)
!
      ALLOCATE(cnt(0:ppiclf_np-1))
      cnt = 0
      DO i = 1,n
        IF (list(irow,i) .LT. 0 .OR. list(irow,i) .GE. ppiclf_np)&
     &    CALL ppiclf_exittr('NumIncoming: invalid receiving rank$',&
     &                       0.0d0,list(irow,i))
        cnt(list(irow,i)) = cnt(list(irow,i)) + 1
      END DO
      CALL MPI_Reduce_scatter_block(cnt, nin, 1, MPI_INTEGER, MPI_SUM,&
     &                              ppiclf_comm, ierr)
      DEALLOCATE(cnt)

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_MapOverlapGrid
      use ppiclf_data
!
! This subroutine is called from ppiclf_solve_InitSolve
!
      use particle_globals
      use mpi
      IMPLICIT NONE
!
! Internal:
!
      INTEGER icalld
      SAVE      icalld
      DATA      icalld /0/
      INTEGER nkey(3), i, j, k, l, ie, iee, ii, jj, kk, nrank,&
     &          nl, nii, njj, nrr, iic, jjc, kkc, il, ierr
      INTEGER ix, iy, iz, ixLow, ixHigh, iyLow,&
     &          iyHigh, izLow, izHigh 
      REAL(RFREAL)    rxval, ryval, rzval, EleSizei(3), MaxPoint(3),&
     &          MinPoint(3),&
     &          centeri(3), exchCellMultiplier
      LOGICAL   partl, ErrorFound
      INTEGER nSent, sentTo(27), m, nin
      ! Rotational images of a cell (ppiclf_comm_RotImages)
      INTEGER MAXIMG
      PARAMETER (MAXIMG = 64)
      INTEGER img, nimg, mimg(MAXIMG)
      REAL(RFREAL)    celllen(3)
      LOGICAL   dupl
      REAL(RFREAL)    dfwork(3)
!
! Code Start:
!
      ! Number of fluid finite volume cells that map to particle bins
      ppiclf_nCells_FV2PICL = 0 
      
      ! Multiplies by x.4999 the cell length to ensure that x layers of cells
      ! outside of the ppiclf bin are mapped for interpolation.
      ! This could be changed based on the desired frequency of
      ! ppiclf bin creation and mapping.
      exchCellMultiplier  = 2.499D0

      ! Loops through number of fluid FV cells on this processor
      DO ie=1,ppiclf_nFVCells
        ! The cell (m = 0) and, with rotational periodicity, its rotated
        ! images near the sector
        CALL ppiclf_comm_RotImages(ie, exchCellMultiplier*&
     &       MAXVAL(ppiclf_fluid_grid(4:6,ie)), nimg, mimg, MAXIMG)
        DO img = 1,nimg
        CALL ppiclf_comm_RotImageGeom(mimg(img),ppiclf_fluid_grid(1,ie),&
     &                                centeri, celllen)
        DO l=1,3
         EleSizei(l) =  exchCellMultiplier*celllen(l)
         ! Small bins: map at least the 1.8 cell length support of
         ! the least-squares interpolation (ppiclf_solve_InterpLS)
         IF(EleSizei(l) .GT. ppiclf_bins_dx(l)/2) THEN
           EleSizei(l) =  1.899D0*celllen(l)
         END IF
        END DO !l 

        ! Fluid Cell vertex position without additional length
        rxval = centeri(1)
        ryval = centeri(2)
        rzval = centeri(3)
      
        ! Exits if fluid cell center is farther than EleSizei outside
        ! the bin boundaries. Cells just outside are still needed: the
        ! bin domain extends only ~1 cell past the outermost particles,
        ! but their projection reaches 1.5 cells and interpolation 1.8.
        ! The shifted positions below map these cells to the edge bins.
        IF (rxval .GT. ppiclf_binb(2) + EleSizei(1)) CYCLE
        IF (rxval .LT. ppiclf_binb(1) - EleSizei(1)) CYCLE
        IF (ryval .GT. ppiclf_binb(4) + EleSizei(2)) CYCLE
        IF (ryval .LT. ppiclf_binb(3) - EleSizei(2)) CYCLE
        IF (rzval .GT. ppiclf_binb(6) + EleSizei(3)) CYCLE
        IF (rzval .LT. ppiclf_binb(5) - EleSizei(3)) CYCLE
 
        ! Determines what bin the fluid cell is nominally mapped to
        ii    = FLOOR((rxval-ppiclf_binb(1))/ppiclf_bins_dx(1)) 
        jj    = FLOOR((ryval-ppiclf_binb(3))/ppiclf_bins_dx(2)) 
        kk    = FLOOR((rzval-ppiclf_binb(5))/ppiclf_bins_dx(3))

        ! Default is Do loop with ix=iy=iz=2 for fluid cells not near
        ! bin boundary

        ixLow =2
        ixHigh=2
        iyLow =2
        iyHigh=2
        izLow =2
        izHigh=2
        nSent = 0

        ! These series of if statements check if bin mapping changes
        ! when adding/subtracting multiple of fluid cell length defined
        ! by EleSizei(l). 
        ! This is used to map fluid cells slightly outside of the ppiclf
        ! bin boundary.  If any .NE. 2, then fluid cell is mapped to
        ! multiple ppiclf bins. 
        
        IF(FLOOR((rxval + EleSizei(1) - ppiclf_binb(1))&
     &       /ppiclf_bins_dx(1)) .NE. ii)  ixHigh = 3

        IF(FLOOR((rxval - EleSizei(1) - ppiclf_binb(1))&
     &       /ppiclf_bins_dx(1)) .NE. ii)  ixLow = 1
        IF(FLOOR((ryval + EleSizei(2) - ppiclf_binb(3))&
     &       /ppiclf_bins_dx(2)) .NE. jj)  iyHigh = 3

        IF(FLOOR((ryval - EleSizei(2) - ppiclf_binb(3))&
     &       /ppiclf_bins_dx(2)) .NE. jj)  iyLow = 1

        IF(ppiclf_ndim .GT. 2 .AND. FLOOR((rzval + EleSizei(3)&
     &    - ppiclf_binb(5))/ppiclf_bins_dx(3)) .NE. kk)  izHigh = 3

        IF(ppiclf_ndim .GT. 2 .AND. FLOOR((rzval - EleSizei(3)&
     &    - ppiclf_binb(5))/ppiclf_bins_dx(3)) .NE. kk)  izLow = 1

        DO ix=ixLow,ixHigh
          DO iy=iyLow,iyHigh
            DO iz=izLow,izHigh
              ! Change cell position by EleSizei if ix,iy,or iz NE 2
              rxval = centeri(1) + (ix-2)*EleSizei(1)
              ryval = centeri(2) + (iy-2)*EleSizei(2)
              rzval = centeri(3) + (iz-2)*EleSizei(3)
              ! Find bin for adjusted rval
              ii    = FLOOR((rxval-ppiclf_binb(1))/ppiclf_bins_dx(1)) 
              jj    = FLOOR((ryval-ppiclf_binb(3))/ppiclf_bins_dx(2)) 
              kk    = FLOOR((rzval-ppiclf_binb(5))/ppiclf_bins_dx(3)) 
              

              ! This covers ghost exchanged cells for linear periodicity
              ! Maps cells greater than ppiclf bin domain to first bin
              ! Maps cells less than ppiclf bin domain to last bin
              IF(ppiclf_linperiodic(1) .AND. ppiclf_EqualDomain(1)&
     &                               .AND. ppiclf_n_bins(1) .GT. 1) THEN
                IF(ii .EQ. ppiclf_n_bins(1)) ii = 0
                IF(ii .EQ. -1) ii = ppiclf_n_bins(1) - 1
              END IF
              IF(ppiclf_linperiodic(2) .AND. ppiclf_EqualDomain(2)&
     &                               .AND. ppiclf_n_bins(2) .GT. 1) THEN
                IF(jj .EQ. ppiclf_n_bins(2)) jj = 0
                IF(jj .EQ. -1) jj = ppiclf_n_bins(2) - 1
              END IF
              IF(ppiclf_linperiodic(3) .AND. ppiclf_EqualDomain(3)&
     &                               .AND. ppiclf_n_bins(3) .GT. 1) THEN
                IF(kk .EQ. ppiclf_n_bins(3)) kk = 0
                IF(kk .EQ. -1) kk = ppiclf_n_bins(3) - 1
              END IF
              
              ! Ensures duplicate cells don't get sent to same processor
              IF (ii .LT. 0 .OR. ii .GT. ppiclf_n_bins(1)-1) CYCLE
              IF (jj .LT. 0 .OR. jj .GT. ppiclf_n_bins(2)-1) CYCLE
              IF (kk .LT. 0 .OR. kk .GT. ppiclf_n_bins(3)-1) CYCLE


              ! Calculates processor rank
              nrank  = ppiclf_comm_BinRank(ii,jj,kk)
              IF (nrank .LT. 0) CYCLE

              ! Send each cell once per bin: with two bins in a
              ! periodic direction, both neighbours wrap to the same bin
              dupl = .FALSE.
              DO m = 1,nSent
                IF (sentTo(m) .EQ. nrank) dupl = .TRUE.
              END DO
              IF (dupl) CYCLE
              nSent = nSent + 1
              sentTo(nSent) = nrank
              CALL ppiclf_data_GrowCell(ppiclf_nCells_FV2PICL + 1)
              ppiclf_nCells_FV2PICL = ppiclf_nCells_FV2PICL + 1

              ! make sure it is mapped to active nrank and map rank to
              ! processor. *** FOR ACTIVE BINNING ***

              ! Stores cells to rank mapping.
              ! Fluid solver cell ID
              ppiclf_cell_map(1,ppiclf_nCells_FV2PICL) = ie
              ! Fluid solver cell rank
              ppiclf_cell_map(2,ppiclf_nCells_FV2PICL) = ppiclf_nid
              ! Particle solver cell rank and bin indicies
              ppiclf_cell_map(3,ppiclf_nCells_FV2PICL) = nrank
              ppiclf_cell_map(4,ppiclf_nCells_FV2PICL) = ii
              ppiclf_cell_map(5,ppiclf_nCells_FV2PICL) = jj
              ppiclf_cell_map(6,ppiclf_nCells_FV2PICL) = kk
              ppiclf_cell_map(7,ppiclf_nCells_FV2PICL) = mimg(img)
            END DO !iz
          END DO !iy
        END DO !ix
        END DO !img
      END DO !ie

      DO ie=1,ppiclf_nCells_FV2PICL 
        ! These copy all indicies since Fortran is column-major
        iee = ppiclf_cell_map(1,ie)
        CALL ppiclf_copy(ppiclf_picl_grid(1,ie)&
     &                 ,ppiclf_fluid_grid(1,iee),ppiclf_lgrid)
        ! A rotational image: rotated centroid, cell lengths and
        ! boundary faces
        IF(ppiclf_cell_map(7,ie) .NE. 0) THEN
          CALL ppiclf_comm_RotImageGeom(ppiclf_cell_map(7,ie),&
     &      ppiclf_fluid_grid(1,iee),ppiclf_picl_grid(1,ie),&
     &      ppiclf_picl_grid(4,ie))
          CALL ppiclf_comm_RotImageFaces(ppiclf_cell_map(7,ie),&
     &      ppiclf_picl_grid(1,ie))
        END IF
 
        ! ppiclf_filter initially set in PICL_InitSolver
        ! Want to only consider cells that reside in the particle domain
        ! Update ppiclf_filter for next binning cycle 2.1*dx since next
        ! layer of cells in a growing particle domain may be slightly larger
        ! and we want filter equal a minimum of 2 cells.
        DO l = 1,3
          IF(ppiclf_filter(l) .LT. ppiclf_fluid_grid(3+l,iee)) THEN
            ppiclf_filter(l) = 2.1D0*ppiclf_fluid_grid(3+l,iee)
          END IF
        END DO
      END DO
      ! Max over ranks: CreateBin decides locally from the filter
      CALL ppiclf_gop(ppiclf_filter,dfwork,'M  ',3)

      ! Copy mapping since it is need to send fluid properties in interp
      ppiclf_nCells_FV2PICL_Orig = ppiclf_nCells_FV2PICL
      DO ie=1,ppiclf_nCells_FV2PICL_Orig
         ! Copies cells to rank mapping (integer copy)
         CALL ppiclf_icopy(ppiclf_cell_map_Orig(1,ie)&
     &            ,ppiclf_cell_map(1,ie),PPICLF_LRMAX)
      END DO

      ! GSLIB required info
      ! NumPiclCells - number of columns to transfer
      ! ppiclf_maxcell - number of columns allocated
      ! nl - partl row size (dummy logical variable)
      nl   = 0
      ! nii - ppiclf_cell_map row size declared
      nii  = PPICLF_LRMAX
      ! njj - Row index of ppiclf_cell_map with receiver processor/rank
      njj  = 3
      ! nrr - ppiclf_rocGrid row size declared
      nrr  = ppiclf_lgrid
      ! Defines sorting order
      nkey(1) = 2
      nkey(2) = 1
      nkey(3) = 7

      ! Grow the cell arrays to what this rank will receive. Before,
      ! cells beyond PPICLF_LEE were dropped here without a message.
      CALL ppiclf_comm_NumIncoming(ppiclf_nCells_FV2PICL, nii,&
     &                             ppiclf_cell_map, njj, nin)
      CALL ppiclf_data_GrowCell(nin)

      CALL pfgslib_crystal_tuple_transfer(&
     &        ppiclf_cr_hndl,ppiclf_nCells_FV2PICL,ppiclf_maxcell& !setup
     &        ,ppiclf_cell_map,nii& ! Integer Comm
     &        ,partl,nl&                 ! Logical Comm
     &        ,ppiclf_picl_grid,nrr&      ! Real Comm
     &        ,njj)                      ! Receiver processor index
      IF (ppiclf_nCells_FV2PICL .GT. ppiclf_maxcell)&
     &  CALL ppiclf_exittr('MapOverlapGrid: more cells received '//&
     &    'than allocated$',0.0d0,ppiclf_nCells_FV2PICL)
      CALL pfgslib_crystal_tuple_sort(&
     &        ppiclf_cr_hndl,ppiclf_nCells_FV2PICL& !setup
     &        ,ppiclf_cell_map,nii& !Integer to sort
     &        ,partl,nl&                 !Logical to sort
     &        ,ppiclf_picl_grid,nrr&      !Real to sort
     &        ,nkey,3)                  !sorting method


      IF (icalld .EQ. 0) THEN 
         icalld = icalld + 1
         CALL ppiclf_prints('   *Begin mpi_comm_split$')
            CALL mpi_comm_split(ppiclf_comm&
     &                         ,ppiclf_nid&
     &                         ,0&
     &                         ,ppiclf_comm_nid&
     &                         ,ierr)
         CALL ppiclf_prints('    End mpi_comm_split$')
         CALL ppiclf_io_OutputDiagGrid
      END IF

      RETURN
      END 
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_CreateGhost
      use ppiclf_data
!
      use particle_globals
      IMPLICIT NONE
!
!
! Internal:
!
      REAL(RFREAL)     GhostPos(3), PeriodicShift(3),& 
     &           distSQ(3), distCheckSQ, buffer
      INTEGER  ip, idum, iip, jjp, kkp, iig, jjg, kkg, nrank,& 
     &           j, k, l, GhostInc(3), ix, iy, iz

      ! Calculate the linear periodicity shift in each dimension
      DO l = 1,3
        IF(ppiclf_linperiodic(l)) THEN
          PeriodicShift(l) = ppiclf_xdrange(2,l) - ppiclf_xdrange(1,l)
        ELSE
          PeriodicShift(l) = 0.0D0
        END IF
      END DO

      ppiclf_npart_gp = 0
      
      DO ip=1,ppiclf_npart
        idum = 0
        ! Copy particle solution variables
        DO j=1,ppiclf_lrs
           idum = idum + 1
           ppiclf_cp_map(idum,ip) = ppiclf_y(j,ip)
        END DO
        ! Copy particle property variables
        DO j=1,ppiclf_lrp
           idum = idum + 1
           ppiclf_cp_map(idum,ip) = ppiclf_rprop(j,ip)
        END DO

        ! GP Bin Index
        iip    = ppiclf_iprop(5,ip)
        jjp    = ppiclf_iprop(6,ip)
        kkp    = ppiclf_iprop(7,ip)
   
        ! Found that buffer was needed in unit testing 
        ! due to round-off errors with periodicity
        buffer = 1.02 
        distCheckSQ = (ppiclf_nndist*(buffer**3))**2

        DO ix = 1,3
          distSQ = 0.0D0
          GhostPos(1) = ppiclf_cp_map(1,ip)
          IF(ix .LT. 3) THEN
            CALL ppiclf_comm_GhostDistCheck(ix,GhostPos(1),&
     &                     ppiclf_nndist*buffer,GhostInc(1),1,distSQ(1))
            IF(GhostInc(1) .EQ. 0) CYCLE
          ELSE
            GhostInc(1) = 0 !For ghosts in other 2 dimensions only
          END IF
          iig = iip + GhostInc(1)

          ! Angular Periodicity Check
          ! *** Add here ***

          ! If ghost is outside of ppiclf domain:
          IF(iig .LT. 0 .OR. iig .GT. ppiclf_n_bins(1)-1) THEN
            IF(ppiclf_linperiodic(1).AND. ppiclf_EqualDomain(1)) THEN
              CALL ppiclf_comm_LinearPeriodicityGhost&
     &                       (iig,1,GhostPos(1),PeriodicShift(1))
            ELSE
              CYCLE
            END IF
          END IF

          DO iy = 1,3
            GhostPos(2) = ppiclf_cp_map(2,ip)
            IF(iy .LT. 3) THEN
              CALL ppiclf_comm_GhostDistCheck(iy,GhostPos(2),&
     &                    ppiclf_nndist*buffer,GhostInc(2),2,distSQ(2))
              IF(GhostInc(2) .EQ. 0.) CYCLE
              ! This corner/edge check caused issues when unit testing
              ! Removing this makes extra ghost particles
              !IF(distSQ(1)+distSQ(2) .GT. distCheckSQ) CYCLE !corner/edge check
            ELSE
              GhostInc(2) = 0 !For ghosts in other 2 dimensions only
            END IF
            jjg = jjp + GhostInc(2)

          ! Angular Periodicity Check
          ! *** Add here ***

            ! If ghost is outside of ppiclf domain:
            IF(jjg .LT. 0 .OR. jjg .GT. ppiclf_n_bins(2)-1) THEN
              IF(ppiclf_linperiodic(2) .AND.&
     &                     ppiclf_EqualDomain(2)) THEN
                CALL ppiclf_comm_LinearPeriodicityGhost(jjg,2,&
     &                           GhostPos(2),PeriodicShift(2))
              ELSE
                CYCLE
              END IF
            END IF

            DO iz = 1,3
              ! 2D: no ghosts in z
              IF(ppiclf_ndim .EQ. 2 .AND. iz .LT. 3) CYCLE
              GhostPos(3) = ppiclf_cp_map(3,ip)
              IF(iz .LT. 3) THEN
                CALL ppiclf_comm_GhostDistCheck(iz,GhostPos(3),&
     &                    ppiclf_nndist*buffer,GhostInc(3),3,distSQ(3))
                IF(GhostInc(3) .EQ. 0) CYCLE
                ! This corner/edge check caused issues when unit testing
                ! Removing this makes extra ghost particles
                !corner/edge check
                !IF(distSQ(1)+distSQ(2)+distSQ(3) .GT. distCheckSQ) CYCLE
              ELSE
                GhostInc(3) = 0
              END IF
              kkg = kkp + GhostInc(3)

          ! Angular Periodicity Check
          ! *** Add here ***              

              ! If ghost is outside of ppiclf domain:
              IF(kkg .LT. 0 .OR. kkg .GT. ppiclf_n_bins(3)-1) THEN
                IF(ppiclf_linperiodic(3) .AND.&
     &                        ppiclf_EqualDomain(3)) THEN
                  CALL ppiclf_comm_LinearPeriodicityGhost&
     &                           (kkg,3,GhostPos(3),PeriodicShift(3))
                ELSE
                  CYCLE
                END IF
              END IF

              ! This prevents ghost in same bin.
              IF(GhostInc(1) .EQ. 0 .AND. GhostInc(2) .EQ. 0 .AND.&
     &           GhostInc(3) .EQ. 0 ) CYCLE
              
              ! Add ghost particle and map integer and real properties
              nrank = ppiclf_comm_BinRank(iig,jjg,kkg)
              IF(nrank .LT. 0) CYCLE
              !ghostsMade = ghostsMade + 1
              CALL ppiclf_data_GrowGhost(ppiclf_npart_gp + 1)
              ppiclf_npart_gp = ppiclf_npart_gp + 1
              ! Copy particle ID info
              ppiclf_iprop_gp(1,ppiclf_npart_gp) = ppiclf_iprop(1,ip)
              ppiclf_iprop_gp(2,ppiclf_npart_gp) = ppiclf_iprop(2,ip)
              ppiclf_iprop_gp(3,ppiclf_npart_gp) = ppiclf_iprop(3,ip)
              ppiclf_iprop_gp(4,ppiclf_npart_gp) = nrank !*** change to processor
              ppiclf_iprop_gp(5,ppiclf_npart_gp) = iig
              ppiclf_iprop_gp(6,ppiclf_npart_gp) = jjg
              ppiclf_iprop_gp(7,ppiclf_npart_gp) = kkg
              ppiclf_iprop_gp(8,ppiclf_npart_gp) = nrank

              ppiclf_rprop_gp(1,ppiclf_npart_gp) = GhostPos(1)
              ppiclf_rprop_gp(2,ppiclf_npart_gp) = GhostPos(2)
              ppiclf_rprop_gp(3,ppiclf_npart_gp) = GhostPos(3)

              DO k=4,ppiclf_lrs
                ppiclf_rprop_gp(k,ppiclf_npart_gp) = ppiclf_cp_map(k,ip)
              END DO
              ! only the rprop slots the neighbour search reads
              DO k=1,ppiclf_lrp_ghost
                ppiclf_rprop_gp(ppiclf_lrs+k,ppiclf_npart_gp) =&
     &            ppiclf_cp_map(ppiclf_lrs+ppiclf_ghost_slots(k),ip)
              END DO
            END DO !iz = 1:3
          END DO !iy = 1:3
        END DO !ix = 1:3
      END DO !ip = 1:ppiclf_npart
      ! Rotational periodicity: rotated images of the particles
      IF(ppiclf_rotperiodic) CALL ppiclf_comm_CreateRotGhosts

      RETURN
      END

!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_CreateRotGhosts
      use ppiclf_data
!
! Ghosts for rotational periodicity: every image of a particle within the
! neighbour distance of the sector (ppiclf_comm_RotImagesOf), sent to the
! bins within that distance of the image, the particle's own bin
! included. Position and vectors are rotated.
!
      use particle_globals
      IMPLICIT NONE
!
#include "PPICLF_VECTORS.inc"
!
! Internal:
!
      INTEGER MAXIMG
      PARAMETER (MAXIMG = 64)
      INTEGER ip, img, nimg, mimg(MAXIMG), l, ib(3), jb(3), off(3),&
     &          k, j, c, nrank, ngp, kslot(3), nfound, nd3, i1, i2, i3
      REAL(RFREAL)    reach, q(3), qg(3), rot(3,3), lo, dist2, v(3)
!
      ! Same reach as the bin ghosts (ppiclf_comm_CreateGhost)
      reach = ppiclf_nndist*1.02D0
      nd3 = 0
      IF(ppiclf_ndim .GT. 2) nd3 = 1
      DO ip = 1,ppiclf_npart
        CALL ppiclf_comm_RotImagesOf(ppiclf_y(PPICLF_JX:PPICLF_JX+2,ip),&
     &                               reach,nimg,mimg,MAXIMG)
        DO img = 2,nimg
          CALL ppiclf_comm_RotMatrix(mimg(img),rot)
          q = MATMUL(rot,ppiclf_y(PPICLF_JX:PPICLF_JX+2,ip))
          DO l = 1,3
            ib(l) = FLOOR((q(l)-ppiclf_binb(2*l-1))/ppiclf_bins_dx(l))
          END DO
          DO i1 = -1,1
          DO i2 = -1,1
          DO i3 = -nd3,nd3
            off(1) = i1
            off(2) = i2
            off(3) = i3
            qg = q
            DO l = 1,3
              jb(l) = ib(l) + off(l)
            END DO
            ! Past the bins: wrap in a linear periodic direction
            DO l = 1,3
              IF(jb(l) .LT. 0 .OR. jb(l) .GT. ppiclf_n_bins(l)-1) THEN
                IF(.NOT. (ppiclf_linperiodic(l) .AND.&
     &                    ppiclf_EqualDomain(l))) GOTO 100
                CALL ppiclf_comm_LinearPeriodicityGhost(jb(l),l,qg(l),&
     &               ppiclf_xdrange(2,l)-ppiclf_xdrange(1,l))
              END IF
            END DO
            ! Bin box within reach of the image
            dist2 = 0.0D0
            DO l = 1,ppiclf_ndim
              lo = ppiclf_binb(2*l-1) + jb(l)*ppiclf_bins_dx(l)
              IF(qg(l) .LT. lo) THEN
                dist2 = dist2 + (lo-qg(l))**2
              ELSE IF(qg(l) .GT. lo+ppiclf_bins_dx(l)) THEN
                dist2 = dist2 + (qg(l)-lo-ppiclf_bins_dx(l))**2
              END IF
            END DO
            IF(dist2 .GT. reach**2) GOTO 100
            nrank = ppiclf_comm_BinRank(jb(1),jb(2),jb(3))
            IF(nrank .LT. 0) GOTO 100
            CALL ppiclf_data_GrowGhost(ppiclf_npart_gp + 1)
            ppiclf_npart_gp = ppiclf_npart_gp + 1
            ngp = ppiclf_npart_gp
            ppiclf_iprop_gp(1,ngp) = ppiclf_iprop(1,ip)
            ppiclf_iprop_gp(2,ngp) = ppiclf_iprop(2,ip)
            ppiclf_iprop_gp(3,ngp) = ppiclf_iprop(3,ip)
            ppiclf_iprop_gp(4,ngp) = nrank
            ppiclf_iprop_gp(5,ngp) = jb(1)
            ppiclf_iprop_gp(6,ngp) = jb(2)
            ppiclf_iprop_gp(7,ngp) = jb(3)
            ppiclf_iprop_gp(8,ngp) = nrank
            DO k = 1,ppiclf_lrs
              ppiclf_rprop_gp(k,ngp) = ppiclf_y(k,ip)
            END DO
            DO k = 1,ppiclf_nvec_y
              j = ppiclf_vec_y(k)
              ppiclf_rprop_gp(j:j+2,ngp) =&
     &          MATMUL(rot,ppiclf_y(j:j+2,ip))
            END DO
            ppiclf_rprop_gp(PPICLF_JX:PPICLF_JX+2,ngp) = qg
            DO k = 1,ppiclf_lrp_ghost
              ppiclf_rprop_gp(ppiclf_lrs+k,ngp) =&
     &          ppiclf_rprop(ppiclf_ghost_slots(k),ip)
            END DO
            ! Vector ghost slots (e.g. R_WDOT): all three, rotated
            DO k = 1,ppiclf_nvec_rprop
              j = ppiclf_vec_rprop(k)
              nfound = 0
              DO c = 1,3
                kslot(c) = 0
                DO l = 1,ppiclf_lrp_ghost
                  IF(ppiclf_ghost_slots(l) .EQ. j+c-1) kslot(c) = l
                END DO
                IF(kslot(c) .GT. 0) nfound = nfound + 1
              END DO
              IF(nfound .EQ. 0) CYCLE
              IF(nfound .NE. 3) CALL ppiclf_exittr(&
     &          'Vector only partly in the ghost slots, rprop slot$',&
     &          0.0d0,j)
              DO c = 1,3
                v(c) = ppiclf_rprop(j+c-1,ip)
              END DO
              v = MATMUL(rot,v)
              DO c = 1,3
                ppiclf_rprop_gp(ppiclf_lrs+kslot(c),ngp) = v(c)
              END DO
            END DO
  100       CONTINUE
          END DO
          END DO
          END DO
        END DO !img
      END DO !ip

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_GhostDistCheck(ix,Pos,distchk,&
     &                                      GhostInc,l,dSQ)
      use ppiclf_data
      
      use particle_globals
      IMPLICIT NONE
      

      ! ix: ghostcheck loop counter, GhostInc: bin +/-, l: dimenison
      INTEGER, intent(in) :: ix
      INTEGER, intent(inout) :: GhostInc
      INTEGER, intent(in) :: l
      ! Pos: Position of Ghost Particle, distchk: criteria to create
      ! ghost particle
      ! distSQ: used to evaluate distance ghost in edge & corner case
      REAL(RFREAL), intent(in) :: Pos
      REAL(RFREAL), intent(in) :: distchk
      REAL(RFREAL), intent(inout) :: dSQ

      ! ppiclf_bin_pos(1,1) is bin min position in x
      ! ppiclf_bin_pos(2,1) is bin max position in x
      IF(ABS(Pos - ppiclf_bin_pos(ix,l))& 
     &                          .LT. distchk) THEN
        dSQ = (Pos-ppiclf_bin_pos(ix,l))**2
        IF(ix .EQ. 1) GhostInc = -1 ! close to bin min
        IF(ix .EQ. 2) GhostInc =  1 ! clost to bin max
      ELSE
        GhostInc = 0
      END IF
      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_LinearPeriodicityGhost(iig,l,Pos,PerShift)
      use ppiclf_data
      
      use particle_globals
      IMPLICIT NONE
      

      !iig: Ghost bin index, l: dimension Number (1:x,2:y,3:z)
      INTEGER, intent(inout) :: iig
      INTEGER, intent(in) :: l
      ! Pos: GhostPos(l), PerShift: PeriodicShift(l)
      REAL(RFREAL), intent(inout) :: Pos
      REAL(RFREAL), intent(in) :: PerShift
      IF(iig .LT. 0) THEN
        iig = ppiclf_n_bins(l) - 1
        Pos = Pos + PerShift
      ELSE IF (iig .GT. ppiclf_n_bins(l) - 1) THEN
        iig = 0
        Pos = Pos - PerShift
      END IF

      RETURN
      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_comm_MoveGhost
      use ppiclf_data
!
      use particle_globals
      IMPLICIT NONE
!
!
! Internal:
!
      INTEGER iprop_proc_index, nin
      LOGICAL   partl  ! Dummy variable       
!
      iprop_proc_index = 4 ! since ppiclf_iprop(4,np) contains processor
                           ! that should receive ghost particle

      ! Grow the ghost arrays to what this rank will receive
      CALL ppiclf_comm_NumIncoming(ppiclf_npart_gp, PPICLF_LIP_GP,&
     &                             ppiclf_iprop_gp, iprop_proc_index,&
     &                             nin)
      CALL ppiclf_data_GrowGhost(nin)

      CALL pfgslib_crystal_tuple_transfer(ppiclf_cr_hndl&
     &             ,ppiclf_npart_gp,ppiclf_maxghost& ! Setup
     &             ,ppiclf_iprop_gp,PPICLF_LIP_GP&   ! Integer Comm
     &             ,partl,0&                         ! Logical Comm
     &             ,ppiclf_rprop_gp,ppiclf_lrp_gp&   ! Real Comm
     &             ,iprop_proc_index)               ! Receiver processor index

      ! gslib drops ghosts beyond the capacity and returns the full
      ! count; cannot happen after NumIncoming, kept as a guard
      IF(ppiclf_npart_gp .GT. ppiclf_maxghost) THEN
        PRINT*,'Ghosts received:',ppiclf_npart_gp,' rank:',ppiclf_nid
        CALL ppiclf_exittr('MoveGhost: more ghosts received '//&
     &    'than allocated$',0.0d0,ppiclf_npart_gp)
      END IF

      RETURN
      END

!----------------------------------------------------------------------
!      subroutine ppiclf_comm_AngularCreateGhost
!!
!      implicit none
!!
!      include "PPICLF"
!!
!! Internal:
!!
!      real*8 xdlen,ydlen,zdlen,rxdrng(3),rxnew(3), rfac, rxval, ryval,
!     >       rzval, rxl, ryl, rzl, rxr, ryr, rzr, distchk, dist, gFilt
!      integer*4 iadd(3),gpsave(27)
!      real*8 map(ppiclf_lrp_pro)
!      integer*4  el_face_num(18),el_edge_num(36),el_corner_num(24),
!     >           nfacegp, nedgegp, ncornergp, iperiodicx, iperiodicy,
!     >           iperiodicz, jx, jy, jz, ip, idum, iip, jjp, kkp, ii1,
!     >           jj1, kk1, iig, jjg, kkg, iflgx, iflgy, iflgz,
!     >           isave, iflgsum, ndumn, nrank, ibctype, i, ifc, ist, j,
!     >           k
!      ! 08/27/24 - Thierry - added for angular periodicty starts here
!      real*8 alpha
!      integer*4 xrank, yrank, zrank
!      ! 08/27/24 - Thierry - added for angular periodicty ends here
!      ! 09/26/24 - Thierry - added for angular periodicty starts here
!      real*8 dist1, dist2
!      ! 09/26/24 - Thierry - added for angular periodicty ends here
!!
!
!c     face, edge, and corner number, x,y,z are all inline, so stride=3
!      el_face_num = (/ -1,0,0, 1,0,0, 0,-1,0, 0,1,0, 0,0,-1, 0,0,1 /)
!      el_edge_num = (/ -1,-1,0 , 1,-1,0, 1,1,0 , -1,1,0 ,
!     >                  0,-1,-1, 1,0,-1, 0,1,-1, -1,0,-1,
!     >                  0,-1,1 , 1,0,1 , 0,1,1 , -1,0,1  /)
!      el_corner_num = (/ -1,-1,-1, 1,-1,-1, 1,1,-1, -1,1,-1,
!     >                   -1,-1,1,  1,-1,1,  1,1,1,  -1,1,1 /)
!
!      nfacegp   = 4  ! number of faces
!      nedgegp   = 4  ! number of edges
!      ncornergp = 0  ! number of corners
!
!      if (ppiclf_ndim .gt. 2) then
!         nfacegp   = 6  ! number of faces
!         nedgegp   = 12 ! number of edges
!         ncornergp = 8  ! number of corners
!      endif
!
!      iperiodicx = ppiclf_iperiodic(1)
!      iperiodicy = ppiclf_iperiodic(2)
!      iperiodicz = ppiclf_iperiodic(3)
!
!! ------------------------
!c CREATING GHOST PARTICLES
!! ------------------------
!      jx    = 1
!      jy    = 2
!      jz    = 3
!
!      ! Thierry - we dont use xdlen and ydlen in this algorithm. no need to modify them.
!      xdlen = ppiclf_binb(2) - ppiclf_binb(1)
!      ydlen = ppiclf_binb(4) - ppiclf_binb(3)
!      zdlen = -1.
!      if (ppiclf_ndim .gt. 2) 
!!     >   zdlen = ppiclf_binb(6) - ppiclf_binb(5)
!     >   zdlen = ppiclf_xdrange(2,3) - ppiclf_xdrange(1,3)
!      if (iperiodicx .ne. 0) xdlen = -1
!      if (iperiodicy .ne. 0) ydlen = -1
!      if (iperiodicz .ne. 0) zdlen = -1
!
!      rxdrng(1) = xdlen
!      rxdrng(2) = ydlen
!      rxdrng(3) = zdlen
!
!      ppiclf_npart_gp = 0
!
!      rfac = 1.0d0
!      gFilt = MAX(ppiclf_nndist,ppiclf_filter(1),
!     >            ppiclf_filter(2),ppiclf_filter(3))
!
!
!      do ip=1,ppiclf_npart
!
!         call ppiclf_user_MapProjPart(map,ppiclf_y(1,ip)
!     >         ,ppiclf_ydot(1,ip),ppiclf_ydotc(1,ip),ppiclf_rprop(1,ip))
!
!c        idum = 1
!c        ppiclf_cp_map(idum,ip) = ppiclf_y(idum,ip)
!c        idum = 2
!c        ppiclf_cp_map(idum,ip) = ppiclf_y(idum,ip)
!c        idum = 3
!c        ppiclf_cp_map(idum,ip) = ppiclf_y(idum,ip)
!
!         idum = 0
!         do j=1,ppiclf_lrs
!            idum = idum + 1
!            ppiclf_cp_map(idum,ip) = ppiclf_y(j,ip) ! ppiclf_y(PPICLF_JX/ JY/ JZ/ JVX/ JVY/ JVZ/ JT, ip)
!         enddo
!         idum = ppiclf_lrs
!         do j=1,ppiclf_lrp
!            idum = idum + 1
!            ppiclf_cp_map(idum,ip) = ppiclf_rprop(j,ip) ! ppiclf_rprop(PPICLF_R_JRHOP/ R_JRHOF/ .../ R_WDOTZ, ip)
!         enddo
!         idum = ppiclf_lrs+ppiclf_lrp
!         do j=1,ppiclf_lrp_pro
!            idum = idum + 1
!            ppiclf_cp_map(idum,ip) = map(j) ! map(PPICLF_P_JPHIP/ JFX/ .../ JPHIPW) - these are found in ppiclf_user_MapProjPart
!         enddo
!
!         rxval = ppiclf_cp_map(1,ip) ! ppiclf_y(PPICLF_JX,ip)
!         ryval = ppiclf_cp_map(2,ip) ! ppiclf_y(PPICLF_JY,ip)
!         rzval = 0.0d0
!         if (ppiclf_ndim .gt. 2) rzval = ppiclf_cp_map(3,ip) ! ppiclf_y(PPICLF_JZ,ip)
!
!         iip    = ppiclf_iprop(4,ip) ! ith coordinate of bin
!         jjp    = ppiclf_iprop(5,ip) ! jth coordinate of bin
!         kkp    = ppiclf_iprop(6,ip) ! kth coordinate of bin
!
!         rxl = ppiclf_binb(1) + ppiclf_bins_dx(1)*iip ! min x of bin
!         rxr = rxl + ppiclf_bins_dx(1)                ! max x of bin
!         ryl = ppiclf_binb(3) + ppiclf_bins_dx(2)*jjp
!         ryr = ryl + ppiclf_bins_dx(2)
!         rzl = 0.0d0
!         rzr = 0.0d0
!         if (ppiclf_ndim .gt. 2) then
!            rzl = ppiclf_binb(5) + ppiclf_bins_dx(3)*kkp
!            rzr = rzl + ppiclf_bins_dx(3)
!         endif
!
!         isave = 0
!
!         ! faces
!         do ifc=1,nfacegp
!            ist = (ifc-1)*3
!            ii1 = iip + el_face_num(ist+1) 
!            jj1 = jjp + el_face_num(ist+2)
!            kk1 = kkp + el_face_num(ist+3)
!
!            iig = ii1
!            jjg = jj1
!            kkg = kk1
!
!            distchk = 0.0d0
!            dist = 0.0d0
!            if (ii1-iip .ne. 0) then
!               distchk = distchk + (rfac*gFilt)**2
!               if (ii1-iip .lt. 0) dist = dist +(rxval - rxl)**2
!               if (ii1-iip .gt. 0) dist = dist +(rxval - rxr)**2
!            endif
!            if (jj1-jjp .ne. 0) then
!               distchk = distchk + (rfac*gFilt)**2
!               if (jj1-jjp .lt. 0) dist = dist +(ryval - ryl)**2
!               if (jj1-jjp .gt. 0) dist = dist +(ryval - ryr)**2
!            endif
!            if (ppiclf_ndim .gt. 2) then
!            if (kk1-kkp .ne. 0) then
!               distchk = distchk + (rfac*gFilt)**2
!               if (kk1-kkp .lt. 0) dist = dist +(rzval - rzl)**2
!               if (kk1-kkp .gt. 0) dist = dist +(rzval - rzr)**2
!            endif
!            endif
!            distchk = sqrt(distchk)
!            dist = sqrt(dist)
!
!            if (ang_case==1) then  ! for wedge geometry
!
!               ! Thierry - I dont think it's code efficient to call this subroutine
!               !           for every particle, every ghost face, at every time step
!               !           I'm wondering if it's better if we make the plane values 
!               !           as global values that are initialized in the beginning 
!            
!               call ppiclf_solve_InitAngularPlane(ip,
!     >                                 ang_per_rin  , ang_per_rout  ,
!     >                                 ang_per_angle, ang_per_xangle,
!     >                                 dist1, dist2)
!               if ((dist .gt. distchk).and.(dist1.gt.distchk)
!     >           .and.(dist2.gt.distchk)) cycle
!            else
!               if (dist .gt. distchk) cycle
!            endif
!
!            iflgx = 0
!            iflgy = 0
!            iflgz = 0
!!-----------------------------------------------------------------------
!            ! 08/27/24 - Thierry - modification for angular periodicty starts here
!
!               ! angle between particle and x-axis
!                alpha = atan2(ppiclf_y(PPICLF_JY,ip), 
!     >                        ppiclf_y(PPICLF_JX,ip))
!                
!
!                call ppiclf_solve_InvokeAngularPeriodic(ip, 
!     >                                                  ang_per_flag,
!     >                                                  alpha,         
!     >                                                  ang_per_angle,  
!     >                                                  ang_per_xangle, 
!     >                                                  0)
!
!              ! Thierry - this is how FindParticle implements it
!              ! need to find a way to make the code deal with negative xrot values
!
!            xrank = iig ; yrank=jjg; zrank = kkg
!            ! Thierry - previously placed before the CheckPeriodicBC call, had to move them for the periodic check
!            iadd(1) = ii1
!            iadd(2) = jj1
!            iadd(3) = kk1
!            rxnew(1) = rxval
!            rxnew(2) = ryval
!            rxnew(3) = rzval ! z-coordinate does not change when angular periodicity is invoked
!            
!            ! Angular periodicity check in x- and y-directions
!            if (iig .lt. 0 .or. iig .gt. ppiclf_n_bins(1)-1) then
!              iflgx = 1
!              call ppiclf_comm_CheckAngularBC(xrank,yrank,zrank)
!              if (iperiodicx .ne. 0) cycle
!              iig = xrank
!              jjg = yrank
!            end if
!            
!            if (jjg .lt. 0 .or. jjg .gt. ppiclf_n_bins(2)-1) then
!              iflgy = 1
!              call ppiclf_comm_CheckAngularBC(xrank,yrank,zrank)
!              if (iperiodicy .ne. 0) cycle
!              iig = xrank
!              jjg = yrank
!            end if
!            
!            ! Linear periodicity check in z-direction
!            if (kkg .lt. 0 .or. kkg .gt. ppiclf_n_bins(3)-1) then
!              iflgz = 1
!              kkg =modulo(kkg,ppiclf_n_bins(3))
!              if (iperiodicz .ne. 0) cycle
!              ! rxdrng(3) = ppiclf_xdrange(2,3) - ppiclf_xdrange(1,3)
!              ! rxdrng(3) = -1.0  if not periodic in Z
!              if (rxdrng(3) .gt. 0) then 
!                if (iadd(3) .ge. ppiclf_n_bins(3)) then ! particle leaving from max z-face
!                  rxnew(3) = rxnew(3) - rxdrng(3)
!                elseif (iadd(3) .lt. 0) then ! particle leaving from min z-face
!                  rxnew(3) = rxnew(3) + rxdrng(3)
!                end if ! iadd
!              end if ! rxrdrng
!            else ! z-linear periodicity not applicable
!              kkg = zrank
!            end if ! kkg
!            
!            iflgsum = iflgx + iflgy + iflgz
!            ndumn  = iig + ppiclf_n_bins(1)*jjg + 
!     >                ppiclf_n_bins(1)*ppiclf_n_bins(2)*kkg
!             nrank = ndumn
!
!            if (nrank .eq. ppiclf_nid .and. iflgsum .eq. 0) cycle
!
!            ! 08/27/24 - Thierry - modification for angular periodicty ends here
!!-----------------------------------------------------------------------
!
!            do i=1,isave
!               if (gpsave(i) .eq. nrank .and. iflgsum .eq.0) goto 111
!            enddo
!            isave = isave + 1
!            gpsave(isave) = nrank
!
!            ibctype = iflgx+iflgy+iflgz
!            
!            rxnew(1) = xrot(1)
!            rxnew(2) = xrot(2)
!            ppiclf_cp_map(4,ip) = vrot(1)
!            ppiclf_cp_map(5,ip) = vrot(2)
!                 
!            ppiclf_npart_gp = ppiclf_npart_gp + 1
!            ppiclf_iprop_gp(1,ppiclf_npart_gp) = ppiclf_iprop(1,ip)
!            ppiclf_iprop_gp(2,ppiclf_npart_gp) = ppiclf_iprop(2,ip)
!            ppiclf_iprop_gp(3,ppiclf_npart_gp) = nrank
!            ppiclf_iprop_gp(4,ppiclf_npart_gp) = iig
!            ppiclf_iprop_gp(5,ppiclf_npart_gp) = jjg
!            ppiclf_iprop_gp(6,ppiclf_npart_gp) = kkg
!            ppiclf_iprop_gp(7,ppiclf_npart_gp) = nrank
!
!            ! Thierry - we don't need ppiclf_comm_CheckPeriodicBC anymore for the angular periodic ghost algorithm
!            !           as this is now taken care of when anticipating where the particle might be when calling
!            !           ppiclf_comm_InvokeAngularPeriodic
!            !           we only need to assign xr and vr to ppiclf_rprop_gp
!
!            ppiclf_rprop_gp(1,ppiclf_npart_gp) = rxnew(1) ! ppiclf_y(PPICLF_JX, ip) for the periodic ghost particle
!            ppiclf_rprop_gp(2,ppiclf_npart_gp) = rxnew(2) ! JY
!            ppiclf_rprop_gp(3,ppiclf_npart_gp) = rxnew(3) ! JZ
!            
!            do k=4,ppiclf_lrp_gp
!               ppiclf_rprop_gp(k,ppiclf_npart_gp) = ppiclf_cp_map(k,ip)
!            enddo
!  111 continue
!         enddo
!
!         ! edges
!         do ifc=1,nedgegp
!            ist = (ifc-1)*3
!            ii1 = iip + el_edge_num(ist+1) 
!            jj1 = jjp + el_edge_num(ist+2)
!            kk1 = kkp + el_edge_num(ist+3)
!
!            iig = ii1
!            jjg = jj1
!            kkg = kk1
!
!            distchk = 0.0d0
!            dist = 0.0d0
!            if (ii1-iip .ne. 0) then
!               distchk = distchk + (rfac*gFilt)**2
!               if (ii1-iip .lt. 0) dist = dist +(rxval - rxl)**2
!               if (ii1-iip .gt. 0) dist = dist +(rxval - rxr)**2
!            endif
!            if (jj1-jjp .ne. 0) then
!               distchk = distchk + (rfac*gFilt)**2
!               if (jj1-jjp .lt. 0) dist = dist +(ryval - ryl)**2
!               if (jj1-jjp .gt. 0) dist = dist +(ryval - ryr)**2
!            endif
!            if (ppiclf_ndim .gt. 2) then
!            if (kk1-kkp .ne. 0) then
!               distchk = distchk + (rfac*gFilt)**2
!               if (kk1-kkp .lt. 0) dist = dist +(rzval - rzl)**2
!               if (kk1-kkp .gt. 0) dist = dist +(rzval - rzr)**2
!            endif
!            endif
!            distchk = sqrt(distchk)
!            dist = sqrt(dist)
!
!            if (ang_case==1) then  ! for wedge geometry
!
!               call ppiclf_solve_InitAngularPlane(ip,
!     >                                 ang_per_rin  , ang_per_rout  ,
!     >                                 ang_per_angle, ang_per_xangle,
!     >                                 dist1, dist2)
!               if ((dist .gt. distchk).and.(dist1.gt.distchk)
!     >           .and.(dist2.gt.distchk)) cycle
!            else
!               if (dist .gt. distchk) cycle
!            endif
!
!            iflgx = 0
!            iflgy = 0
!            iflgz = 0
!            ! periodic if out of domain - add some ifsss
!!-----------------------------------------------------------------------
!            ! 08/27/24 - Thierry - modification for angular periodicty starts here
!
!               ! angle between particle and x-axis
!                alpha = atan2(ppiclf_y(PPICLF_JY,ip), 
!     >                        ppiclf_y(PPICLF_JX,ip))
!                
!
!                call ppiclf_solve_InvokeAngularPeriodic(ip, 
!     >                                                  ang_per_flag,
!     >                                                  alpha,         
!     >                                                  ang_per_angle,  
!     >                                                  ang_per_xangle, 
!     >                                                  0)
!
!              ! Thierry - this is how FindParticle implements it
!              ! need to find a way to make the code deal with negative xrot values
!
!            xrank = iig ; yrank=jjg; zrank = kkg
!            ! Thierry - previously placed before the CheckPeriodicBC call, had to move them for the periodic check
!            iadd(1) = ii1
!            iadd(2) = jj1
!            iadd(3) = kk1
!            rxnew(1) = rxval
!            rxnew(2) = ryval
!            rxnew(3) = rzval ! z-coordinate does not change when angular periodicity is invoked
!            
!            ! Angular periodicity check in x- and y-directions
!            if (iig .lt. 0 .or. iig .gt. ppiclf_n_bins(1)-1) then
!              iflgx = 1
!              call ppiclf_comm_CheckAngularBC(xrank,yrank,zrank)
!              if (iperiodicx .ne. 0) cycle
!              iig = xrank
!              jjg = yrank
!            end if
!            
!            if (jjg .lt. 0 .or. jjg .gt. ppiclf_n_bins(2)-1) then
!              iflgy = 1
!              call ppiclf_comm_CheckAngularBC(xrank,yrank,zrank)
!              if (iperiodicy .ne. 0) cycle
!              iig = xrank
!              jjg = yrank
!            end if
!            
!            ! Linear periodicity check in z-direction
!            if (kkg .lt. 0 .or. kkg .gt. ppiclf_n_bins(3)-1) then
!              iflgz = 1
!              kkg =modulo(kkg,ppiclf_n_bins(3))
!              if (iperiodicz .ne. 0) cycle
!              ! rxdrng(3) = ppiclf_xdrange(2,3) - ppiclf_xdrange(1,3)
!              ! rxdrng(3) = -1.0  if not periodic in Z
!              if (rxdrng(3) .gt. 0) then ! particle leaving from max z-face
!                if (iadd(3) .ge. ppiclf_n_bins(3)) then
!                  rxnew(3) = rxnew(3) - rxdrng(3)
!                elseif (iadd(3) .lt. 0) then
!                  rxnew(3) = rxnew(3) + rxdrng(3)
!                end if ! iadd
!              end if ! rxrdrng
!            else ! z-linear periodicity not applicable
!              kkg = zrank
!            end if ! kkg
!            
!            iflgsum = iflgx + iflgy + iflgz
!            ndumn  = iig + ppiclf_n_bins(1)*jjg + 
!     >                ppiclf_n_bins(1)*ppiclf_n_bins(2)*kkg
!             nrank = ndumn
!
!            if (nrank .eq. ppiclf_nid .and. iflgsum .eq. 0) cycle
!
!            ! 08/27/24 - Thierry - modification for angular periodicty ends here
!!-----------------------------------------------------------------------
!
!            do i=1,isave
!               if (gpsave(i) .eq. nrank .and. iflgsum .eq.0) goto 222
!            enddo
!            isave = isave + 1
!            gpsave(isave) = nrank
!
!            ibctype = iflgx+iflgy+iflgz
!
!            rxnew(1) = xrot(1)
!            rxnew(2) = xrot(2)
!            ppiclf_cp_map(4,ip) = vrot(1)
!            ppiclf_cp_map(5,ip) = vrot(2)
!                 
!            ppiclf_npart_gp = ppiclf_npart_gp + 1
!
!            ppiclf_iprop_gp(1,ppiclf_npart_gp) = ppiclf_iprop(1,ip)
!            ppiclf_iprop_gp(2,ppiclf_npart_gp) = ppiclf_iprop(2,ip)
!            ppiclf_iprop_gp(3,ppiclf_npart_gp) = nrank
!            ppiclf_iprop_gp(4,ppiclf_npart_gp) = iig
!            ppiclf_iprop_gp(5,ppiclf_npart_gp) = jjg
!            ppiclf_iprop_gp(6,ppiclf_npart_gp) = kkg
!            ppiclf_iprop_gp(7,ppiclf_npart_gp) = nrank
!
!            ! Thierry - we don't need ppiclf_comm_CheckPeriodicBC anymore for the angular periodic ghost algorithm
!            !           as this is now taken care of when anticipating where the particle might be when calling
!            !           ppiclf_comm_InvokeAngularPeriodic
!            !           we only need to assign xr and vr to ppiclf_rprop_gp
!
!            ppiclf_rprop_gp(1,ppiclf_npart_gp) = rxnew(1) ! ppiclf_y(PPICLF_JX, ip) for the periodic ghost particle
!            ppiclf_rprop_gp(2,ppiclf_npart_gp) = rxnew(2) ! JY
!            ppiclf_rprop_gp(3,ppiclf_npart_gp) = rxnew(3) ! JZ
!            
!            do k=4,ppiclf_lrp_gp
!               ppiclf_rprop_gp(k,ppiclf_npart_gp) = ppiclf_cp_map(k,ip)
!            enddo
!  222 continue
!         enddo
!
!         ! corners
!         do ifc=1,ncornergp
!            ist = (ifc-1)*3
!            ii1 = iip + el_corner_num(ist+1) 
!            jj1 = jjp + el_corner_num(ist+2)
!            kk1 = kkp + el_corner_num(ist+3)
!
!            iig = ii1
!            jjg = jj1
!            kkg = kk1
!
!            distchk = 0.0d0
!            dist = 0.0d0
!            if (ii1-iip .ne. 0) then
!               distchk = distchk + (rfac*gFilt)**2
!               if (ii1-iip .lt. 0) dist = dist +(rxval - rxl)**2
!               if (ii1-iip .gt. 0) dist = dist +(rxval - rxr)**2
!            endif
!            if (jj1-jjp .ne. 0) then
!               distchk = distchk + (rfac*gFilt)**2
!               if (jj1-jjp .lt. 0) dist = dist +(ryval - ryl)**2
!               if (jj1-jjp .gt. 0) dist = dist +(ryval - ryr)**2
!            endif
!            if (ppiclf_ndim .gt. 2) then
!            if (kk1-kkp .ne. 0) then
!               distchk = distchk + (rfac*gFilt)**2
!               if (kk1-kkp .lt. 0) dist = dist +(rzval - rzl)**2
!               if (kk1-kkp .gt. 0) dist = dist +(rzval - rzr)**2
!            endif
!            endif
!            distchk = sqrt(distchk)
!            dist = sqrt(dist)
!
!            if (ang_case==1) then  ! for wedge geometry
!            
!               call ppiclf_solve_InitAngularPlane(ip,
!     >                                 ang_per_rin  , ang_per_rout  ,
!     >                                 ang_per_angle, ang_per_xangle,
!     >                                 dist1, dist2)
!               if ((dist .gt. distchk).and.(dist1.gt.distchk)
!     >           .and.(dist2.gt.distchk)) cycle
!            else
!               if (dist .gt. distchk) cycle
!            endif
!
!            iflgx = 0
!            iflgy = 0
!            iflgz = 0
!
!!-----------------------------------------------------------------------
!            ! 08/27/24 - Thierry - modification for angular periodicty starts here
!
!               ! angle between particle and x-axis
!                alpha = atan2(ppiclf_y(PPICLF_JY,ip), 
!     >                        ppiclf_y(PPICLF_JX,ip))
!                
!
!                call ppiclf_solve_InvokeAngularPeriodic(ip, 
!     >                                                  ang_per_flag,
!     >                                                  alpha,         
!     >                                                  ang_per_angle,  
!     >                                                  ang_per_xangle, 
!     >                                                  0)
!
!              ! Thierry - this is how FindParticle implements it
!              ! need to find a way to make the code deal with negative xrot values
!
!            xrank = iig ; yrank=jjg; zrank = kkg
!            ! Thierry - previously placed before the CheckPeriodicBC call, had to move them for the periodic check
!            iadd(1) = ii1
!            iadd(2) = jj1
!            iadd(3) = kk1
!            rxnew(1) = rxval
!            rxnew(2) = ryval
!            rxnew(3) = rzval ! z-coordinate does not change when angular periodicity is invoked
!            
!            ! Angular periodicity check in x- and y-directions
!            if (iig .lt. 0 .or. iig .gt. ppiclf_n_bins(1)-1) then
!              iflgx = 1
!              call ppiclf_comm_CheckAngularBC(xrank,yrank,zrank)
!              if (iperiodicx .ne. 0) cycle
!              iig = xrank
!              jjg = yrank
!            end if
!            
!            if (jjg .lt. 0 .or. jjg .gt. ppiclf_n_bins(2)-1) then
!              iflgy = 1
!              call ppiclf_comm_CheckAngularBC(xrank,yrank,zrank)
!              if (iperiodicy .ne. 0) cycle
!              iig = xrank
!              jjg = yrank
!            end if
!            
!            ! Linear periodicity check in z-direction
!            if (kkg .lt. 0 .or. kkg .gt. ppiclf_n_bins(3)-1) then
!              iflgz = 1
!              kkg =modulo(kkg,ppiclf_n_bins(3))
!              if (iperiodicz .ne. 0) cycle
!              ! rxdrng(3) = ppiclf_xdrange(2,3) - ppiclf_xdrange(1,3)
!              ! rxdrng(3) = -1.0  if not periodic in Z
!              if (rxdrng(3) .gt. 0) then ! particle leaving from max z-face
!                if (iadd(3) .ge. ppiclf_n_bins(3)) then
!                  rxnew(3) = rxnew(3) - rxdrng(3)
!                elseif (iadd(3) .lt. 0) then
!                  rxnew(3) = rxnew(3) + rxdrng(3)
!                end if ! iadd
!              end if ! rxrdrng
!            else ! z-linear periodicity not applicable
!              kkg = zrank
!            end if ! kkg
!            
!            iflgsum = iflgx + iflgy + iflgz
!            ndumn  = iig + ppiclf_n_bins(1)*jjg + 
!     >                ppiclf_n_bins(1)*ppiclf_n_bins(2)*kkg
!             nrank = ndumn
!
!            if (nrank .eq. ppiclf_nid .and. iflgsum .eq. 0) cycle
!
!            ! 08/27/24 - Thierry - modification for angular periodicty ends here
!!-----------------------------------------------------------------------
!            do i=1,isave
!               if (gpsave(i) .eq. nrank .and. iflgsum .eq.0) goto 333
!            enddo
!            isave = isave + 1
!            gpsave(isave) = nrank
!
!            ibctype = iflgx+iflgy+iflgz
!
!            rxnew(1) = xrot(1)
!            rxnew(2) = xrot(2)
!            ppiclf_cp_map(4,ip) = vrot(1)
!            ppiclf_cp_map(5,ip) = vrot(2)
!
!            ppiclf_npart_gp = ppiclf_npart_gp + 1
!
!            ppiclf_iprop_gp(1,ppiclf_npart_gp) = ppiclf_iprop(1,ip)
!            ppiclf_iprop_gp(2,ppiclf_npart_gp) = ppiclf_iprop(2,ip)
!            ppiclf_iprop_gp(3,ppiclf_npart_gp) = nrank
!            ppiclf_iprop_gp(4,ppiclf_npart_gp) = iig
!            ppiclf_iprop_gp(5,ppiclf_npart_gp) = jjg
!            ppiclf_iprop_gp(6,ppiclf_npart_gp) = kkg
!            ppiclf_iprop_gp(7,ppiclf_npart_gp) = nrank
!
!            ! Thierry - we don't need ppiclf_comm_CheckPeriodicBC anymore for the angular periodic ghost algorithm
!            !           as this is now taken care of when anticipating where the particle might be when calling
!            !           ppiclf_comm_InvokeAngularPeriodic
!            !           we only need to assign xr and vr to ppiclf_rprop_gp
!
!            ppiclf_rprop_gp(1,ppiclf_npart_gp) = rxnew(1) ! ppiclf_y(PPICLF_JX, ip) for the periodic ghost particle
!            ppiclf_rprop_gp(2,ppiclf_npart_gp) = rxnew(2) ! JY
!            ppiclf_rprop_gp(3,ppiclf_npart_gp) = rxnew(3) ! JZ
!
!            do k=4,ppiclf_lrp_gp
!               ppiclf_rprop_gp(k,ppiclf_npart_gp) = ppiclf_cp_map(k,ip)
!            enddo
!  333 continue
!         enddo
!
!      enddo ! ip 
!
!      return
!      end
!!----------------------------------------------------------------------
!      subroutine ppiclf_comm_CheckAngularBC(xrank, yrank, zrank)
!!
!      implicit none
!!
!      include "PPICLF"
!!
!! Local:
!!
!      integer*4 xrank, yrank, zrank
!!
!! Output:
!!
!
!      SELECT CASE (ang_case)
!        CASE(1) ! general wedge ; 0 <= angle < 90
!!          print*, "Wedge CheckAngularBC"
!          xrank  = FLOOR((xrot(1)-ppiclf_binb(1))/ppiclf_bins_dx(1)) 
!          yrank  = FLOOR((xrot(2)-ppiclf_binb(3))/ppiclf_bins_dx(2)) 
!          zrank  = FLOOR((xrot(3)-ppiclf_binb(5))/ppiclf_bins_dx(3))
!
!        CASE(2) ! quarter cylinder ; angle = 90
!!          print*, "Quarter Cylinder CheckAngularBC"
!          xrank  = FLOOR((abs(xrot(1))-ppiclf_binb(1))
!     >                    /ppiclf_bins_dx(1)) 
!          yrank  = FLOOR((abs(xrot(2))-ppiclf_binb(3))
!     >                   /ppiclf_bins_dx(2)) 
!          zrank  = FLOOR((xrot(3)-ppiclf_binb(5))/ppiclf_bins_dx(3))
!
!        CASE(3) ! half cylinder ; angle = 180
!          print*, "Half Cylinder CheckAngularBC"
!
!        CASE DEFAULT
!            call ppiclf_exittr('Invalid Ghost Rotational Case!$',
!     >       0.0d0 ,ppiclf_nid)
!          END SELECT
!
!      return
!      end
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! David's old binning method left below for now
!      finished(1) = 0
!      finished(2) = 0
!      finished(3) = 0
!      total_bin = 1 
!
!      BinMinLen(1) = MAX(BinMinLen(1),BinMinLen(2),BinMinLen(3))
!      do i=1,ppiclf_ndim
!         finished(i) = 0
!         exit_1_array(i) = ppiclf_bins_set(i)
!         exit_2_array(i) = 0
!         if (ppiclf_bins_set(i) .ne. 1) ppiclf_n_bins(i) = 1
!         ppiclf_bins_dx(i) = (ppiclf_binb(2*(i-1)+2) -
!     >                        ppiclf_binb(2*(i-1)+1)  ) / 
!     >                       ppiclf_n_bins(i)
!         ! Make sure exit_2 is not violated by user input
!         if (ppiclf_bins_dx(i) .lt. BinMinLen(1)) then
!            do while (ppiclf_bins_dx(i) .lt. BinMinLen(1))
!               ppiclf_n_bins(i) = max(1, ppiclf_n_bins(i)-1)
!               ppiclf_bins_dx(i) = (ppiclf_binb(2*(i-1)+2) -
!     >                              ppiclf_binb(2*(i-1)+1)  ) / 
!     >                             ppiclf_n_bins(i)
!         WRITE(*,*) "Inf. loop in CreateBin", i, 
!     >              ppiclf_bins_dx(i), BinMinLen(1)
!         call ppiclf_exittr('Inf. loop in CreateBin$',0.0,0)
!            enddo
!         endif
!         total_bin = total_bin*ppiclf_n_bins(i)
!      enddo
!
!      ! Make sure exit_1 is not violated by user input
!      count = 0
!      do while (total_bin > ppiclf_np)
!          count = count + 1;
!          i = modulo((ppiclf_ndim-1)+count,ppiclf_ndim)+1
!          ppiclf_n_bins(i) = max(ppiclf_n_bins(i)-1,1)
!          ppiclf_bins_dx(i) = (ppiclf_binb(2*(i-1)+2) -
!     >                         ppiclf_binb(2*(i-1)+1)  ) / 
!     >                        ppiclf_n_bins(i)
!          total_bin = 1
!          do j=1,ppiclf_ndim
!             total_bin = total_bin*ppiclf_n_bins(j)
!          enddo
!          if (total_bin .le. ppiclf_np) exit
!       enddo
!
!       exit_1 = .false.
!       exit_2 = .false.
!
!       do while (.not. exit_1 .and. .not. exit_2)
!          do i=1,ppiclf_ndim
!             if (exit_1_array(i) .eq. 0) then
!                ppiclf_n_bins(i) = ppiclf_n_bins(i) + 1
!                ppiclf_bins_dx(i) = (ppiclf_binb(2*(i-1)+2) -
!     >                               ppiclf_binb(2*(i-1)+1)  ) / 
!     >                              ppiclf_n_bins(i)
!
!                ! Check conditions
!                ! exit_1
!                total_bin = 1
!                do j=1,ppiclf_ndim
!                   total_bin = total_bin*ppiclf_n_bins(j)
!                enddo
!                if (total_bin .gt. ppiclf_np) then
!                   ! two exit arrays aren't necessary for now, but
!                   ! to make sure exit_2 doesn't slip through, we
!                   ! set both for now
!                   exit_1_array(i) = 1
!                   exit_2_array(i) = 1
!                   ppiclf_n_bins(i) = ppiclf_n_bins(i) - 1
!                   ppiclf_bins_dx(i) = (ppiclf_binb(2*(i-1)+2) -
!     >                                  ppiclf_binb(2*(i-1)+1)  ) / 
!     >                                  ppiclf_n_bins(i)
!                   exit
!                endif
!                
!                ! exit_2
!                if (ppiclf_bins_dx(i) .lt. BinMinLen(1)) then
!                   ! two exit arrays aren't necessary for now, but
!                   ! to make sure exit_2 doesn't slip through, we
!                   ! set both for now
!                   exit_1_array(i) = 1
!                   exit_2_array(i) = 1
!                   ppiclf_n_bins(i) = ppiclf_n_bins(i) - 1
!                   ppiclf_bins_dx(i) = (ppiclf_binb(2*(i-1)+2) -
!     >                                  ppiclf_binb(2*(i-1)+1)  ) / 
!     >                                  ppiclf_n_bins(i)
!                   exit
!                endif
!             endif
!          enddo
!
!          ! full exit_1
!          sum_value = 0
!          do i=1,ppiclf_ndim
!             sum_value = sum_value + exit_1_array(i)
!          enddo
!          if (sum_value .eq. ppiclf_ndim) then
!             exit_1 = .true.
!          endif
!
!          ! full exit_2
!          sum_value = 0
!          do i=1,ppiclf_ndim
!             sum_value = sum_value + exit_2_array(i)
!          enddo
!          if (sum_value .eq. ppiclf_ndim) then
!             exit_2 = .true.
!          endif
!       enddo
!      ! Check for too small bins 
!      rthresh = 1E-12
!      total_bin = 1
!      do i=1,ppiclf_ndim
!         total_bin = total_bin*ppiclf_n_bins(i)
!         if (ppiclf_bins_dx(i) .lt. rthresh) ppiclf_bins_dx(i) = 1.0
!      enddo

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      end module ppiclf_comm
