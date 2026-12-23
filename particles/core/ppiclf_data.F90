#include "PPICLF_USER.h"
#include "PPICLF_STD.h"
!-----------------------------------------------------------------------
!
! Particle, ghost, overlap-grid and wall arrays of ppiclF. They used to
! be fixed-size COMMON arrays (PPICLF_LPART, PPICLF_LPART_GP, PPICLF_LEE,
! PPICLF_LWALL); they are allocated by ppiclf_data_Allocate.
!
! Capacities (number of columns allocated). They start at 1 and only
! grow (ppiclf_data_Grow*): before a transfer, a rank learns how many
! columns it will receive (ppiclf_comm_NumIncoming) and grows first,
! because gslib's crystal router drops what does not fit.
!
! Capacities (number of columns allocated):
!   ppiclf_maxpart  : real particles on this rank
!   ppiclf_maxghost : ghost particles on this rank
!   ppiclf_maxcell  : overlap-grid cells (cells sent to, or received
!                     from, the bins; cell_map, picl_grid, int_fld, ...)
!   ppiclf_maxfv    : fluid-solver cells of this rank (fluid_grid,
!                     int_fld_input, pro_fld)
!   ppiclf_maxwall  : particle-wall triangles
!
! Comes right after ppiclf_unsteady.F90 in ppiclf.F90: the routines below
! USE it.
!
!-----------------------------------------------------------------------
      module ppiclf_data
      use ModDataTypes, only: RFREAL
      use ppiclf_op, only: ppiclf_copy, ppiclf_exittr, ppiclf_prints,&
           &  ppiclf_printsi
      implicit none
      integer ppiclf_maxpart, ppiclf_maxghost, ppiclf_maxcell,&
     &          ppiclf_maxfv, ppiclf_maxwall
      data ppiclf_maxpart, ppiclf_maxghost, ppiclf_maxcell,&
     &     ppiclf_maxfv, ppiclf_maxwall /5*0/

! Rows per cell of fluid_grid and picl_grid (ppiclf_lgrid): centroid
! (1-3), cell lengths (4-6), volume (7), number of boundary faces (8),
! then ppiclf_bflen entries per boundary face: outward normal, face
! centroid, patch number (negative for a particle wall). Set by
! ppiclf_comm_InitOverlapGrid.
      integer, parameter :: ppiclf_bflen = 7
      integer ppiclf_lgrid
      data ppiclf_lgrid /8/
! Lines of points.dat read by each rank (a particle's line is
! rank*ppiclf_idlines + index), and the particles found outside the
! fluid domain this stage
      integer ppiclf_idlines, ppiclf_noutside
      data ppiclf_idlines, ppiclf_noutside /0, 0/

! Field sizes: how many entries each particle or cell carries. Set
! once at start-up by ppiclf_solve_InitLayout (from the user routine
! ppiclf_user_Layout), before any array below is allocated.
!   ppiclf_lrs      : y, y1, ydot, ydotc (the integrated state)
!   ppiclf_lrp      : rprop (properties, gas at the particle, models)
!   ppiclf_lrp_int  : fields interpolated from the gas to the particles
!                     (int_fld, int_fld_input); rprop slots
!                     ppiclf_int_slots(1:ppiclf_lrp_int)
!   ppiclf_lrp_pro  : fields projected from the particles to the gas
!                     (feedbk, pro_fld, pro_fld_picl)
!   ppiclf_lrp_ghost: rprop slots a ghost particle carries,
!                     ppiclf_ghost_slots(1:ppiclf_lrp_ghost)
!   ppiclf_lrp_gp   : ghost row length, ppiclf_lrs + ppiclf_lrp_ghost
!   ppiclf_lrp_restart: rprop slots a restart needs (state carried from
!                     step to step, properties), saved in the particle dump
!                     with those of the particle output,
!                     ppiclf_restart_slots(1:ppiclf_lrp_restart)
      integer ppiclf_lrs, ppiclf_lrp, ppiclf_lrp_int, ppiclf_lrp_pro,&
     &          ppiclf_lrp_ghost, ppiclf_lrp_gp, ppiclf_lrp_restart
      data ppiclf_lrs, ppiclf_lrp, ppiclf_lrp_int, ppiclf_lrp_pro,&
     &     ppiclf_lrp_ghost, ppiclf_lrp_gp, ppiclf_lrp_restart /7*0/
      integer, allocatable :: ppiclf_int_slots(:),&
     &                          ppiclf_ghost_slots(:),&
     &                          ppiclf_restart_slots(:)

! Interpolated fields handed over by the fluid solver this stage
! (ppiclf_solve_InterpFieldUser): ppiclf_int_given(k) is true once
! field k (rprop slot ppiclf_int_slots(k)) has arrived; ppiclf_int_ngiven
! counts them.
      logical, allocatable :: ppiclf_int_given(:)
      integer ppiclf_int_ngiven
      data ppiclf_int_ngiven /0/

! Real particles
      real(RFREAL), allocatable :: ppiclf_y(:,:), ppiclf_y1(:,:),&
     &   ppiclf_ydot(:,:), ppiclf_ydotc(:,:), ppiclf_rprop(:,:),&
     &   ppiclf_feedbk(:,:)
      integer, allocatable :: ppiclf_iprop(:,:)

! Ghost particles, and the real particles' copy for the neighbour search.
! cp_map(:,i): y then all of rprop (ppiclf_lrs+ppiclf_lrp).
! rprop_gp(:,j): y then the rprop slots ppiclf_ghost_slots
! (ppiclf_lrp_gp = ppiclf_lrs+ppiclf_lrp_ghost).
      real(RFREAL), allocatable :: ppiclf_rprop_gp(:,:), ppiclf_cp_map(:,:)
      integer, allocatable :: ppiclf_iprop_gp(:,:)

! Overlap grid. PPICLF_PART2CELL_DIST(ip,i): squared particle-to-cell-
! center offset, each direction scaled by that cell's length,
! sum_l (dx_l/L_l)**2
      real(RFREAL), allocatable :: ppiclf_fluid_grid(:,:),&
     &   ppiclf_int_fld_input(:,:), ppiclf_pro_fld(:,:)
      real(RFREAL), allocatable :: ppiclf_picl_grid(:,:),&
     &   ppiclf_int_fld(:,:), ppiclf_pro_fld_picl(:,:)
      integer, allocatable :: ppiclf_cell_map(:,:),&
     &   ppiclf_cell_map_orig(:,:), ppiclf_cell_map_interp(:,:),&
     &   ppiclf_cell_map_proj(:,:)
      real(RFREAL), allocatable :: ppiclf_part2cell_dist(:,:)
      integer, allocatable :: ppiclf_part2cell_map(:,:),&
     &   ppiclf_npart2cell(:)

! Particle walls
      real(RFREAL), allocatable :: ppiclf_wall_c(:,:), ppiclf_wall_n(:,:)

! Rank of each bin, bins numbered ii + nx*jj + nx*ny*kk from 0
! (ppiclf_comm_CreateBin); -1: the bin has no rank
      integer, allocatable :: ppiclf_bin_rank(:)
! New bins forced by a particle in a bin without a rank
      logical ppiclf_forcebins
      data ppiclf_forcebins /.false./

! Particle output: the fields written to par*.vtu, in order. Field k is
! slot ppiclf_out_slot(k) of the array named by ppiclf_out_source(k)
! (PPICLF_OUT_Y: ppiclf_y, PPICLF_OUT_RPROP: ppiclf_rprop,
! PPICLF_OUT_TAG: ppiclf_iprop), written under ppiclf_out_name(k).
! Filled once by ppiclf_user_OutputFields (ppiclf_io_AddOutputField).
      integer, parameter :: ppiclf_max_out = 80
      integer ppiclf_nout
      data ppiclf_nout /-1/
      integer ppiclf_out_source(ppiclf_max_out),&
     &          ppiclf_out_slot(ppiclf_max_out)
      character*24 ppiclf_out_name(ppiclf_max_out)

! Restart (ppiclf_io_ReadRestart): the bin box of the dump. The first
! ppiclf_comm_CreateBin takes it instead of the particles' extent, so the
! bins are those the uninterrupted run had (it keeps a box while the
! particles stay in it).
      logical ppiclf_restart_bins
      data ppiclf_restart_bins /.false./
      real(RFREAL) ppiclf_restart_binb(6)
! and the fields projected to the fluid cells at the dump, which the next
! stage would have read: ppiclf_solve_InitSolve puts them in place of its
! own projection (made from the particles' newer positions)
      real(RFREAL), allocatable :: ppiclf_restart_pro_fld(:,:)

      contains
!-----------------------------------------------------------------------
! Resize an allocatable array along its particle/cell dimension to n,
! keeping the existing entries and zeroing the new ones.
!-----------------------------------------------------------------------
      subroutine ppiclf_resize_r2(a, n, idim)
      real(RFREAL), allocatable, intent(inout) :: a(:,:)
      integer, intent(inout) :: n
      integer, intent(in) :: idim
      integer m, ierr
      real(RFREAL), allocatable :: t(:,:)
      if (idim .eq. 2) then
        allocate(t(size(a,1),n), stat=ierr)
      else
        allocate(t(n,size(a,2)), stat=ierr)
      end if
      if (ierr .ne. 0) call ppiclf_exittr(&
     &   'Cannot grow a ppiclF array$',0.0d0,n)
      t = 0.0d0
      m = min(size(a,idim), n)
      if (m .gt. 0) then
        if (idim .eq. 2) then
          t(:,1:m) = a(:,1:m)
        else
          t(1:m,:) = a(1:m,:)
        end if
      end if
      call move_alloc(t, a)
      end subroutine ppiclf_resize_r2
!-----------------------------------------------------------------------
      subroutine ppiclf_resize_i2(a, n, idim)
      integer, allocatable, intent(inout) :: a(:,:)
      integer, intent(inout) :: n
      integer, intent(in) :: idim
      integer m, ierr
      integer, allocatable :: t(:,:)
      if (idim .eq. 2) then
        allocate(t(size(a,1),n), stat=ierr)
      else
        allocate(t(n,size(a,2)), stat=ierr)
      end if
      if (ierr .ne. 0) call ppiclf_exittr(&
     &   'Cannot grow a ppiclF array$',0.0d0,n)
      t = 0
      m = min(size(a,idim), n)
      if (m .gt. 0) then
        if (idim .eq. 2) then
          t(:,1:m) = a(:,1:m)
        else
          t(1:m,:) = a(1:m,:)
        end if
      end if
      call move_alloc(t, a)
      end subroutine ppiclf_resize_i2
!-----------------------------------------------------------------------
      subroutine ppiclf_resize_i1(a, n)
      integer, allocatable, intent(inout) :: a(:)
      integer, intent(inout) :: n
      integer m, ierr
      integer, allocatable :: t(:)
      allocate(t(n), stat=ierr)
      if (ierr .ne. 0) call ppiclf_exittr(&
     &   'Cannot grow a ppiclF array$',0.0d0,n)
      t = 0
      m = min(size(a), n)
      if (m .gt. 0) t(1:m) = a(1:m)
      call move_alloc(t, a)
      end subroutine ppiclf_resize_i1
!-----------------------------------------------------------------------
      subroutine ppiclf_resize_r3(a, n)
      ! along the third (particle) dimension
      real(RFREAL), allocatable, intent(inout) :: a(:,:,:)
      integer, intent(inout) :: n
      integer m, ierr
      real(RFREAL), allocatable :: t(:,:,:)
      allocate(t(size(a,1),size(a,2),n), stat=ierr)
      if (ierr .ne. 0) call ppiclf_exittr(&
     &   'Cannot grow a ppiclF array$',0.0d0,n)
      t = 0.0d0
      m = min(size(a,3), n)
      if (m .gt. 0) t(:,:,1:m) = a(:,:,1:m)
      call move_alloc(t, a)
      end subroutine ppiclf_resize_r3
!-----------------------------------------------------------------------
      ! New capacity: at least nneed, and at least 1.5 times the old one
      ! so that a slowly growing count reallocates rarely
      integer function ppiclf_newcap(nold, nneed)
      integer, intent(in) :: nold
      integer, intent(in) :: nneed
      ppiclf_newcap = max(nneed, nold + nold/2, 1)
      end function ppiclf_newcap

!-----------------------------------------------------------------------
      subroutine ppiclf_data_Allocate
!
! Allocates every array of modules ppiclf_data and ppiclf_unsteady that
! is not allocated yet, with the current capacities, and zeroes it.
!
      use ppiclf_unsteady
      use particle_globals
      implicit none
!
!
      integer n, ierr
!
      if (ppiclf_lrs .le. 0) call ppiclf_exittr(&
     &   'Call ppiclf_solve_InitLayout before allocating$',0.0d0,0)
      ierr = 0
      if (.not. allocated(ppiclf_y)) then
        n = ppiclf_maxpart
        allocate(ppiclf_y(ppiclf_lrs,n), ppiclf_y1(ppiclf_lrs,n),&
     &     ppiclf_ydot(ppiclf_lrs,n), ppiclf_ydotc(ppiclf_lrs,n),&
     &     ppiclf_rprop(ppiclf_lrp,n),&
     &     ppiclf_feedbk(ppiclf_lrp_pro,n), ppiclf_iprop(PPICLF_LIP,n),&
     &     ppiclf_cp_map(ppiclf_lrs+ppiclf_lrp,n),&
     &     ppiclf_part2cell_dist(n,27), ppiclf_part2cell_map(n,27),&
     &     ppiclf_npart2cell(n), stat=ierr)
        if (ierr .ne. 0) call ppiclf_exittr(&
     &     'Cannot allocate the particle arrays$',0.0d0,n)
        ppiclf_y = 0.0d0
        ppiclf_y1 = 0.0d0
        ppiclf_ydot = 0.0d0
        ppiclf_ydotc = 0.0d0
        ppiclf_rprop = 0.0d0
        ppiclf_feedbk = 0.0d0
        ppiclf_iprop = 0
        ppiclf_cp_map = 0.0d0
        ppiclf_part2cell_dist = 0.0d0
        ppiclf_part2cell_map = 0
        ppiclf_npart2cell = 0
      end if

      if (.not. allocated(ppiclf_rprop_gp)) then
        n = ppiclf_maxghost
        allocate(ppiclf_rprop_gp(ppiclf_lrp_gp,n),&
     &     ppiclf_iprop_gp(PPICLF_LIP_GP,n), stat=ierr)
        if (ierr .ne. 0) call ppiclf_exittr(&
     &     'Cannot allocate the ghost arrays$',0.0d0,n)
        ppiclf_rprop_gp = 0.0d0
        ppiclf_iprop_gp = 0
      end if

      if (.not. allocated(ppiclf_fluid_grid)) then
        n = ppiclf_maxfv
        allocate(ppiclf_fluid_grid(ppiclf_lgrid,n),&
     &     ppiclf_int_fld_input(n,ppiclf_lrp_int),&
     &     ppiclf_pro_fld(n,ppiclf_lrp_pro), stat=ierr)
        if (ierr .ne. 0) call ppiclf_exittr(&
     &     'Cannot allocate the fluid-cell arrays$',0.0d0,n)
        ppiclf_fluid_grid = 0.0d0
        ppiclf_int_fld_input = 0.0d0
        ppiclf_pro_fld = 0.0d0
      end if

      if (.not. allocated(ppiclf_picl_grid)) then
        n = ppiclf_maxcell
        allocate(ppiclf_picl_grid(ppiclf_lgrid,n),&
     &     ppiclf_int_fld(ppiclf_lrp_int,n),&
     &     ppiclf_pro_fld_picl(ppiclf_lrp_pro,n),&
     &     ppiclf_cell_map(PPICLF_LRMAX,n),&
     &     ppiclf_cell_map_orig(PPICLF_LRMAX,n),&
     &     ppiclf_cell_map_interp(PPICLF_LRMAX,n),&
     &     ppiclf_cell_map_proj(PPICLF_LRMAX,n), stat=ierr)
        if (ierr .ne. 0) call ppiclf_exittr(&
     &     'Cannot allocate the overlap-grid arrays$',0.0d0,n)
        ppiclf_picl_grid = 0.0d0
        ppiclf_int_fld = 0.0d0
        ppiclf_pro_fld_picl = 0.0d0
        ppiclf_cell_map = 0
        ppiclf_cell_map_orig = 0
        ppiclf_cell_map_interp = 0
        ppiclf_cell_map_proj = 0
      end if

      if (.not. allocated(ppiclf_wall_c)) then
        n = ppiclf_maxwall
        allocate(ppiclf_wall_c(9,n), ppiclf_wall_n(4,n), stat=ierr)
        if (ierr .ne. 0) call ppiclf_exittr(&
     &     'Cannot allocate the wall arrays$',0.0d0,n)
        ppiclf_wall_c = 0.0d0
        ppiclf_wall_n = 0.0d0
      end if

      ! Viscous-unsteady history: ppiclf_nUnsteadyData steps, set by
      ! Rocflu from the input (0 unless VISCOUSUNSTEADY >= 1)
      if (.not. allocated(ppiclf_rprop3)) then
        n = max(ppiclf_nUnsteadyData, 0)
        ! history packed per particle: drudt Mixt/Plag (3 each),
        ! dTdt Mixt/Plag, T Mixt/Plag
        ppiclf_lrp3 = 10*n
        allocate(ppiclf_rprop3(ppiclf_lrp3,ppiclf_maxpart),&
     &     ppiclf_TimeBH(n),&
     &     ppiclf_drudtPlag(3,n,ppiclf_maxpart),&
     &     ppiclf_drudtMixt(3,n,ppiclf_maxpart),&
     &     ppiclf_dTdtPlag(n,ppiclf_maxpart),&
     &     ppiclf_dTdtMixt(n,ppiclf_maxpart),&
     &     ppiclf_TMixt(n,ppiclf_maxpart),&
     &     ppiclf_TPlag(n,ppiclf_maxpart), stat=ierr)
        if (ierr .ne. 0) call ppiclf_exittr(&
     &     'Cannot allocate the unsteady history$',0.0d0,n)
      end if

      return
      end
!-----------------------------------------------------------------------
      subroutine ppiclf_data_GrowPart(nneed)
!
! Makes room for nneed real particles on this rank: the particle arrays
! of ppiclf_data and the viscous-unsteady history of ppiclf_unsteady.
!
      use ppiclf_unsteady
      implicit none
      integer, intent(in) :: nneed
      integer n
!
      if (nneed .le. ppiclf_maxpart) return
      n = ppiclf_newcap(ppiclf_maxpart, nneed)
      call ppiclf_resize_r2(ppiclf_y,      n, 2)
      call ppiclf_resize_r2(ppiclf_y1,     n, 2)
      call ppiclf_resize_r2(ppiclf_ydot,   n, 2)
      call ppiclf_resize_r2(ppiclf_ydotc,  n, 2)
      call ppiclf_resize_r2(ppiclf_rprop,  n, 2)
      call ppiclf_resize_r2(ppiclf_feedbk, n, 2)
      call ppiclf_resize_i2(ppiclf_iprop,  n, 2)
      call ppiclf_resize_r2(ppiclf_cp_map, n, 2)
      call ppiclf_resize_r2(ppiclf_part2cell_dist, n, 1)
      call ppiclf_resize_i2(ppiclf_part2cell_map,  n, 1)
      call ppiclf_resize_i1(ppiclf_npart2cell, n)
      if (allocated(ppiclf_rprop3)) then
        call ppiclf_resize_r2(ppiclf_rprop3,   n, 2)
        call ppiclf_resize_r3(ppiclf_drudtPlag, n)
        call ppiclf_resize_r3(ppiclf_drudtMixt, n)
        call ppiclf_resize_r2(ppiclf_dTdtPlag, n, 2)
        call ppiclf_resize_r2(ppiclf_dTdtMixt, n, 2)
        call ppiclf_resize_r2(ppiclf_TMixt,    n, 2)
        call ppiclf_resize_r2(ppiclf_TPlag,    n, 2)
      end if
      ppiclf_maxpart = n

      return
      end
!-----------------------------------------------------------------------
      subroutine ppiclf_data_GrowGhost(nneed)
!
! Makes room for nneed ghost particles on this rank
!
      implicit none
      integer, intent(in) :: nneed
      integer n
!
      if (nneed .le. ppiclf_maxghost) return
      n = ppiclf_newcap(ppiclf_maxghost, nneed)
      call ppiclf_resize_r2(ppiclf_rprop_gp, n, 2)
      call ppiclf_resize_i2(ppiclf_iprop_gp, n, 2)
      ppiclf_maxghost = n

      return
      end
!-----------------------------------------------------------------------
      subroutine ppiclf_data_GrowCell(nneed)
!
! Makes room for nneed overlap-grid cells on this rank
!
      implicit none
      integer, intent(in) :: nneed
      integer n
!
      if (nneed .le. ppiclf_maxcell) return
      n = ppiclf_newcap(ppiclf_maxcell, nneed)
      call ppiclf_resize_r2(ppiclf_picl_grid,       n, 2)
      call ppiclf_resize_r2(ppiclf_int_fld,         n, 2)
      call ppiclf_resize_r2(ppiclf_pro_fld_picl,    n, 2)
      call ppiclf_resize_i2(ppiclf_cell_map,        n, 2)
      call ppiclf_resize_i2(ppiclf_cell_map_orig,   n, 2)
      call ppiclf_resize_i2(ppiclf_cell_map_interp, n, 2)
      call ppiclf_resize_i2(ppiclf_cell_map_proj,   n, 2)
      ppiclf_maxcell = n

      return
      end
!-----------------------------------------------------------------------
      subroutine ppiclf_data_GrowFV(nneed)
!
! Makes room for nneed fluid-solver cells (set once, from Rocflu)
!
      implicit none
      integer, intent(inout) :: nneed
!
      if (nneed .le. ppiclf_maxfv) return
      call ppiclf_resize_r2(ppiclf_fluid_grid,    nneed, 2)
      call ppiclf_resize_r2(ppiclf_int_fld_input, nneed, 1)
      call ppiclf_resize_r2(ppiclf_pro_fld,       nneed, 1)
      ppiclf_maxfv = nneed

      return
      end
!-----------------------------------------------------------------------
      subroutine ppiclf_data_SetGridRows(nrow)
!
! Rows per cell of fluid_grid and picl_grid, set before any cell is
! stored
!
      implicit none
      integer, intent(inout) :: nrow
      integer ierr
!
      if (nrow .eq. ppiclf_lgrid) return
      ppiclf_lgrid = nrow
      if (allocated(ppiclf_fluid_grid)) then
        deallocate(ppiclf_fluid_grid)
        allocate(ppiclf_fluid_grid(nrow,ppiclf_maxfv), stat=ierr)
        if (ierr .ne. 0) call ppiclf_exittr(&
     &     'Cannot allocate the fluid-cell arrays$',0.0d0,nrow)
        ppiclf_fluid_grid = 0.0d0
      end if
      if (allocated(ppiclf_picl_grid)) then
        deallocate(ppiclf_picl_grid)
        allocate(ppiclf_picl_grid(nrow,ppiclf_maxcell), stat=ierr)
        if (ierr .ne. 0) call ppiclf_exittr(&
     &     'Cannot allocate the overlap-grid arrays$',0.0d0,nrow)
        ppiclf_picl_grid = 0.0d0
      end if

      return
      end
!-----------------------------------------------------------------------
      subroutine ppiclf_data_GrowWall(nneed)
!
! Makes room for nneed particle-wall triangles
!
      implicit none
      integer, intent(in) :: nneed
      integer n
!
      if (nneed .le. ppiclf_maxwall) return
      n = ppiclf_newcap(ppiclf_maxwall, nneed)
      call ppiclf_resize_r2(ppiclf_wall_c, n, 2)
      call ppiclf_resize_r2(ppiclf_wall_n, n, 2)
      ppiclf_maxwall = n

      return
      end
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_solve_InitZero
      use ppiclf_unsteady
!
! Allocates ppiclF's arrays on the first call and zeroes them (called
! again on restart, after the particle file is read)
!
      use particle_globals
      IMPLICIT NONE
!
!
      ! Allocate the arrays of module ppiclf_data on the first call.
      ! They start with room for one entry and grow as the run needs
      ! (ppiclf_data_Grow*).
      IF (ppiclf_maxpart .EQ. 0) THEN
        ppiclf_maxpart  = 1
        ppiclf_maxghost = 1
        ppiclf_maxcell  = 1
        ppiclf_maxfv    = 1
        ppiclf_maxwall  = 1
        CALL ppiclf_data_Allocate
      END IF

      ! zero'ing real and ghost particle properties
      ppiclf_y     = 0.0D0
      ppiclf_ydot  = 0.0D0
      ppiclf_ydotc = 0.0D0
      ppiclf_y1    = 0.0D0
      ppiclf_rprop  = 0.0D0
      ppiclf_iprop  = 0
      ppiclf_feedbk = 0.0D0
      ppiclf_iprop_gp = 0
      ppiclf_rprop_gp = 0.0D0

      ppiclf_npart = 0
      ! zero'ing grid properties for interpolation
      ppiclf_int_fld = 0.0D0

      ! viscous-unsteady history
      ppiclf_rprop3    = 0.0D0
      ppiclf_TimeBH    = 0.0D0
      ppiclf_drudtMixt = 0.0D0
      ppiclf_drudtPlag = 0.0D0
      ppiclf_dTdtMixt  = 0.0D0
      ppiclf_dTdtPlag  = 0.0D0
      ppiclf_TMixt     = 0.0D0
      ppiclf_TPlag     = 0.0D0

      RETURN
      END
!-----------------------------------------------------------------------
#ifdef PPICLC
      SUBROUTINE ppiclf_solve_AddParticles(npart,y,rprop)&
     & bind(C, name="ppiclc_solve_AddParticles")
#else
      SUBROUTINE ppiclf_solve_AddParticles(npart,y,rprop)
#endif
!
      use particle_globals
      IMPLICIT NONE
!
!
! Input: 
!
      INTEGER, intent(in) :: npart
      REAL(RFREAL), intent(in) :: y(*)
      REAL(RFREAL), intent(in) :: rprop(*)
!
! Internal:
!
      INTEGER ntotal,i,j
!

      CALL ppiclf_prints('   *Begin AddParticles$')

      IF(npart .lt. 0)&
     &   CALL ppiclf_exittr('Invalid number of particles$',&
     &                      0.0D0,npart)
      CALL ppiclf_data_GrowPart(ppiclf_npart + npart)

      CALL ppiclf_printsi('      -Begin copy particles$',npart)

      CALL ppiclf_copy(ppiclf_y(1,ppiclf_npart+1),&
     &                 y,&
     &                 npart*ppiclf_lrs)
      CALL ppiclf_copy(ppiclf_rprop(1,ppiclf_npart+1),&
     &                 rprop, npart*ppiclf_lrp)

      ppiclf_npart = ppiclf_npart + npart

      CALL ppiclf_printsi('      -Begin copy particles$',ppiclf_npart)

      IF(.NOT. PPICLF_RESTART) THEN
         CALL ppiclf_prints('      -Begin ParticleTag$')
            CALL ppiclf_solve_SetParticleTag(npart)
         CALL ppiclf_prints('       End ParticleTag$')
      END IF

      CALL ppiclf_prints('    End AddParticles$')

      END
!-----------------------------------------------------------------------
      SUBROUTINE ppiclf_solve_SetParticleTag(npart)
!
      use particle_globals
      IMPLICIT NONE
!
! 
! Input: 
! 
      INTEGER, intent(in) :: npart
! 
! Internal: 
! 
      INTEGER i
!
      DO i=ppiclf_npart-npart+1,ppiclf_npart
         ppiclf_iprop(1,i) = i
         ppiclf_iprop(2,i) = ppiclf_nid
         ppiclf_iprop(3,i) = ppiclf_cycle
      END DO

      RETURN
      END
      end module ppiclf_data
