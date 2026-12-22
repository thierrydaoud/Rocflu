! ******************************************************************************
!
! Purpose: Raw dumps of the state in restart_data/: the fluid, one file per
!   region and step, restart_data/fluid_<step>_<region>.dat (8 and 5 digits),
!   and with particles one file per step for all ranks,
!   restart_data/particles_<step>.dat.
!
! Description: The dump holds the state as it is in memory, real cells only,
!   in double precision, without conversion. It is written with stream access
!   (raw bytes, no Fortran record markers, native byte order):
!
!     CHARACTER(8)  'RFLUDUMP'
!     INTEGER(4)    format version (8; versions 3 to 7 are still read)
!     INTEGER(8)    step
!     REAL(8)       time
!     INTEGER(4)    region, nCells, nCv
!     INTEGER(4)    form of the gas state: 1 = pure (rho, rho*u, ..., rho*E),
!                   2 = volume-weighted ((1-phi)*rho, ...; PICL runs)
!     INTEGER(4)    1 if the PICL fields follow, else 0
!     INTEGER(4)    1 if the pseudo-turbulence fields follow (PSEUDOTURB),
!                   else 0 (not in versions 4 and 5, which have none)
!     REAL(8)       cv(iCv,1:nCells) for iCv = 1..nCv, one variable after
!                   the other
!     PICL only:
!     INTEGER(4)    nNonzero, the cells where piclVF is not 0 (bit pattern),
!                   then INTEGER(4) cells(nNonzero), REAL(8) piclVF(cells)
!     INTEGER(4)    1 if piclgradRhog follows (GRADRHO_WRT 1, for the post
!                   program: every stage recomputes it), else 0; then
!                   REAL(8) piclgradRhog(i,1,1:nCells) for i = 1..3
!     (versions 3, 4: REAL(8) piclVF(1:nCells), then piclgradRhog for i = 1..3)
!     PSEUDOTURB only: REAL(8) DivPhiRsg(i,1:nCells), then FCell(i,1:nCells),
!                   for i = 1..3 (output only), then piclKsg(1:nCells)
!                   (not in versions 3 and 6: 0), then DivPhiQsg(1:nCells),
!                   ECell(1:nCells) (output only, from version 8)
!     INTEGER(4)    number of NSCBC patches (non-reflecting boundaries, whose
!                   face state evolves in time), then per patch: INTEGER(4)
!                   global patch number, nBFaces; REAL(8) face state
!                   cv(iCv,1:nBFaces) for iCv = 1..nCv
!
!   The particle dump (written by ppiclf_io_WriteRestart) holds, with the
!   same stream layout:
!
!     CHARACTER(8)  'PPICLDMP'
!     INTEGER(4)    format version (4; version 3 is still read)
!     INTEGER(8)    step
!     REAL(8)       time
!     INTEGER(4)    nRanks
!     INTEGER(8)    nParticles (all ranks)
!     INTEGER(4)    lrs, lrp, lip (slots of y, rprop, iprop), lrp3 (history
!                   values per particle, 0 without VISCOUSUNSTEADY), lrpPro
!                   (projected fields), nHist (history steps), nTimeBH
!                   (history steps filled)
!     REAL(8)       TimeBH(1:nHist)
!     INTEGER(4)    bin counts (3); REAL(8) bin box (xmin,xmax,ymin,...; 6)
!                   and bin size (3)
!     INTEGER(4)    nOut, then per output field: INTEGER(4) source (1 y,
!                   2 rprop, 3 iprop), INTEGER(4) slot, CHARACTER(24) name
!                   (ppiclf_user_OutputFields: the par*.vtu fields)
!     INTEGER(4)    nSaved, then the rprop slots saved (saved(1:nSaved))
!     for each particle array, in the order y (lrs columns), rprop of the
!     saved slots (nSaved), iprop (lip), rprop3 (lrp3), feedbk (lrpPro):
!     INTEGER(4)    stored(column): 1 a value per particle, 0 the same bits
!                   for every particle of every rank, then the shared values,
!                   REAL(8) (INTEGER(4) for iprop) shared(column), used where
!                   stored is 0
!     INTEGER(8)    particles on each rank (nRanks), fluid cells on each rank
!                   (nRanks), cells of each rank with a projected field not 0
!                   (nRanks)
!     then one block per rank, in rank order: for that rank's particles the
!     stored columns of y, rprop, iprop, rprop3 and feedbk (the feedback to
!     the gas), each (columns,particles); then INTEGER(4) the local numbers
!     of its cells with a projected field not 0 and REAL(8) their projected
!     fields (cells x lrpPro). At the start of a stage the gas reads the
!     projected fields and ppiclF then projects feedbk of the stage before: a
!     restart needs both
!     (version 3: no stored/shared tables, every column in the blocks, no
!     third count, and the projected fields of every cell of the rank)
!
!   Each file is written as <name>.tmp and renamed when it is complete, so
!   an interrupted run never leaves a partial dump under a final name.
!
! ******************************************************************************

MODULE RFLU_ModRestartData

  USE ISO_C_BINDING, ONLY: C_CHAR,C_INT,C_NULL_CHAR

  USE ModDataTypes
  USE ModError
  USE ModParameters
  USE ModMPI
  USE ModGlobal, ONLY: t_global
  USE ModGrid, ONLY: t_grid
  USE ModBndPatch, ONLY: t_patch
  USE ModDataStruct, ONLY: t_region

  IMPLICIT NONE

  PRIVATE
  PUBLIC :: RFLU_WriteRestartData, &
            RFLU_ReadRestartData, &
            RFLU_ChooseStartStep, &
            RFLU_CleanRestartData, &
            RFLU_CreateRestartDataDir, &
            RFLU_FinishRestartFile, &
            RFLU_ParticleDumpName, &
            RFLU_CompleteDumpSteps, &
            RFLU_FluidDumpTime

  INTEGER, PARAMETER, PUBLIC :: RESTART_FORM_PURE = 1, &
                                RESTART_FORM_VOLUME_WEIGHTED = 2

  INTEGER, PARAMETER :: RESTART_DATA_VERSION = 8

  INTERFACE
    FUNCTION c_mkdir(path,mode) BIND(C,NAME='mkdir')
      IMPORT :: C_CHAR,C_INT
      CHARACTER(KIND=C_CHAR) :: path(*)
      INTEGER(C_INT), VALUE :: mode
      INTEGER(C_INT) :: c_mkdir
    END FUNCTION c_mkdir

    FUNCTION c_rename(oldPath,newPath) BIND(C,NAME='rename')
      IMPORT :: C_CHAR,C_INT
      CHARACTER(KIND=C_CHAR) :: oldPath(*),newPath(*)
      INTEGER(C_INT) :: c_rename
    END FUNCTION c_rename

    FUNCTION c_unlink(path) BIND(C,NAME='unlink')
      IMPORT :: C_CHAR,C_INT
      CHARACTER(KIND=C_CHAR) :: path(*)
      INTEGER(C_INT) :: c_unlink
    END FUNCTION c_unlink
  END INTERFACE

CONTAINS

! ******************************************************************************
!
! Purpose: Write the fluid dump of one region.
!
! Input:
!   pRegion     Region data
!
! Notes: rfluinit writes the gas state as initialized (pure, step 0); rflump
!   with particles holds the volume-weighted state and the PICL fields.
!
! Output: None.
!
! ******************************************************************************

  SUBROUTINE RFLU_WriteRestartData(pRegion)

    TYPE(t_region), POINTER :: pRegion

    CHARACTER(CHRLEN) :: dirName,fileName
    INTEGER :: errorFlag,form,i,iCv,iFile,iPatch,nCells,nPatchesNSCBC,withPicl, &
               withPT
#ifdef PICL
    INTEGER(4), ALLOCATABLE :: cells(:)
#endif
    TYPE(t_global), POINTER :: global
    TYPE(t_grid), POINTER :: pGrid
    TYPE(t_patch), POINTER :: pPatch

    global => pRegion%global
    pGrid  => pRegion%grid

    CALL RegisterFunction(global,'RFLU_WriteRestartData',__FILE__)

    nCells = pGrid%nCells

    form     = RESTART_FORM_PURE
    withPicl = 0
    withPT   = 0
#ifdef PICL
    IF ( (global%piclUsed .EQV. .TRUE.) .AND. &
         (global%moduleType /= MODULE_TYPE_INIT) ) THEN
      form     = RESTART_FORM_VOLUME_WEIGHTED
      withPicl = 1
      IF ( global%piclPseudoTurbFlag >= 1 ) withPT = 1
    END IF ! global%piclUsed
#endif

    CALL RFLU_CreateRestartDataDir(global,dirName)

    WRITE(fileName,'(A,I8.8,A,I5.5,A)') TRIM(dirName)//'/fluid_', &
          global%currentStep,'_',pRegion%iRegionGlobal,'.dat'

    IF ( global%myProcid == MASTERPROC .AND. &
         global%verbLevel > VERBOSE_NONE ) THEN
      WRITE(STDOUT,'(A,1X,A,1X,A)') SOLVER_NAME,'Writing fluid dump', &
                                    TRIM(fileName)
    END IF ! global%verbLevel

    OPEN(NEWUNIT=iFile,FILE=TRIM(fileName)//'.tmp',FORM='UNFORMATTED', &
         ACCESS='STREAM',STATUS='REPLACE',IOSTAT=errorFlag)
    IF ( errorFlag /= 0 ) THEN
      CALL ErrorStop(global,ERR_FILE_OPEN,__LINE__,TRIM(fileName)//'.tmp')
    END IF ! errorFlag

    WRITE(iFile) 'RFLUDUMP',INT(RESTART_DATA_VERSION,4), &
                 INT(global%currentStep,8),REAL(global%currentTime,8), &
                 INT(pRegion%iRegionGlobal,4),INT(nCells,4), &
                 INT(pRegion%mixtInput%nCv,4),INT(form,4),INT(withPicl,4), &
                 INT(withPT,4)

    DO iCv = 1,pRegion%mixtInput%nCv
      WRITE(iFile) REAL(pRegion%mixt%cv(iCv,1:nCells),8)
    END DO ! iCv

#ifdef PICL
    IF ( withPicl == 1 ) THEN
      cells = NonzeroCells(pRegion%mixt%piclVF(1:nCells))
      WRITE(iFile) INT(SIZE(cells),4),cells, &
                   REAL(pRegion%mixt%piclVF(cells),8)
      IF ( global%postWriteGradRho .EQV. .TRUE. ) THEN
        WRITE(iFile) 1_4
        DO i = 1,3
          WRITE(iFile) REAL(pRegion%mixt%piclgradRhog(i,1,1:nCells),8)
        END DO ! i
      ELSE
        WRITE(iFile) 0_4
      END IF ! global%postWriteGradRho
    END IF ! withPicl
    IF ( withPT == 1 ) THEN
      DO i = 1,3
        WRITE(iFile) REAL(pRegion%mixt%DivPhiRsg(i,1:nCells),8)
      END DO ! i
      DO i = 1,3
        WRITE(iFile) REAL(pRegion%mixt%FCell(i,1:nCells),8)
      END DO ! i
      WRITE(iFile) REAL(pRegion%mixt%piclKsg(1:nCells),8)
      WRITE(iFile) REAL(pRegion%mixt%DivPhiQsg(1:nCells),8)
      WRITE(iFile) REAL(pRegion%mixt%ECell(1:nCells),8)
    END IF ! withPT
#endif

! NSCBC face states (HasFaceStates)
    nPatchesNSCBC = 0
    DO iPatch = 1,pGrid%nPatches
      pPatch => pRegion%patches(iPatch)
      IF ( HasFaceStates(global,pPatch) ) nPatchesNSCBC = nPatchesNSCBC + 1
    END DO ! iPatch
    WRITE(iFile) INT(nPatchesNSCBC,4)
    DO iPatch = 1,pGrid%nPatches
      pPatch => pRegion%patches(iPatch)
      IF ( HasFaceStates(global,pPatch) ) THEN
        WRITE(iFile) INT(pPatch%iPatchGlobal,4),INT(pPatch%nBFaces,4)
        DO iCv = 1,pRegion%mixtInput%nCv
          WRITE(iFile) REAL(pPatch%mixt%cv(iCv,1:pPatch%nBFaces),8)
        END DO ! iCv
      END IF ! bcKind
    END DO ! iPatch

    CLOSE(iFile,IOSTAT=errorFlag)
    IF ( errorFlag /= 0 ) THEN
      CALL ErrorStop(global,ERR_FILE_CLOSE,__LINE__,TRIM(fileName)//'.tmp')
    END IF ! errorFlag

    CALL RFLU_FinishRestartFile(global,fileName)

    CALL DeregisterFunction(global)

  END SUBROUTINE RFLU_WriteRestartData

! ******************************************************************************
!
! Purpose: Whether a patch is an NSCBC patch whose face states exist: always
!   in rflump; in rfluinit only for the from-scratch and hard-coded initial
!   states (the other ones do not create them).
!
! ******************************************************************************

  LOGICAL FUNCTION HasFaceStates(global,pPatch)

    TYPE(t_global), POINTER :: global
    TYPE(t_patch), POINTER :: pPatch

    HasFaceStates = .FALSE.
    IF ( pPatch%bcKind == BC_KIND_NSCBC ) THEN
      IF ( global%moduleType /= MODULE_TYPE_INIT ) THEN
        HasFaceStates = .TRUE.
      ELSE
        HasFaceStates = (global%initFlowFlag == INITFLOW_FROMSCRATCH) .OR. &
                        (global%initFlowFlag == INITFLOW_FROMHARDCODE)
      END IF ! global%moduleType
    END IF ! pPatch%bcKind

  END FUNCTION HasFaceStates

! ******************************************************************************
!
! Purpose: Number of NSCBC patches of a region.
!
! ******************************************************************************

  INTEGER FUNCTION CountNSCBC(pRegion)

    TYPE(t_region), POINTER :: pRegion

    INTEGER :: iPatch

    CountNSCBC = 0
    DO iPatch = 1,pRegion%grid%nPatches
      IF ( pRegion%patches(iPatch)%bcKind == BC_KIND_NSCBC ) THEN
        CountNSCBC = CountNSCBC + 1
      END IF ! bcKind
    END DO ! iPatch

  END FUNCTION CountNSCBC

! ******************************************************************************
!
! Purpose: Name of the fluid dump of a region at a step.
!
! ******************************************************************************

  FUNCTION FluidDumpName(global,step,iRegionGlobal) RESULT(fileName)

    TYPE(t_global), POINTER :: global
    INTEGER, INTENT(IN) :: step,iRegionGlobal
    CHARACTER(CHRLEN) :: fileName

    WRITE(fileName,'(A,I8.8,A,I5.5,A)') TRIM(global%outDir)// &
          'restart_data/fluid_',step,'_',iRegionGlobal,'.dat'

  END FUNCTION FluidDumpName

! ******************************************************************************
!
! Purpose: Name of the particle dump at a step.
!
! ******************************************************************************

  FUNCTION RFLU_ParticleDumpName(global,step) RESULT(fileName)

    TYPE(t_global), POINTER :: global
    INTEGER, INTENT(IN) :: step
    CHARACTER(CHRLEN) :: fileName

    WRITE(fileName,'(A,I8.8,A)') TRIM(global%outDir)// &
          'restart_data/particles_',step,'.dat'

  END FUNCTION RFLU_ParticleDumpName

! ******************************************************************************
!
! Purpose: The entries of restart_data/ (on the calling rank).
!
! Output:
!   entries     Names, without the directory
!
! ******************************************************************************

  SUBROUTINE ListRestartData(global,entries)

    TYPE(t_global), POINTER :: global
    CHARACTER(CHRLEN), ALLOCATABLE, INTENT(OUT) :: entries(:)

    CHARACTER(CHRLEN) :: dirName,entryName,listName
    INTEGER :: errorFlag,iFile,nEntries

    CALL RFLU_CreateRestartDataDir(global,dirName)
    listName = TRIM(dirName)//'/.listing'
    CALL EXECUTE_COMMAND_LINE('ls -1 '//TRIM(dirName)//' > '// &
                              TRIM(listName),EXITSTAT=errorFlag)

    nEntries = 0
    OPEN(NEWUNIT=iFile,FILE=TRIM(listName),FORM='FORMATTED', &
         STATUS='OLD',IOSTAT=errorFlag)
    IF ( errorFlag == 0 ) THEN
      DO
        READ(iFile,'(A)',IOSTAT=errorFlag) entryName
        IF ( errorFlag /= 0 ) EXIT
        nEntries = nEntries + 1
      END DO
      ALLOCATE(entries(nEntries))
      REWIND(iFile)
      DO nEntries = 1,SIZE(entries)
        READ(iFile,'(A)') entries(nEntries)
      END DO
      CLOSE(iFile,STATUS='DELETE')
    ELSE
      ALLOCATE(entries(0))
    END IF ! errorFlag

  END SUBROUTINE ListRestartData

! ******************************************************************************
!
! Purpose: Step of a dump from its name (-1 if the name is not a dump's).
!
! ******************************************************************************

  SUBROUTINE RFLU_CompleteDumpSteps(global,steps)

! Purpose: The steps of restart_data/ with every dump a run needs to start
!   from them (the fluid dump of every region and, with particles after step
!   0, the particle dump), in increasing order (on the calling rank).
!   Decided from the names in the listing, with no file query per dump.

    TYPE(t_global), POINTER :: global
    INTEGER, ALLOCATABLE, INTENT(OUT) :: steps(:)

    CHARACTER(CHRLEN), ALLOCATABLE :: entries(:)
    INTEGER :: errorFlag,iEntry,iReg,iRegLow,iRegUpp,k,nFound,nSteps,step
    INTEGER, ALLOCATABLE :: found(:)
    LOGICAL, ALLOCATABLE :: haveFluid(:,:),haveParticles(:)

    CALL ListRestartData(global,entries)

! A single-region run has only region 0 (the serial region)
    IF ( global%nRegions == 1 ) THEN
      iRegLow = 0
      iRegUpp = 0
    ELSE
      iRegLow = 1
      iRegUpp = global%nRegions
    END IF ! global%nRegions

! Steps with a fluid dump
    ALLOCATE(found(SIZE(entries)))
    nFound = 0
    DO iEntry = 1,SIZE(entries)
      IF ( entries(iEntry)(1:6) /= 'fluid_' ) CYCLE
      IF ( INDEX(entries(iEntry),'.tmp') > 0 ) CYCLE
      step = DumpStep(entries(iEntry))
      IF ( step < 0 ) CYCLE
      IF ( ANY(found(1:nFound) == step) ) CYCLE
      nFound = nFound + 1
      found(nFound) = step
    END DO ! iEntry

! Dumps present at each of these steps: fluid_<step>_<region>.dat and
! particles_<step>.dat, named as FluidDumpName and RFLU_ParticleDumpName
    ALLOCATE(haveFluid(iRegLow:iRegUpp,nFound),haveParticles(nFound))
    haveFluid     = .FALSE.
    haveParticles = .FALSE.
    DO iEntry = 1,SIZE(entries)
      IF ( INDEX(entries(iEntry),'.tmp') > 0 ) CYCLE
      step = DumpStep(entries(iEntry))
      IF ( step < 0 ) CYCLE
      k = FINDLOC(found(1:nFound),step,DIM=1)
      IF ( k == 0 ) CYCLE
      IF ( (entries(iEntry)(1:6) == 'fluid_') .AND. &
           (LEN_TRIM(entries(iEntry)) == 24) .AND. &
           (entries(iEntry)(21:24) == '.dat') ) THEN
        READ(entries(iEntry)(16:20),'(I5)',IOSTAT=errorFlag) iReg
        IF ( errorFlag /= 0 ) CYCLE
        IF ( (iReg >= iRegLow) .AND. (iReg <= iRegUpp) ) THEN
          haveFluid(iReg,k) = .TRUE.
        END IF ! iReg
      ELSE IF ( (entries(iEntry)(1:10) == 'particles_') .AND. &
                (LEN_TRIM(entries(iEntry)) == 22) .AND. &
                (entries(iEntry)(19:22) == '.dat') ) THEN
        haveParticles(k) = .TRUE.
      END IF ! entries
    END DO ! iEntry

    nSteps = 0
    DO k = 1,nFound
      IF ( .NOT. ALL(haveFluid(:,k)) ) CYCLE
      IF ( (global%piclUsed .EQV. .TRUE.) .AND. (found(k) > 0) .AND. &
           (.NOT. haveParticles(k)) ) CYCLE
      nSteps = nSteps + 1
      found(nSteps) = found(k)
    END DO ! k

    ALLOCATE(steps(nSteps))
    steps = found(1:nSteps)
    CALL SortIntegers(steps)

  END SUBROUTINE RFLU_CompleteDumpSteps

  SUBROUTINE SortIntegers(a)

    INTEGER, INTENT(INOUT) :: a(:)

    INTEGER :: i,j,v

    DO i = 2,SIZE(a)
      v = a(i)
      j = i - 1
      DO WHILE ( j >= 1 )
        IF ( a(j) <= v ) EXIT
        a(j+1) = a(j)
        j = j - 1
      END DO
      a(j+1) = v
    END DO

  END SUBROUTINE SortIntegers

  REAL(8) FUNCTION RFLU_FluidDumpTime(global,step)

! Purpose: The time in the header of the first region's fluid dump of a step.

    TYPE(t_global), POINTER :: global
    INTEGER, INTENT(IN) :: step

    CHARACTER(8) :: magic
    CHARACTER(CHRLEN) :: fileName
    INTEGER :: errorFlag,iFile
    INTEGER(4) :: version
    INTEGER(8) :: dumpStep8

    IF ( global%nRegions == 1 ) THEN
      fileName = FluidDumpName(global,step,0)
    ELSE
      fileName = FluidDumpName(global,step,1)
    END IF ! global%nRegions
    RFLU_FluidDumpTime = 0.0D0
    OPEN(NEWUNIT=iFile,FILE=TRIM(fileName),FORM='UNFORMATTED', &
         ACCESS='STREAM',STATUS='OLD',IOSTAT=errorFlag)
    IF ( errorFlag == 0 ) THEN
      READ(iFile,IOSTAT=errorFlag) magic,version,dumpStep8,RFLU_FluidDumpTime
      CLOSE(iFile)
    END IF ! errorFlag
    IF ( errorFlag /= 0 ) THEN
      CALL ErrorStop(global,ERR_FILE_READ,__LINE__,TRIM(fileName))
    END IF ! errorFlag

  END FUNCTION RFLU_FluidDumpTime

  INTEGER FUNCTION DumpStep(entryName)

    CHARACTER(*), INTENT(IN) :: entryName

    INTEGER :: errorFlag

    DumpStep = -1
    errorFlag = 0
    IF ( entryName(1:6) == 'fluid_' ) THEN
      READ(entryName(7:14),'(I8)',IOSTAT=errorFlag) DumpStep
    ELSE IF ( entryName(1:10) == 'particles_' ) THEN
      READ(entryName(11:18),'(I8)',IOSTAT=errorFlag) DumpStep
    END IF ! entryName
    IF ( errorFlag /= 0 ) DumpStep = -1

  END FUNCTION DumpStep

! The cells whose value is not 0 (bit pattern: -0.0 is kept), in order
  FUNCTION NonzeroCells(values) RESULT(cells)

    REAL(RFREAL), INTENT(IN) :: values(:)
    INTEGER(4), ALLOCATABLE :: cells(:)

    INTEGER :: i,n

    n = 0
    DO i = 1,SIZE(values)
      IF ( TRANSFER(REAL(values(i),8),0_8) /= 0_8 ) n = n + 1
    END DO ! i
    ALLOCATE(cells(n))
    n = 0
    DO i = 1,SIZE(values)
      IF ( TRANSFER(REAL(values(i),8),0_8) /= 0_8 ) THEN
        n = n + 1
        cells(n) = INT(i,4)
      END IF ! TRANSFER
    END DO ! i

  END FUNCTION NonzeroCells

! ******************************************************************************
!
! Purpose: Choose the step the run starts from (START_STEP) and set the start
!   step and time.
!
! Description: Rank 0 decides and broadcasts. START_STEP 0: a new run from
!   rfluinit's step 0 dump. -1: the latest step with every dump the run needs
!   (RFLU_CompleteDumpSteps, from one listing). N: step N, which must have
!   them. The time is read from the header of the first region's dump.
!
! Input:
!   global      Global data
!
! Output: None (global%currentStep, global%currentTime set).
!
! ******************************************************************************

  SUBROUTINE RFLU_ChooseStartStep(global)

    TYPE(t_global), POINTER :: global

    CHARACTER(8) :: magic
    CHARACTER(CHRLEN) :: fileName,stepString
    INTEGER :: chosenStep,errorFlag,iFile
    INTEGER, ALLOCATABLE :: steps(:)
    INTEGER(4) :: version
    INTEGER(8) :: dumpStep8
    REAL(8) :: startTime

    CALL RegisterFunction(global,'RFLU_ChooseStartStep',__FILE__)

    chosenStep = 0
    startTime  = 0.0D0

    IF ( global%myProcid == MASTERPROC ) THEN
      CALL RFLU_CompleteDumpSteps(global,steps)
      IF ( global%startStep == 0 ) THEN
        IF ( .NOT. ANY(steps == 0) ) THEN
          CALL ErrorStop(global,ERR_FILE_EXIST,__LINE__, &
            'restart_data/ has no step 0 fluid dump of every region: run '// &
            'rfluinit first')
        END IF ! steps
      ELSE IF ( global%startStep == -1 ) THEN
        chosenStep = MAXVAL(steps,MASK=(steps > 0),DIM=1)
        IF ( .NOT. ANY(steps > 0) ) THEN
          CALL ErrorStop(global,ERR_FILE_EXIST,__LINE__, &
            'START_STEP -1: restart_data/ has no complete dump after step 0 '// &
            'to restart from')
        END IF ! steps
      ELSE
        chosenStep = global%startStep
        IF ( .NOT. ANY(steps == chosenStep) ) THEN
          WRITE(stepString,'(I0)') chosenStep
          CALL ErrorStop(global,ERR_FILE_EXIST,__LINE__, &
            'START_STEP '//TRIM(stepString)//': restart_data/ does not have '// &
            'the dumps of every region (and the particle dump) of that step')
        END IF ! steps
      END IF ! global%startStep

! A single-region run has only region 0 (the serial region)
      IF ( global%nRegions == 1 ) THEN
        fileName = FluidDumpName(global,chosenStep,0)
      ELSE
        fileName = FluidDumpName(global,chosenStep,1)
      END IF ! global%nRegions
      OPEN(NEWUNIT=iFile,FILE=TRIM(fileName),FORM='UNFORMATTED', &
           ACCESS='STREAM',STATUS='OLD',IOSTAT=errorFlag)
      IF ( errorFlag == 0 ) THEN
        READ(iFile,IOSTAT=errorFlag) magic,version,dumpStep8,startTime
        CLOSE(iFile)
      END IF ! errorFlag
      IF ( errorFlag /= 0 .OR. magic /= 'RFLUDUMP' ) THEN
        CALL ErrorStop(global,ERR_INVALID_MARKER,__LINE__,TRIM(fileName))
      END IF ! errorFlag
    END IF ! global%myProcid

    CALL MPI_Bcast(chosenStep,1,MPI_INTEGER,MASTERPROC,global%mpiComm, &
                   errorFlag)
    CALL MPI_Bcast(startTime,1,MPI_DOUBLE_PRECISION,MASTERPROC, &
                   global%mpiComm,errorFlag)
    global%currentStep = chosenStep
    global%currentTime = REAL(startTime,RFREAL)

    CALL DeregisterFunction(global)

  END SUBROUTINE RFLU_ChooseStartStep

! ******************************************************************************
!
! Purpose: Remove what an earlier run in this directory left behind, so that
!   the run's results replace it.
!
! Description: Rank 0 removes the dumps in restart_data/ newer than the start
!   step and any partial (.tmp) dump. A new run (start step 0) also removes
!   the old-style output of earlier runs: SOL_* (except rfluinit's SOL_0),
!   PARAVIEW_*, par*.vtu, bin*.vtu and the .rin file; a restart leaves it (new
!   par/bin files continue its numbering). The number removed is in
!   global%nFilesRemoved (for the Setup box). Called by every rank.
!
! Input:
!   global      Global data
!
! Output: None.
!
! ******************************************************************************

  SUBROUTINE RFLU_CleanRestartData(global)

    TYPE(t_global), POINTER :: global

    CHARACTER(CHRLEN) :: dirName,entryName,listName
    CHARACTER(CHRLEN), ALLOCATABLE :: entries(:)
    CHARACTER(512) :: command
    INTEGER :: errorFlag,iEntry,iFile,nRemoved,step

    CALL RegisterFunction(global,'RFLU_CleanRestartData',__FILE__)

    nRemoved = 0

    IF ( global%myProcid == MASTERPROC ) THEN
      CALL RFLU_CreateRestartDataDir(global,dirName)
      listName = TRIM(dirName)//'/.listing'

! Dumps newer than the start step, and partial dumps
      CALL ListRestartData(global,entries)
      DO iEntry = 1,SIZE(entries)
        step = DumpStep(entries(iEntry))
        IF ( (step > global%currentStep) .OR. &
             ((step >= 0) .AND. (INDEX(entries(iEntry),'.tmp') > 0)) ) THEN
          IF ( c_unlink(TRIM(dirName)//'/'//TRIM(entries(iEntry))// &
                        C_NULL_CHAR) == 0 ) THEN
            nRemoved = nRemoved + 1
          END IF ! c_unlink
        END IF ! step
      END DO ! iEntry

! Old-style output of earlier runs
      IF ( global%currentStep == 0 ) THEN
        WRITE(command,'(9A)') 'find '//TRIM(global%outDir)//' -maxdepth 1 ', &
          '\( -name "SOL_*" ! -name "SOL_0.00000E+00" ', &
          '-o -name "PARAVIEW_*" ', &
          '-o -name "par[0-9]*.vtu" -o -name "bin[0-9]*.vtu" ', &
          '-o -name "'//TRIM(global%caseName)//'.rin" \) ', &
          '-print -exec rm -rf {} + > ',TRIM(listName)
        CALL EXECUTE_COMMAND_LINE(TRIM(command),EXITSTAT=errorFlag)
        OPEN(NEWUNIT=iFile,FILE=TRIM(listName),FORM='FORMATTED', &
             STATUS='OLD',IOSTAT=errorFlag)
        IF ( errorFlag == 0 ) THEN
          DO
            READ(iFile,'(A)',IOSTAT=errorFlag) entryName
            IF ( errorFlag /= 0 ) EXIT
            nRemoved = nRemoved + 1
          END DO
          CLOSE(iFile,STATUS='DELETE')
        END IF ! errorFlag
      END IF ! global%currentStep
    END IF ! global%myProcid

    global%nFilesRemoved = nRemoved

! Nothing may be written before rank 0 has finished
    CALL MPI_Barrier(global%mpiComm,errorFlag)

    CALL DeregisterFunction(global)

  END SUBROUTINE RFLU_CleanRestartData

! ******************************************************************************
!
! Purpose: Read the fluid dump of one region at the start step: the gas state
!   (real cells; the virtual cells are filled by the exchange and the boundary
!   conditions that follow), the PICL fields and the NSCBC face states.
!
! Description: Step 0 (rfluinit) holds the pure gas state; a later dump holds
!   the state of rflump, volume-weighted with particles, which is used as is.
!
! Input:
!   pRegion     Region data
!
! Output:
!   gradRhogRead  (optional) whether the dump held piclgradRhog
!   energyPTRead  (optional) whether the dump held DivPhiQsg and ECell
!
! ******************************************************************************

  SUBROUTINE RFLU_ReadRestartData(pRegion,gradRhogRead,energyPTRead)

    TYPE(t_region), POINTER :: pRegion
    LOGICAL, INTENT(OUT), OPTIONAL :: gradRhogRead,energyPTRead

    CHARACTER(8) :: magic
    CHARACTER(CHRLEN) :: fileName
    INTEGER :: errorFlag,expectedForm,i,iCv,iFile,iPatch,iPatchDump,iVar
    INTEGER(4) :: dumpRegion,form,nBFacesDump,nCellsDump,nCvDump,nGrad, &
                  nNonzero,nPatchesNSCBC,patchGlobalDump,version,withGrad, &
                  withPicl,withPT
    INTEGER :: nPTFields
    INTEGER(4), ALLOCATABLE :: cells(:)
    INTEGER(8) :: step
    REAL(8) :: dumpTime
    REAL(8), ALLOCATABLE :: nonzero(:),values(:)
    TYPE(t_global), POINTER :: global
    TYPE(t_grid), POINTER :: pGrid
    TYPE(t_patch), POINTER :: pPatch

    global => pRegion%global
    pGrid  => pRegion%grid

    CALL RegisterFunction(global,'RFLU_ReadRestartData',__FILE__)

    fileName = FluidDumpName(global,global%currentStep,pRegion%iRegionGlobal)

    IF ( global%myProcid == MASTERPROC .AND. &
         global%verbLevel > VERBOSE_NONE ) THEN
      WRITE(STDOUT,'(A,1X,A,1X,A)') SOLVER_NAME,'Reading fluid dump', &
                                    TRIM(fileName)
    END IF ! global%verbLevel

    OPEN(NEWUNIT=iFile,FILE=TRIM(fileName),FORM='UNFORMATTED', &
         ACCESS='STREAM',STATUS='OLD',IOSTAT=errorFlag)
    IF ( errorFlag /= 0 ) THEN
      CALL ErrorStop(global,ERR_FILE_OPEN,__LINE__,TRIM(fileName))
    END IF ! errorFlag

    READ(iFile,IOSTAT=errorFlag) magic,version,step,dumpTime,dumpRegion, &
                                 nCellsDump,nCvDump,form,withPicl
    withPT = 0
    IF ( (errorFlag == 0) .AND. ((version == 3) .OR. (version >= 6)) ) THEN
      READ(iFile,IOSTAT=errorFlag) withPT
    END IF ! errorFlag
    IF ( errorFlag /= 0 .OR. magic /= 'RFLUDUMP' .OR. &
         (version < 3) .OR. (version > RESTART_DATA_VERSION) ) THEN
      CALL ErrorStop(global,ERR_INVALID_MARKER,__LINE__,TRIM(fileName)// &
        ': not a fluid dump of this version (rerun rfluinit for step 0)')
    END IF ! errorFlag
    IF ( nCellsDump /= pGrid%nCells .OR. &
         nCvDump /= pRegion%mixtInput%nCv ) THEN
      CALL ErrorStop(global,ERR_INVALID_NCELLS,__LINE__,TRIM(fileName)// &
        ': cells or variables differ from the grid of this region')
    END IF ! nCellsDump
    expectedForm = RESTART_FORM_PURE
    IF ( (global%currentStep > 0) .AND. (global%piclUsed .EQV. .TRUE.) ) THEN
      expectedForm = RESTART_FORM_VOLUME_WEIGHTED
    END IF ! global%currentStep
    IF ( form /= expectedForm ) THEN
      CALL ErrorStop(global,ERR_ILLEGAL_VALUE,__LINE__,TRIM(fileName)// &
        ': written by a run with particles on/off differently from this one')
    END IF ! form

    ALLOCATE(values(pGrid%nCells))
    DO iCv = 1,pRegion%mixtInput%nCv
      READ(iFile,IOSTAT=errorFlag) values
      IF ( errorFlag /= 0 ) THEN
        CALL ErrorStop(global,ERR_FILE_READ,__LINE__,TRIM(fileName))
      END IF ! errorFlag
      pRegion%mixt%cv(iCv,1:pGrid%nCells) = REAL(values,RFREAL)
    END DO ! iCv

! PICL fields: piclVF (versions 3, 4: every cell; 5, 6: the cells not 0), then
! piclgradRhog if the dump has it
    nGrad = 0
    IF ( withPicl == 1 ) THEN
      IF ( version <= 4 ) THEN
        READ(iFile,IOSTAT=errorFlag) values
        nGrad = 3
#ifdef PICL
        IF ( errorFlag == 0 ) THEN
          pRegion%mixt%piclVF(1:pGrid%nCells) = REAL(values,RFREAL)
        END IF ! errorFlag
#endif
      ELSE
        READ(iFile,IOSTAT=errorFlag) nNonzero
        IF ( (errorFlag == 0) .AND. &
             ((nNonzero < 0) .OR. (nNonzero > pGrid%nCells)) ) errorFlag = 1
        IF ( errorFlag == 0 ) THEN
          ALLOCATE(cells(nNonzero),nonzero(nNonzero))
          READ(iFile,IOSTAT=errorFlag) cells,nonzero
        END IF ! errorFlag
        IF ( errorFlag == 0 .AND. nNonzero > 0 ) THEN
          IF ( (MINVAL(cells) < 1) .OR. (MAXVAL(cells) > pGrid%nCells) ) &
            errorFlag = 1
        END IF ! errorFlag
#ifdef PICL
        IF ( errorFlag == 0 ) THEN
          pRegion%mixt%piclVF(1:pGrid%nCells) = 0.0_RFREAL
          pRegion%mixt%piclVF(cells) = REAL(nonzero,RFREAL)
        END IF ! errorFlag
#endif
        IF ( errorFlag == 0 ) READ(iFile,IOSTAT=errorFlag) withGrad
        IF ( errorFlag == 0 ) nGrad = 3*withGrad
      END IF ! version
      IF ( errorFlag /= 0 ) THEN
        CALL ErrorStop(global,ERR_FILE_READ,__LINE__,TRIM(fileName))
      END IF ! errorFlag
      DO i = 1,nGrad
        READ(iFile,IOSTAT=errorFlag) values
        IF ( errorFlag /= 0 ) THEN
          CALL ErrorStop(global,ERR_FILE_READ,__LINE__,TRIM(fileName))
        END IF ! errorFlag
#ifdef PICL
        pRegion%mixt%piclgradRhog(i,1,1:pGrid%nCells) = REAL(values,RFREAL)
#endif
      END DO ! i
    END IF ! withPicl
    IF ( PRESENT(gradRhogRead) ) gradRhogRead = (nGrad > 0)
    IF ( PRESENT(energyPTRead) ) energyPTRead = (withPT == 1) .AND. (version >= 8)

! Pseudo-turbulence fields: DivPhiRsg x, y, z, FCell x, y, z, then piclKsg
! (from version 7), then DivPhiQsg and ECell (from version 8)
    IF ( withPT == 1 ) THEN
      nPTFields = 6
      IF ( version >= 7 ) nPTFields = 7
      IF ( version >= 8 ) nPTFields = 9
      DO iVar = 1,nPTFields
        READ(iFile,IOSTAT=errorFlag) values
        IF ( errorFlag /= 0 ) THEN
          CALL ErrorStop(global,ERR_FILE_READ,__LINE__,TRIM(fileName))
        END IF ! errorFlag
#ifdef PICL
        IF ( iVar <= 3 ) THEN
          pRegion%mixt%DivPhiRsg(iVar,1:pGrid%nCells) = REAL(values,RFREAL)
        ELSE IF ( iVar <= 6 ) THEN
          pRegion%mixt%FCell(iVar-3,1:pGrid%nCells) = REAL(values,RFREAL)
        ELSE IF ( iVar == 7 ) THEN
          pRegion%mixt%piclKsg(1:pGrid%nCells) = REAL(values,RFREAL)
        ELSE IF ( iVar == 8 ) THEN
          pRegion%mixt%DivPhiQsg(1:pGrid%nCells) = REAL(values,RFREAL)
        ELSE
          pRegion%mixt%ECell(1:pGrid%nCells) = REAL(values,RFREAL)
        END IF ! iVar
#endif
      END DO ! iVar
    END IF ! withPT
    DEALLOCATE(values)

! NSCBC face states, matched to the local patches by global patch number
    READ(iFile,IOSTAT=errorFlag) nPatchesNSCBC
    IF ( errorFlag /= 0 ) THEN
      CALL ErrorStop(global,ERR_FILE_READ,__LINE__,TRIM(fileName))
    END IF ! errorFlag
    DO iPatchDump = 1,nPatchesNSCBC
      READ(iFile,IOSTAT=errorFlag) patchGlobalDump,nBFacesDump
      pPatch => NULL()
      DO iPatch = 1,pGrid%nPatches
        IF ( pRegion%patches(iPatch)%iPatchGlobal == patchGlobalDump ) THEN
          pPatch => pRegion%patches(iPatch)
        END IF ! iPatchGlobal
      END DO ! iPatch
      IF ( errorFlag /= 0 .OR. (.NOT. ASSOCIATED(pPatch)) ) THEN
        CALL ErrorStop(global,ERR_FILE_READ,__LINE__,TRIM(fileName)// &
          ': NSCBC patch not found in this region')
      END IF ! errorFlag
      IF ( pPatch%bcKind /= BC_KIND_NSCBC .OR. &
           pPatch%nBFaces /= nBFacesDump ) THEN
        CALL ErrorStop(global,ERR_ILLEGAL_VALUE,__LINE__,TRIM(fileName)// &
          ': the NSCBC patches differ from the .bc file and grid')
      END IF ! pPatch%bcKind
      ALLOCATE(values(nBFacesDump))
      DO iCv = 1,pRegion%mixtInput%nCv
        READ(iFile,IOSTAT=errorFlag) values
        IF ( errorFlag /= 0 ) THEN
          CALL ErrorStop(global,ERR_FILE_READ,__LINE__,TRIM(fileName))
        END IF ! errorFlag
        pPatch%mixt%cv(iCv,1:nBFacesDump) = REAL(values,RFREAL)
      END DO ! iCv
      pPatch%mixt%cvState = CV_MIXT_STATE_CONS
      DEALLOCATE(values)
    END DO ! iPatchDump
    IF ( nPatchesNSCBC /= CountNSCBC(pRegion) ) THEN
      CALL ErrorStop(global,ERR_ILLEGAL_VALUE,__LINE__,TRIM(fileName)// &
        ': no face states for every NSCBC patch of this region')
    END IF ! nPatchesNSCBC

    CLOSE(iFile)

    CALL DeregisterFunction(global)

  END SUBROUTINE RFLU_ReadRestartData

! ******************************************************************************
!
! Purpose: Create restart_data/ (on the calling rank; an existing directory
!   is not an error, so every rank may call it without a barrier).
!
! Input:
!   global      Global data
!
! Output:
!   dirName     The directory name, without a trailing /
!
! ******************************************************************************

  SUBROUTINE RFLU_CreateRestartDataDir(global,dirName)

    TYPE(t_global), POINTER :: global
    CHARACTER(*), INTENT(OUT) :: dirName

    INTEGER(C_INT) :: mkdirStatus

    dirName = TRIM(global%outDir)//'restart_data'
    mkdirStatus = c_mkdir(TRIM(dirName)//C_NULL_CHAR,INT(O'755',C_INT))

  END SUBROUTINE RFLU_CreateRestartDataDir

! ******************************************************************************
!
! Purpose: Give a dump written as <fileName>.tmp its final name.
!
! Input:
!   global      Global data
!   fileName    Final name of the dump
!
! Output: None.
!
! ******************************************************************************

  SUBROUTINE RFLU_FinishRestartFile(global,fileName)

    TYPE(t_global), POINTER :: global
    CHARACTER(*), INTENT(IN) :: fileName

    IF ( c_rename(TRIM(fileName)//'.tmp'//C_NULL_CHAR, &
                  TRIM(fileName)//C_NULL_CHAR) /= 0 ) THEN
      CALL ErrorStop(global,ERR_FILE_CLOSE,__LINE__,TRIM(fileName))
    END IF ! c_rename

  END SUBROUTINE RFLU_FinishRestartFile


END MODULE RFLU_ModRestartData
