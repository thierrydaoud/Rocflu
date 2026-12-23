!*********************************************************************
!* Illinois Open Source License                                      *
!*                                                                   *
!* University of Illinois/NCSA                                       * 
!* Open Source License                                               *
!*                                                                   *
!* Copyright@2008, University of Illinois.  All rights reserved.     *
!*                                                                   *
!*  Developed by:                                                    *
!*                                                                   *
!*     Center for Simulation of Advanced Rockets                     *
!*                                                                   *
!*     University of Illinois                                        *
!*                                                                   *
!*     www.csar.uiuc.edu                                             *
!*                                                                   *
!* Permission is hereby granted, free of charge, to any person       *
!* obtaining a copy of this software and associated documentation    *
!* files (the "Software"), to deal with the Software without         *
!* restriction, including without limitation the rights to use,      *
!* copy, modify, merge, publish, distribute, sublicense, and/or      *
!* sell copies of the Software, and to permit persons to whom the    *
!* Software is furnished to do so, subject to the following          *
!* conditions:                                                       *
!*                                                                   *
!*                                                                   *
!* @ Redistributions of source code must retain the above copyright  * 
!*   notice, this list of conditions and the following disclaimers.  *
!*                                                                   * 
!* @ Redistributions in binary form must reproduce the above         *
!*   copyright notice, this list of conditions and the following     *
!*   disclaimers in the documentation and/or other materials         *
!*   provided with the distribution.                                 *
!*                                                                   *
!* @ Neither the names of the Center for Simulation of Advanced      *
!*   Rockets, the University of Illinois, nor the names of its       *
!*   contributors may be used to endorse or promote products derived * 
!*   from this Software without specific prior written permission.   *
!*                                                                   *
!* THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,   *
!* EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES   *
!* OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND          *
!* NONINFRINGEMENT.  IN NO EVENT SHALL THE CONTRIBUTORS OR           *
!* COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER       * 
!* LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE,   *
!* ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE    *
!* USE OR OTHER DEALINGS WITH THE SOFTWARE.                          *
!*********************************************************************
!* Please acknowledge The University of Illinois Center for          *
!* Simulation of Advanced Rockets in works and publications          *
!* resulting from this software or its derivatives.                  *
!*********************************************************************
!******************************************************************************
!
! Purpose: one Runge-Kutta stage of the particles. Hands the gas fields to
!   ppiclF, which interpolates them to the particles, integrates the
!   particles, then adds their momentum and energy feedback to the gas
!   residual and stores the particle volume fraction.
!
! Notation: phi_g, phi_p gas and particle volume fractions; rho_g gas
!   density; phi_g rho_g the conserved density cv(CV_MIXT_DENS); u_g gas
!   velocity; D/Dt = d/dt + u_g . grad.
!
!******************************************************************************

SUBROUTINE PICL_Runge(pRegion)

  USE ModDataTypes
  USE ModDataStruct, ONLY : t_region
  USE ModGlobal, ONLY     : t_global
  USE ModError
  USE ModParameters
#ifdef PICL
  USE ModInterfaces, ONLY: RFLU_DecideWrite
  USE ppiclf_solve, ONLY: ppiclf_solve_GetProFld, ppiclf_solve_IntegrateParticle, &
      ppiclf_solve_InterpFieldUser
#endif

#ifdef PICL
!DEC$ NOFREEFORM
#include "PPICLF_USER.h"
#include "PPICLF_STD.h"
!DEC$ FREEFORM
#endif

  IMPLICIT NONE

  TYPE(t_region), POINTER :: pRegion
  TYPE(t_global), POINTER :: global

#ifdef PICL
  ! phi_p is capped at this value (default-real literal, as before)
  REAL(KIND=8), PARAMETER :: volFracCap = 0.62

  LOGICAL :: doWrite
  INTEGER(KIND=4) :: i, k, nCells, outputStep
  INTEGER :: errorFlag
  REAL(KIND=8) :: dtMin, currentTime

  ! Per-cell gas fields handed to ppiclF (one value or one 3-vector per cell)
  ! rho_g
  REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: gasDensity
  ! c, speed of sound
  REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: soundSpeed
  ! T_g
  REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: gasTemp
  ! phi_p, projected from the particles, capped at volFracCap
  REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: particleVolFrac
  ! d(phi_g rho_g)/dt
  REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: dPhiRhoDt
  ! u_g
  REAL(KIND=8), DIMENSION(:,:), ALLOCATABLE :: gasVel
  ! grad(p)
  REAL(KIND=8), DIMENSION(:,:), ALLOCATABLE :: pressureGrad
  ! Du_g/Dt
  REAL(KIND=8), DIMENSION(:,:), ALLOCATABLE :: gasAccel
  ! grad(phi_g rho_g)
  REAL(KIND=8), DIMENSION(:,:), ALLOCATABLE :: phiRhoGrad
  ! grad(rho_g)
  REAL(KIND=8), DIMENSION(:,:), ALLOCATABLE :: gasDensityGrad
  ! div(tau), divergence of the viscous stress
  REAL(KIND=8), DIMENSION(:,:), ALLOCATABLE :: viscousStressDiv
  ! omega = curl(u_g)
  REAL(KIND=8), DIMENSION(:,:), ALLOCATABLE :: vorticity
  ! D(omega)/Dt
  REAL(KIND=8), DIMENSION(:,:), ALLOCATABLE :: vorticityAccel
  ! F_gp/V, force of the gas on the particles per unit volume, projected in
  ! the previous stage; the gas feels -F_gp/V (zero without FEEDBACK)
  REAL(KIND=8), DIMENSION(:,:), ALLOCATABLE :: feedbackPerVol
  ! F_gp and E_gp of this stage, volume-integrated: momentum and energy the
  ! gas gives the particles in each cell (added to the residual)
  REAL(KIND=8), DIMENSION(:,:), ALLOCATABLE :: feedbackMom
  REAL(KIND=8), DIMENSION(:), ALLOCATABLE :: feedbackEnergy

  ! Per-cell work values
  ! velGrad(a,b) = d(u_a)/d(x_b)
  REAL(KIND=8), DIMENSION(3,3) :: velGrad
  ! feedbackGrad(a,b) = d(F_gp,a/V)/d(x_b)
  REAL(KIND=8), DIMENSION(3,3) :: feedbackGrad
  ! Du_g/Dt from the fluxes alone: pressure part -grad(p)/(phi_g rho_g),
  ! no particle feedback
  REAL(KIND=8), DIMENSION(3) :: gasAccelFluxes
  ! omega and D(omega)/Dt of one cell
  REAL(KIND=8), DIMENSION(3) :: omega, dOmegaDt
  ! div(u_g)
  REAL(KIND=8) :: velDiv
  ! phi_g rho_g, 1/(phi_g rho_g), 1/(phi_g rho_g)^2
  REAL(KIND=8) :: phiRho, invPhiRho, invPhiRho2
  ! 1 - phi_p
  REAL(KIND=8) :: gasVolFrac
#endif

!******************************************************************************

  global => pRegion%global

  CALL RegisterFunction(global,'PICL_Runge',__FILE__)

#ifdef PICL
  dtMin       = REAL(global%dtMin,8)
  currentTime = REAL(global%currentTime,8)

  ! ppiclF writes its output in a stage whose output step is 1
  outputStep = 100000000
  doWrite = RFLU_DecideWrite(global)
  IF ( doWrite .EQV. .TRUE. ) outputStep = 1

  nCells = pRegion%grid%nCells
  ALLOCATE(gasDensity(nCells),soundSpeed(nCells),gasTemp(nCells), &
           particleVolFrac(nCells),dPhiRhoDt(nCells),gasVel(nCells,3), &
           pressureGrad(nCells,3),gasAccel(nCells,3),phiRhoGrad(nCells,3), &
           gasDensityGrad(nCells,3),viscousStressDiv(nCells,3), &
           vorticity(nCells,3),vorticityAccel(nCells,3), &
           feedbackPerVol(nCells,3),feedbackMom(nCells,3), &
           feedbackEnergy(nCells),STAT=errorFlag)
  global%error = errorFlag
  IF ( global%error /= ERR_NONE ) THEN
    CALL ErrorStop(global,ERR_ALLOCATE,__LINE__,'PICL_Runge: gas fields')
  END IF ! global%error

  DO i = 1,nCells
    DO k = 1,3
      CALL ppiclf_solve_GetProFld(i,PPICLF_P_JFX+k-1,feedbackPerVol(i,k))
      feedbackPerVol(i,k) = feedbackPerVol(i,k)/pRegion%grid%vol(i)
    END DO ! k
  END DO ! i

! ==============================================================================
! 1. Gas fields of every cell
! ==============================================================================

  DO i = 1,nCells
    phiRho     = pRegion%mixt%cv(CV_MIXT_DENS,i)
    invPhiRho  = 1.0_RFREAL/phiRho
    invPhiRho2 = invPhiRho*invPhiRho

    CALL ppiclf_solve_GetProFld(i,PPICLF_P_JPHIP,particleVolFrac(i))
    particleVolFrac(i) = particleVolFrac(i)/pRegion%grid%vol(i)
    IF ( particleVolFrac(i) .GT. volFracCap ) particleVolFrac(i) = volFracCap
    gasVolFrac = 1.0_RFREAL - particleVolFrac(i)

    gasDensity(i) = phiRho/gasVolFrac
    soundSpeed(i) = pRegion%mixt%dv(DV_MIXT_SOUN,i)
    gasTemp(i)    = pRegion%mixt%dv(DV_MIXT_TEMP,i)
    dPhiRhoDt(i)  = -pRegion%mixt%rhs(CV_MIXT_DENS,i)/pRegion%grid%vol(i)

    DO k = 1,3
      gasVel(i,k) = pRegion%mixt%cv(CV_MIXT_XMOM+k-1,i)/phiRho
    END DO ! k

    DO k = 1,3
      pressureGrad(i,k)     = pRegion%mixt%piclGradCell(k,GRC_MIXT_PRES,i)
      phiRhoGrad(i,k)       = pRegion%mixt%piclGradCell(k,GRC_MIXT_DENS,i)
      gasDensityGrad(i,k)   = pRegion%mixt%piclgradRhog(k,1,i)
      viscousStressDiv(i,k) = pRegion%mixt%diss(CV_MIXT_XMOM+k-1,i) &
                             /pRegion%grid%vol(i)
      velGrad(1:3,k)        = pRegion%mixt%piclGradCell(k,GRC_MIXT_XVEL:GRC_MIXT_ZVEL,i)
      feedbackGrad(1:3,k)   = pRegion%mixt%piclgradFeedback(k,1:3,i)
    END DO ! k

    ! rhs holds the full face pressure flux (p n, not times phi_g) and no
    ! particle feedback yet. gasAccel adds the force on the gas, -F_gp/V,
    ! whose pressure-gradient part is +phi_p grad(p), so that
    ! Du_g/Dt = -grad(p)/rho_g - (F_gp/V + phi_p grad(p))/(phi_g rho_g)
    DO k = 1,3
      gasAccelFluxes(k) = (-pRegion%mixt%rhs(CV_MIXT_XMOM+k-1,i)/pRegion%grid%vol(i) &
                           +gasVel(i,k)*pRegion%mixt%rhs(CV_MIXT_DENS,i)/pRegion%grid%vol(i)) &
                          /phiRho &
                          +DOT_PRODUCT(gasVel(i,:),pRegion%mixt%piclGradCell(:,GRC_MIXT_XVEL+k-1,i))
      gasAccel(i,k) = gasAccelFluxes(k) - feedbackPerVol(i,k)/phiRho
    END DO ! k

    omega(1) = velGrad(3,2) - velGrad(2,3)
    omega(2) = velGrad(1,3) - velGrad(3,1)
    omega(3) = velGrad(2,1) - velGrad(1,2)
    vorticity(i,1:3) = omega(1:3)
    velDiv = velGrad(1,1) + velGrad(2,2) + velGrad(3,3)

    ! D(omega)/Dt, term by term (IJMF paper, Eq. 24)
    ! 1. Vortex stretching, (omega . grad) u_g
    DO k = 1,3
      dOmegaDt(k) = omega(1)*velGrad(k,1) + omega(2)*velGrad(k,2) &
                  + omega(3)*velGrad(k,3)
    END DO ! k
    ! 2. Vortex dilatation, -omega div(u_g)
    DO k = 1,3
      dOmegaDt(k) = dOmegaDt(k) - omega(k)*velDiv
    END DO ! k
    ! 3. Baroclinic, grad(phi_g rho_g) x grad(p) / (phi_g rho_g)^2
    dOmegaDt(1) = dOmegaDt(1) + (phiRhoGrad(i,2)*pressureGrad(i,3) &
                               - phiRhoGrad(i,3)*pressureGrad(i,2))*invPhiRho2
    dOmegaDt(2) = dOmegaDt(2) + (phiRhoGrad(i,3)*pressureGrad(i,1) &
                               - phiRhoGrad(i,1)*pressureGrad(i,3))*invPhiRho2
    dOmegaDt(3) = dOmegaDt(3) + (phiRhoGrad(i,1)*pressureGrad(i,2) &
                               - phiRhoGrad(i,2)*pressureGrad(i,1))*invPhiRho2
    ! 4. Curl of the force on the gas, -curl(F_gp/V) / (phi_g rho_g)
    dOmegaDt(1) = dOmegaDt(1) - (feedbackGrad(3,2) - feedbackGrad(2,3))*invPhiRho
    dOmegaDt(2) = dOmegaDt(2) - (feedbackGrad(1,3) - feedbackGrad(3,1))*invPhiRho
    dOmegaDt(3) = dOmegaDt(3) - (feedbackGrad(2,1) - feedbackGrad(1,2))*invPhiRho
    ! 5. Misalignment, grad(phi_g rho_g) x (F_gp/V) / (phi_g rho_g)^2
    dOmegaDt(1) = dOmegaDt(1) + (phiRhoGrad(i,2)*feedbackPerVol(i,3) &
                               - phiRhoGrad(i,3)*feedbackPerVol(i,2))*invPhiRho2
    dOmegaDt(2) = dOmegaDt(2) + (phiRhoGrad(i,3)*feedbackPerVol(i,1) &
                               - phiRhoGrad(i,1)*feedbackPerVol(i,3))*invPhiRho2
    dOmegaDt(3) = dOmegaDt(3) + (phiRhoGrad(i,1)*feedbackPerVol(i,2) &
                               - phiRhoGrad(i,2)*feedbackPerVol(i,1))*invPhiRho2
    vorticityAccel(i,1:3) = dOmegaDt(1:3)
  END DO ! i

! ==============================================================================
! 2. Interpolate the gas fields to the particles. Each slot must be one that
!    ppiclf_user_Layout lists (AddInterpSlot), given once per stage; ppiclF
!    stops if a listed slot is missing or an unlisted one is given.
! ==============================================================================

  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JRHOG,gasDensity)
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JUX,gasVel(:,1))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JUY,gasVel(:,2))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JUZ,gasVel(:,3))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDPDX,pressureGrad(:,1))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDPDY,pressureGrad(:,2))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDPDZ,pressureGrad(:,3))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JCS,soundSpeed)
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JTG,gasTemp)
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JPHIP,particleVolFrac)
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDUDTX,gasAccel(:,1))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDUDTY,gasAccel(:,2))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDUDTZ,gasAccel(:,3))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDPHIRHODT,dPhiRhoDt)
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDPHIRHODX,phiRhoGrad(:,1))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDPHIRHODY,phiRhoGrad(:,2))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDPHIRHODZ,phiRhoGrad(:,3))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JVORX,vorticity(:,1))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JVORY,vorticity(:,2))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JVORZ,vorticity(:,3))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDRHODX,gasDensityGrad(:,1))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDRHODY,gasDensityGrad(:,2))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDRHODZ,gasDensityGrad(:,3))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDIVTAUX,viscousStressDiv(:,1))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDIVTAUY,viscousStressDiv(:,2))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDIVTAUZ,viscousStressDiv(:,3))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDVORDTX,vorticityAccel(:,1))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDVORDTY,vorticityAccel(:,2))
  CALL ppiclf_solve_InterpFieldUser(PPICLF_R_JDVORDTZ,vorticityAccel(:,3))

! ==============================================================================
! 3. One Runge-Kutta stage of the particles
! ==============================================================================

  CALL ppiclf_solve_IntegrateParticle(1,outputStep,dtMin,currentTime)

! ==============================================================================
! 4. Particle feedback on the gas, then the particle volume fraction
! ==============================================================================

  IF ( global%piclFeedbackFlag == 1 ) THEN
    DO i = 1,nCells
      CALL ppiclf_solve_GetProFld(i,PPICLF_P_JFX,feedbackMom(i,1))
      CALL ppiclf_solve_GetProFld(i,PPICLF_P_JFY,feedbackMom(i,2))
      CALL ppiclf_solve_GetProFld(i,PPICLF_P_JFZ,feedbackMom(i,3))
      ! E_gp includes the work of the forces
      CALL ppiclf_solve_GetProFld(i,PPICLF_P_JE,feedbackEnergy(i))

      IF ( IsNan(feedbackMom(i,1)) .OR. IsNan(feedbackMom(i,2)) .OR. &
           IsNan(feedbackMom(i,3)) .OR. IsNan(feedbackEnergy(i)) ) THEN
        WRITE(*,*) 'PICL_Runge: NaN particle feedback in cell',i, &
                   ' momentum',feedbackMom(i,1:3),' energy',feedbackEnergy(i), &
                   ' cell volume',pRegion%grid%vol(i)
        CALL ErrorStop(global,ERR_INVALID_VALUE,__LINE__,'PICL_Runge: NaN feedback')
      END IF

      DO k = 1,3
        pRegion%mixt%rhs(CV_MIXT_XMOM+k-1,i) = pRegion%mixt%rhs(CV_MIXT_XMOM+k-1,i) &
                                             + feedbackMom(i,k)
      END DO ! k
      pRegion%mixt%rhs(CV_MIXT_ENER,i) = pRegion%mixt%rhs(CV_MIXT_ENER,i) &
                                       + feedbackEnergy(i)
    END DO ! i
  END IF ! global%piclFeedbackFlag

  DO i = 1,nCells
    CALL ppiclf_solve_GetProFld(i,PPICLF_P_JPHIP,particleVolFrac(i))
    particleVolFrac(i) = particleVolFrac(i)/pRegion%grid%vol(i)
    IF ( particleVolFrac(i) .GT. volFracCap ) particleVolFrac(i) = volFracCap
    pRegion%mixt%piclVF(i) = particleVolFrac(i)
  END DO ! i

  DEALLOCATE(gasDensity,soundSpeed,gasTemp,particleVolFrac,dPhiRhoDt,gasVel, &
             pressureGrad,gasAccel,phiRhoGrad,gasDensityGrad,viscousStressDiv, &
             vorticity,vorticityAccel,feedbackPerVol,feedbackMom,feedbackEnergy, &
             STAT=errorFlag)
  global%error = errorFlag
  IF ( global%error /= ERR_NONE ) THEN
    CALL ErrorStop(global,ERR_DEALLOCATE,__LINE__,'PICL_Runge: gas fields')
  END IF ! global%error
#endif

  CALL DeregisterFunction(global)

END SUBROUTINE PICL_Runge
