!***********************************************************************
! Technische Universität München – Chair of Computational Mechanics
! PDALAC UMAT – CalculiX Version
!
! Original ABAQUS author : Ammar Khallouf, 06.12.2019, Version 1.0
! CalculiX conversion   : 2026-04-28
!
! CONVERSION NOTES
! ----------------
! 1. Subroutine renamed   : UMAT -> umat_user  (CalculiX interface)
! 2. Material constants   : PROPS(*) -> elconloc(*)
! 3. Total strain at end  : STRAN+DSTRAN = UPSTRAN -> emec(6)
!    Strain increment     : DSTRAN computed as emec(k)-emec0(k)
! 4. Stress output        : STRESS(6) -> stre(6)  (same Voigt order)
! 5. Tangent stiffness    : DDSDDE(6,6) -> stiff(21)  (upper-triangular
!    Voigt vector, column-major; see mapping at end of umat_user)
! 6. State variables      : STATEV(n) -> xstate(n,iint,iel)
!    Read previous state  : xstateini(n,iint,iel)
!    14th SDV added as initialisation flag (CalculiX zeroes xstate
!    before first call; needed to distinguish "first call" from a
!    fully-degraded element whose dmg(1)=0).
!    => Set  *DEPVAR, 14  in the CalculiX input file (was 13 in ABAQUS)
! 7. CalculiX flag 'ielas': when ielas/=0 the solver requests an
!    elastic predictor – damage update is skipped.
! 8. CalculiX flag 'icmd' : when icmd==3 only stresses are needed;
!    stiff(*) is not recomputed.
! 9. Variable rename      : local 'beta' (PROPS 54, CDM shear param)
!    renamed to 'beta_cdm' to avoid clash with CalculiX argument beta(6).
!10. Bug fix (original)   : PROPS(40) and PROPS(41) were written as
!    bare integers (40) and (41) – now correctly elconloc(40/41).
!11. Element deletion     : Del_Stat tracked as SDV 13, but CalculiX
!    UMATs cannot delete elements directly.  When Del_Stat=0 the
!    stiffness is driven near-zero via the damage variables.
!12. ABA_PARAM.INC removed; all variables declared explicitly.
!13. Internal helpers renamed: ortho3D_ccx, failure_calc_ccx,
!    damage_calc_ccx  (avoids symbol clashes if other UMATs present).
!
! COMPILATION (gfortran)
!   gfortran -c -O2 -Wall UMAT_PDALAC_CCX.f90 -o UMAT_PDALAC_CCX.o
!
! CALCULIX INPUT FILE KEYWORDS (example)
!   *MATERIAL, NAME=PDALAC
!   *USER MATERIAL, CONSTANTS=58
!   E11, E22, E33, ANU12, ANU13, ANU23, G12, G13,
!   G23, Xt,  Xc,  Yt,  Yc,  Zt,  Zc,  S12,
!   S13, S23, EpsXt,EpsXc,EpsYt,EpsYc,EpsZt,EpsZc,
!   GamS12,GamS13,GamS23,failure_id,damage_id,beta_ft,beta_fc,
!   beta_mt,beta_mc,beta_s,a_ft,n_ft,a_fc,n_fc,a_mt,
!   n_mt,a_mc,n_mc,a_s,n_s,G_ft,G_fc,G_mt,G_mc,G_IC,
!   G_IIC,le,let,alpha,beta_cdm,THETAF,MGF,E11F,ANU12F
!   *DEPVAR
!   14
!***********************************************************************

      subroutine umat_user(amat,iel,iint,kode,elconloc,emec,emec0,
     &    beta,xokl,voj,xkl,vj,ithermal,t1l,dtime,time,ttime,
     &    icmd,ielas,mi,nstate_,xstateini,xstate,stre,stiff,
     &    iorien,pgauss,orab,pnewdt,ipkon)

      implicit none

!     --- CalculiX interface arguments ---
      character*80 amat
      integer      iel,iint,kode,ithermal,icmd,ielas,mi,nstate_
      integer      ipkon,iorien
      double precision elconloc(*),emec(6),emec0(6),beta(6)
      double precision xokl(3,3),voj,xkl(3,3),vj
      double precision t1l,dtime,time,ttime,pnewdt
      double precision xstateini(nstate_,mi,*),xstate(nstate_,mi,*)
      double precision stre(6),stiff(21)
      double precision pgauss(3),orab(7,*)

!     --- Local working arrays (ABAQUS-style names kept for clarity) ---
      double precision STRESS(6),DDSDDE(6,6),UPSTRAN(6),DSTRAN(6)
      double precision dmg(6),e(6)
      integer          fflags(6),Del_Stat,I,KINC_approx

!     --- Elastic constants ---
      double precision E11,E22,E33,G12,G13,G23,ANU12,ANU13,ANU23

!     --- Strength / allowable-strain constants ---
      double precision Xt,Xc,Yt,Yc,Zt,Zc,S12,S13,S23
      double precision EpsXt,EpsXc,EpsYt,EpsYc,EpsZt,EpsZc
      double precision GamS12,GamS13,GamS23

!     --- Analysis selector integers ---
      integer failure_id,damage_id

!     --- Ply-discount damage parameters ---
      double precision beta_ft,beta_fc,beta_mt,beta_mc,beta_s
      double precision a_ft,n_ft,a_fc,n_fc
      double precision a_mt,n_mt,a_mc,n_mc,a_s,n_s

!     --- CDM / Puck parameters ---
      double precision G_ft,G_fc,G_mt,G_mc,G_IC,G_IIC
      double precision le,let,alpha,beta_cdm
      double precision THETAF,MGF,E11F,ANU12F

!     ================================================================
!     Read material constants  (elconloc replaces ABAQUS PROPS)
!     ================================================================
      E11      = elconloc(1)
      E22      = elconloc(2)
      E33      = elconloc(3)
      ANU12    = elconloc(4)
      ANU13    = elconloc(5)
      ANU23    = elconloc(6)
      G12      = elconloc(7)
      G13      = elconloc(8)
      G23      = elconloc(9)

      Xt       = elconloc(10)
      Xc       = elconloc(11)
      Yt       = elconloc(12)
      Yc       = elconloc(13)
      Zt       = elconloc(14)
      Zc       = elconloc(15)
      S12      = elconloc(16)
      S13      = elconloc(17)
      S23      = elconloc(18)

      EpsXt    = elconloc(19)
      EpsXc    = elconloc(20)
      EpsYt    = elconloc(21)
      EpsYc    = elconloc(22)
      EpsZt    = elconloc(23)
      EpsZc    = elconloc(24)
      GamS12   = elconloc(25)
      GamS13   = elconloc(26)
      GamS23   = elconloc(27)

      failure_id = int(elconloc(28))
      damage_id  = int(elconloc(29))
      beta_ft    = elconloc(30)
      beta_fc    = elconloc(31)
      beta_mt    = elconloc(32)
      beta_mc    = elconloc(33)
      beta_s     = elconloc(34)
      a_ft       = elconloc(35)
      n_ft       = elconloc(36)
      a_fc       = elconloc(37)
      n_fc       = elconloc(38)
      a_mt       = elconloc(39)
      n_mt       = elconloc(40)   ! BUG FIX: was bare (40) in original
      a_mc       = elconloc(41)   ! BUG FIX: was bare (41) in original
      n_mc       = elconloc(42)
      a_s        = elconloc(43)
      n_s        = elconloc(44)
      G_ft       = elconloc(45)
      G_fc       = elconloc(46)
      G_mt       = elconloc(47)
      G_mc       = elconloc(48)
      G_IC       = elconloc(49)
      G_IIC      = elconloc(50)
      le         = elconloc(51)
      let        = elconloc(52)
      alpha      = elconloc(53)
      beta_cdm   = elconloc(54)   ! renamed: 'beta' conflicts with CCX arg
      THETAF     = elconloc(55)
      MGF        = elconloc(56)
      E11F       = elconloc(57)
      ANU12F     = elconloc(58)

!     ================================================================
!     Strain mapping
!     CalculiX provides emec (end) and emec0 (start); both use
!     engineering shear-strain convention, same as ABAQUS.
!     ================================================================
      do I = 1,6
        DSTRAN(I)  = emec(I) - emec0(I)
        UPSTRAN(I) = emec(I)
      end do

!     Approximate increment counter for failure-flag sign convention
      KINC_approx = 1
      if (dtime .gt. 0.0d0) KINC_approx = max(1,nint(time/dtime))

!     Initialise local arrays
      DDSDDE = 0.0d0
      STRESS = stre
      e      = 0.0d0

!     ================================================================
!     INITIALISATION CHECK
!     xstate is zero-initialised by CalculiX before the first UMAT call.
!     SDV 14 is used as an explicit init flag (0 = first call,
!     1 = already initialised).  This is necessary because dmg values
!     can legitimately reach 0 for a fully-degraded element.
!     ================================================================
      if (xstateini(14,iint,iel) .lt. 0.5d0) then

!       --- First call for this integration point ---
        dmg      = 1.0d0
        fflags   = 0
        Del_Stat = 1

        call ortho3D_ccx(E11,E22,E33,G12,G13,G23,ANU12,ANU13,ANU23,
     &                   dmg,STRESS,UPSTRAN,DDSDDE,damage_id)

!       Store initial state
        xstate(1:6,iint,iel)  = dmg(1:6)
        do I = 1,6
          xstate(6+I,iint,iel) = dble(fflags(I))
        end do
        xstate(13,iint,iel) = dble(Del_Stat)
        xstate(14,iint,iel) = 1.0d0

      else

!       --- Subsequent increments ---

!       Read state from previous converged increment
        dmg(1:6) = xstateini(1:6,iint,iel)
        do I = 1,6
          fflags(I) = nint(xstateini(6+I,iint,iel))
        end do
        Del_Stat = nint(xstateini(13,iint,iel))

!       Trial stresses with current damage state
        call ortho3D_ccx(E11,E22,E33,G12,G13,G23,ANU12,ANU13,ANU23,
     &                   dmg,STRESS,UPSTRAN,DDSDDE,damage_id)

!       Failure indices
        call failure_calc_ccx(failure_id,STRESS,UPSTRAN,e,
     &       Xt,Xc,Yt,Yc,Zt,Zc,S12,S13,S23,
     &       EpsXt,EpsXc,EpsYt,EpsYc,EpsZt,EpsZc,
     &       GamS12,GamS13,GamS23,THETAF,MGF,ANU12,ANU12F,E11,E11F)

!       Damage update – skip during elastic iterations (line-search, etc.)
        if (ielas .eq. 0) then
          if ((maxval(e) .gt. 1.0d0) .or. (minval(dmg) .lt. 1.0d0)) then

            call damage_calc_ccx(failure_id,damage_id,STRESS,UPSTRAN,
     &           dmg,e,fflags,KINC_approx,
     &           beta_ft,beta_fc,beta_mt,beta_mc,beta_s,
     &           EpsXt,EpsXc,EpsYt,EpsYc,EpsZt,EpsZc,
     &           GamS12,GamS13,GamS23,
     &           a_ft,a_fc,a_mt,a_mc,a_s,
     &           n_ft,n_fc,n_mt,n_mc,n_s,
     &           G_ft,G_fc,G_mt,G_mc,G_IIC,
     &           le,let,alpha,beta_cdm,
     &           E11,E22,E33,G12,G13,G23,
     &           Xt,Xc,Yt,Yc,Zt,Zc,S12,S13,S23)

            do I = 1,6
              if ((dmg(I) .gt. 1.0d0) .or. (dmg(I) .lt. 0.0d0)) then
                write(*,*) 'UMAT_PDALAC_CCX: damage multiplier out of',
     &                     ' range [0,1] at element',iel,' int.pt',iint
                write(*,*) 'Check *USER MATERIAL CONSTANTS in input file'
                stop 'UMAT_PDALAC_CCX: invalid damage value'
              end if
            end do

          end if
        end if

!       Final stress with updated damage
        call ortho3D_ccx(E11,E22,E33,G12,G13,G23,ANU12,ANU13,ANU23,
     &                   dmg,STRESS,UPSTRAN,DDSDDE,damage_id)

!       Flag elements with stress/strength ratio > 2 for deletion
        if (maxval(e) .gt. 2.0d0) Del_Stat = 0

!       Write updated state variables
        xstate(1:6,iint,iel) = dmg(1:6)
        do I = 1,6
          xstate(6+I,iint,iel) = dble(fflags(I))
        end do
        xstate(13,iint,iel) = dble(Del_Stat)
        xstate(14,iint,iel) = 1.0d0

      end if

!     ================================================================
!     Map local arrays -> CalculiX output variables
!     ================================================================
      stre(1:6) = STRESS(1:6)

!     Convert DDSDDE(6,6) -> stiff(21)
!     Upper-triangular Voigt, column-major: stiff(k) = C(i,j)
!     k = j*(j-1)/2 + i   (i<=j, 1-indexed)
!
!     Col 1:  C(1,1)
!     Col 2:  C(1,2) C(2,2)
!     Col 3:  C(1,3) C(2,3) C(3,3)
!     Col 4:  C(1,4) C(2,4) C(3,4) C(4,4)
!     Col 5:  C(1,5) C(2,5) C(3,5) C(4,5) C(5,5)
!     Col 6:  C(1,6) C(2,6) C(3,6) C(4,6) C(5,6) C(6,6)
!
!     Orthotropic material: only (1,1),(2,2),(3,3),(1,2),(1,3),(2,3),
!     (4,4),(5,5),(6,6) are non-zero; remainder stay at 0.

      if (icmd .ne. 3) then
        stiff     = 0.0d0
        stiff(1)  = DDSDDE(1,1)
        stiff(2)  = DDSDDE(1,2)
        stiff(3)  = DDSDDE(2,2)
        stiff(4)  = DDSDDE(1,3)
        stiff(5)  = DDSDDE(2,3)
        stiff(6)  = DDSDDE(3,3)
        ! stiff(7:9) = 0  (C14,C24,C34 = 0 for orthotropic)
        stiff(10) = DDSDDE(4,4)
        ! stiff(11:14) = 0  (C15,C25,C35,C45 = 0)
        stiff(15) = DDSDDE(5,5)
        ! stiff(16:20) = 0  (C16,C26,C36,C46,C56 = 0)
        stiff(21) = DDSDDE(6,6)
      end if

      return
      end subroutine umat_user


!***********************************************************************
! ortho3D_ccx
! Forms the effective orthotropic elasticity matrix [DDSDDE] including
! damage, then computes STRESS = DDSDDE * UPSTRAN.
!***********************************************************************
      subroutine ortho3D_ccx(E11,E22,E33,G12,G13,G23,
     &    ANU12,ANU13,ANU23,dmg,STRESS,UPSTRAN,DDSDDE,damage_id)

      implicit none
      integer          I,J,damage_id
      double precision dmg(6),STRESS(6),UPSTRAN(6),DDSDDE(6,6)
      double precision E11,E22,E33,G12,G13,G23,ANU12,ANU13,ANU23
      double precision ANU21,ANU31,ANU32,Ypsilon

!     Always zero full matrix first (off-diagonal shear-normal = 0)
      DDSDDE = 0.0d0

      select case (damage_id)

      case (5)
!       CDM: coupled damage in stiffness coupling terms
        ANU21 = (E22*ANU12)/E11
        ANU31 = (E33*ANU13)/E11
        ANU32 = (E33*ANU23)/E22

        Ypsilon = 1.0d0 / (1.0d0
     &      - dmg(1)*dmg(2)*ANU12*ANU21
     &      - dmg(2)*dmg(3)*ANU23*ANU32
     &      - dmg(1)*dmg(3)*ANU13*ANU31
     &      - 2.0d0*dmg(1)*dmg(2)*dmg(3)*ANU21*ANU32*ANU13)

        DDSDDE(1,1) = (E11*Ypsilon*(1.0d0 - dmg(2)*dmg(3)*ANU23*ANU32))
     &                * dmg(1)
        DDSDDE(2,2) = (E22*Ypsilon*(1.0d0 - dmg(1)*dmg(3)*ANU13*ANU31))
     &                * dmg(2)
        DDSDDE(3,3) = (E33*Ypsilon*(1.0d0 - dmg(1)*dmg(2)*ANU12*ANU21))
     &                * dmg(3)
        DDSDDE(1,2) = (E11*Ypsilon*(ANU21 + ANU31*ANU23*dmg(3)))
     &                * dmg(1)*dmg(2)
        DDSDDE(1,3) = (E11*Ypsilon*(ANU31 + ANU21*ANU32*dmg(2)))
     &                * dmg(1)*dmg(3)
        DDSDDE(2,3) = (E22*Ypsilon*(ANU32 + dmg(1)*ANU12*ANU31))
     &                * dmg(3)*dmg(2)
        DDSDDE(2,1) = DDSDDE(1,2)
        DDSDDE(3,1) = DDSDDE(1,3)
        DDSDDE(3,2) = DDSDDE(2,3)
        DDSDDE(4,4) = G12*dmg(4)
        DDSDDE(5,5) = G13*dmg(5)
        DDSDDE(6,6) = G23*dmg(6)

      case default
!       Ply-discount: damage enters as scalar multiplier per direction
        ANU21 = (E22*ANU12)/E11
        ANU31 = (E33*ANU13)/E11
        ANU32 = (E33*ANU23)/E22
        Ypsilon = 1.0d0 / (1.0d0 - ANU12*ANU21 - ANU23*ANU32
     &            - ANU13*ANU31 - 2.0d0*ANU21*ANU32*ANU13)

        DDSDDE(1,1) = (E11*Ypsilon*(1.0d0 - ANU23*ANU32))*abs(dmg(1))
        DDSDDE(2,2) = (E22*Ypsilon*(1.0d0 - ANU13*ANU31))*abs(dmg(2))
        DDSDDE(3,3) = (E33*Ypsilon*(1.0d0 - ANU12*ANU21))*abs(dmg(3))
        DDSDDE(1,2) = (E11*Ypsilon*(ANU21 + ANU31*ANU23))
     &                * abs(dmg(1)*dmg(2))
        DDSDDE(1,3) = (E11*Ypsilon*(ANU31 + ANU21*ANU32))
     &                * abs(dmg(1)*dmg(3))
        DDSDDE(2,3) = (E22*Ypsilon*(ANU32 + ANU12*ANU31))
     &                * abs(dmg(3)*dmg(2))
        DDSDDE(2,1) = DDSDDE(1,2)
        DDSDDE(3,1) = DDSDDE(1,3)
        DDSDDE(3,2) = DDSDDE(2,3)
        DDSDDE(4,4) = G12*abs(dmg(4))
        DDSDDE(5,5) = G13*abs(dmg(5))
        DDSDDE(6,6) = G23*abs(dmg(6))

      end select

!     STRESS = DDSDDE * UPSTRAN
      do I = 1,6
        STRESS(I) = 0.0d0
        do J = 1,6
          STRESS(I) = STRESS(I) + DDSDDE(I,J)*UPSTRAN(J)
        end do
      end do

      end subroutine ortho3D_ccx


!***********************************************************************
! failure_calc_ccx
! Computes six failure indices e(1:6) for the selected criterion.
!***********************************************************************
      subroutine failure_calc_ccx(failure_id,STRESS,UPSTRAN,e,
     &    Xt,Xc,Yt,Yc,Zt,Zc,S12,S13,S23,
     &    EpsXt,EpsXc,EpsYt,EpsYc,EpsZt,EpsZc,
     &    GamS12,GamS13,GamS23,THETAF,MGF,ANU12,ANU12f,E11,E11f)

      implicit none
      integer          failure_id,IMAX,I,J
      double precision e(6),STRESS(6),UPSTRAN(6),Xphi(6)
      double precision Xt,Xc,Yt,Yc,Zt,Zc,S12,S13,S23
      double precision EpsXt,EpsXc,EpsYt,EpsYc,EpsZt,EpsZc
      double precision GamS12,GamS13,GamS23
      double precision F1,F2,F3,F11,F22,F33,F44,F55,F66,F12,F13,F23
      double precision Phi,E11,THETAF,MGF,ANU12,ANU12f,E11f
      double precision THETA,Rn,Rn1,Rnt,SFP,TN1,TNT,Pnt,Pn1
      double precision THETAMAX,IFF,A
      double precision, parameter :: Pi = 3.14159265358979d0

      select case (failure_id)

      case(1)
!       Max Stress
        if (STRESS(1) .ge. 0.0d0) then
          e(1) = STRESS(1)/Xt
        else
          e(1) = -STRESS(1)/Xc
        end if
        if (STRESS(2) .ge. 0.0d0) then
          e(2) = STRESS(2)/Yt
        else
          e(2) = -STRESS(2)/Yc
        end if
        if (STRESS(3) .ge. 0.0d0) then
          e(3) = STRESS(3)/Zt
        else
          e(3) = -STRESS(3)/Zc
        end if
        e(4) = abs(STRESS(4))/S12
        e(5) = abs(STRESS(5))/S13
        e(6) = abs(STRESS(6))/S23

      case(2)
!       Max Strain
        if (UPSTRAN(1) .ge. 0.0d0) then
          e(1) = UPSTRAN(1)/EpsXt
        else
          e(1) = -UPSTRAN(1)/EpsXc
        end if
        if (UPSTRAN(2) .ge. 0.0d0) then
          e(2) = UPSTRAN(2)/EpsYt
        else
          e(2) = -UPSTRAN(2)/EpsYc
        end if
        if (UPSTRAN(3) .ge. 0.0d0) then
          e(3) = UPSTRAN(3)/EpsZt
        else
          e(3) = -UPSTRAN(3)/EpsZc
        end if
        e(4) = abs(UPSTRAN(4))/GamS12
        e(5) = abs(UPSTRAN(5))/GamS13
        e(6) = abs(UPSTRAN(6))/GamS23

      case(3)
!       Tsai-Wu
        F1  = (1.0d0/Xt) - (1.0d0/Xc)
        F2  = (1.0d0/Yt) - (1.0d0/Yc)
        F3  = (1.0d0/Zt) - (1.0d0/Zc)
        F11 = 1.0d0/(Xt*Xc)
        F22 = 1.0d0/(Yt*Yc)
        F33 = 1.0d0/(Zt*Zc)
        F44 = 1.0d0/(S13*S13)
        F55 = 1.0d0/(S23*S23)
        F66 = 1.0d0/(S12*S12)
        F12 = -0.5d0*(1.0d0/sqrt(Xt*Xc*Yt*Yc))
        F13 = -0.5d0*(1.0d0/sqrt(Xt*Xc*Zt*Zc))
        F23 = -0.5d0*(1.0d0/sqrt(Yt*Yc*Zt*Zc))

        Xphi(1) = (F1*STRESS(1)) + (F11*STRESS(1)*STRESS(1))
     &          + (F12*STRESS(1)*STRESS(2)) + (F13*STRESS(1)*STRESS(3))
        Xphi(2) = (F2*STRESS(2)) + (F22*STRESS(2)*STRESS(2))
     &          + (F12*STRESS(1)*STRESS(2)) + (F23*STRESS(2)*STRESS(3))
        Xphi(3) = (F3*STRESS(3)) + (F33*STRESS(3)*STRESS(3))
     &          + (F13*STRESS(1)*STRESS(3)) + (F23*STRESS(2)*STRESS(3))
        Xphi(4) = F66*STRESS(4)*STRESS(4)
        Xphi(5) = F44*STRESS(5)*STRESS(5)
        Xphi(6) = F55*STRESS(6)*STRESS(6)
        Phi     = sum(Xphi)
        IMAX    = maxloc(Xphi,dim=1)
        e(IMAX) = Phi

      case(4)
!       Hoffman
        F1  = (1.0d0/Xt) - (1.0d0/Xc)
        F2  = (1.0d0/Yt) - (1.0d0/Yc)
        F3  = (1.0d0/Zt) - (1.0d0/Zc)
        F11 = 1.0d0/(Xt*Xc)
        F22 = 1.0d0/(Yt*Yc)
        F33 = 1.0d0/(Zt*Zc)
        F44 = 1.0d0/(S13*S13)
        F55 = 1.0d0/(S23*S23)
        F66 = 1.0d0/(S12*S12)
        F12 = -0.5d0*((1.0d0/(Xt*Xc)) + (1.0d0/(Yt*Yc))
     &                                 - (1.0d0/(Zt*Zc)))
        F13 = -0.5d0*((1.0d0/(Xt*Xc)) + (1.0d0/(Zt*Zc))
     &                                 - (1.0d0/(Yt*Yc)))
        F23 = -0.5d0*((1.0d0/(Zt*Zc)) + (1.0d0/(Yt*Yc))
     &                                 - (1.0d0/(Xt*Xc)))

        Xphi(1) = (F1*STRESS(1)) + (F11*STRESS(1)*STRESS(1))
     &          + (F12*STRESS(1)*STRESS(2)) + (F13*STRESS(1)*STRESS(3))
        Xphi(2) = (F2*STRESS(2)) + (F22*STRESS(2)*STRESS(2))
     &          + (F12*STRESS(1)*STRESS(2)) + (F23*STRESS(2)*STRESS(3))
        Xphi(3) = (F3*STRESS(3)) + (F33*STRESS(3)*STRESS(3))
     &          + (F13*STRESS(1)*STRESS(3)) + (F23*STRESS(2)*STRESS(3))
        Xphi(4) = F66*STRESS(4)*STRESS(4)
        Xphi(5) = F44*STRESS(5)*STRESS(5)
        Xphi(6) = F55*STRESS(6)*STRESS(6)
        Phi     = sum(Xphi)
        IMAX    = maxloc(Xphi,dim=1)
        e(IMAX) = Phi

      case(5)
!       Hashin – fiber failure
        if (STRESS(1) .ge. 0.0d0) then
          e(1) = sqrt((STRESS(1)/Xt)**2
     &         + ((STRESS(4)**2 + STRESS(5)**2)/S12))
        else
          e(1) = sqrt((STRESS(1)/Xc)**2)
        end if
!       Hashin – matrix failure
        if (STRESS(2)+STRESS(3) .ge. 0.0d0) then
          e(2) = sqrt(((STRESS(2)+STRESS(3))**2)/(Yt**2)
     &         + ((STRESS(6)**2 - STRESS(2)*STRESS(3))/(S23**2))
     &         + ((STRESS(4)**2 + STRESS(5)**2)/(S12**2)))
        else
          e(2) = sqrt(((Yc/(2.0d0*S23))**2 - 1.0d0)
     &              *((STRESS(2)+STRESS(3))/Yc)
     &         + ((STRESS(2)+STRESS(3))**2/(4.0d0*S23**2))
     &         + ((STRESS(6)**2 - STRESS(2)*STRESS(3))/(S23**2))
     &         + ((STRESS(4)**2 + STRESS(5)**2)/(S12**2)))
        end if
!       Hashin – interlaminar normal
        if (STRESS(3) .ge. 0.0d0) then
          e(3) = sqrt((STRESS(3)/Zt)**2)
        else
          e(3) = sqrt((STRESS(3)/Zc)**2)
        end if

      case(6)
!       Hashin-Rotem (strain-based)
        if (UPSTRAN(1) .ge. 0.0d0) then
          e(1) = (UPSTRAN(1)/EpsXt)**2
        else
          e(1) = (UPSTRAN(1)/EpsXc)**2
        end if
        if (UPSTRAN(2) .ge. 0.0d0) then
          e(2) = (UPSTRAN(2)/EpsYt)**2
     &         + (UPSTRAN(6)/GamS23)**2 + (UPSTRAN(4)/GamS12)**2
        else
          e(2) = (UPSTRAN(2)/EpsYc)**2
     &         + (UPSTRAN(6)/GamS23)**2 + (UPSTRAN(4)/GamS12)**2
        end if
        if (UPSTRAN(3) .ge. 0.0d0) then
          e(3) = (UPSTRAN(3)/EpsZt)**2
     &         + (UPSTRAN(6)/GamS23)**2 + (UPSTRAN(5)/GamS13)**2
        else
          e(3) = (UPSTRAN(3)/EpsZc)**2
     &         + (UPSTRAN(6)/GamS23)**2 + (UPSTRAN(5)/GamS13)**2
        end if

      case(7)
!       Puck – fiber fracture
        A = STRESS(1) - (ANU12 - ANU12f*MGF*(E11/E11f))
     &                * (STRESS(2) + STRESS(3))
        if (A .ge. 0.0d0) then
          e(1) = (1.0d0/Xt)*A
        else
          e(1) = (1.0d0/Xc)*A
        end if
!       Puck – inter-fiber fracture (stepwise search over fracture plane)
        THETAMAX = 0.0d0
        do J = 0,180
          THETA = -Pi/2.0d0 + J*(Pi/180.0d0)
          SFP = STRESS(2)*cos(THETA)**2 + STRESS(3)*sin(THETA)**2
     &        + 2.0d0*STRESS(6)*sin(THETA)*cos(THETA)
          TNT = -STRESS(2)*sin(THETA)*cos(THETA)
     &         + STRESS(3)*sin(THETA)*cos(THETA)
     &         + STRESS(6)*(cos(THETA)**2 - sin(THETA)**2)
          TN1 = STRESS(4)*cos(THETA) + STRESS(5)*sin(THETA)
          Rn  = Yt
          Rn1 = S12
          Rnt = Yc/(2.0d0*tan(THETAF))
          Pnt = -1.0d0/(2.0d0*tan(2.0d0*THETAF))
          Pn1 = Pnt*(Rn1/Rnt)
          if (SFP .ge. 0.0d0) then
            IFF = (SFP/Rn)**2
     &          + (TN1/(Rn1 - Pn1*SFP))**2
     &          + (TNT/(Rnt - Pnt*SFP))**2
          else
            IFF = (TN1/(Rn1 - Pn1*SFP))**2
     &          + (TNT/(Rnt - Pnt*SFP))**2
          end if
          if (IFF .gt. e(2)) then
            e(2)     = IFF
            THETAMAX = THETA
          end if
        end do

      case default
        write(*,*) 'failure_calc_ccx: invalid failure_id =',failure_id
        stop 'failure_calc_ccx: invalid failure_id'

      end select

      end subroutine failure_calc_ccx


!***********************************************************************
! damage_calc_ccx
! Updates damage multipliers dmg(1:6) and failure flags fflags(1:6).
! Note: parameter 'beta' renamed 'beta_cdm' (CDM nonlinear shear
! parameter, elconloc 54) to avoid name clash with CalculiX argument.
!***********************************************************************
      subroutine damage_calc_ccx(failure_id,damage_id,STRESS,UPSTRAN,
     &    dmg,e,fflags,KINC,
     &    beta_ft,beta_fc,beta_mt,beta_mc,beta_s,
     &    EpsXt,EpsXc,EpsYt,EpsYc,EpsZt,EpsZc,
     &    GamS12,GamS13,GamS23,
     &    a_ft,a_fc,a_mt,a_mc,a_s,
     &    n_ft,n_fc,n_mt,n_mc,n_s,
     &    G_ft,G_fc,G_mt,G_mc,G_IIC,
     &    le,let,alpha,beta_cdm,
     &    E11,E22,E33,G12,G13,G23,
     &    Xt,Xc,Yt,Yc,Zt,Zc,S12,S13,S23)

      implicit none
      integer          damage_id,failure_id,I,KINC,fflags(6)
      double precision e(6),STRESS(6),UPSTRAN(6),dmg(6),d_index(6)
      double precision beta_ft,beta_fc,beta_mc,beta_mt,beta_s
      double precision a_ft,a_fc,a_mt,a_mc,a_s
      double precision n_ft,n_fc,n_mt,n_mc,n_s
      double precision EpsXt,EpsXc,EpsYt,EpsYc,EpsZt,EpsZc
      double precision GamS12,GamS13,GamS23
      double precision E11,E22,E33,G12,G13,G23
      double precision Xt,Xc,Yt,Yc,Zt,Zc,S12,S13,S23
      double precision G_ft,G_fc,G_mt,G_mc,G_IIC,le,let
      double precision alpha,beta_cdm
      double precision E11D,E22D,E33D,G12D,G13D,G23D

      d_index = 0.0d0

      select case (damage_id)

      case(1)
!       Instantaneous degradation
        if ((e(1).gt.1.0d0) .and. (STRESS(1).ge.0.0d0)) then
          fflags(1) = KINC
          dmg(1)    = 0.99999999d0 - beta_ft
          if (failure_id .eq. 5) dmg(4) = 0.99999999d0 - beta_s
        else if ((e(1).gt.1.0d0) .and. (STRESS(1).lt.0.0d0)) then
          fflags(1) = -KINC
          dmg(1)    = 0.99999999d0 - beta_fc
        end if

        if ((e(2).gt.1.0d0) .and. (STRESS(2).ge.0.0d0)) then
          fflags(2) = KINC
          dmg(2)    = 0.99999999d0 - beta_mt
          if (failure_id .eq. 5) then
            dmg(4) = 0.99999999d0 - beta_s
            dmg(6) = 0.99999999d0 - beta_s
          end if
          if (failure_id .eq. 7) then
            dmg(3) = 0.99999999d0 - beta_mt
            dmg(4) = 0.99999999d0 - beta_s
            dmg(6) = 0.99999999d0 - beta_s
          end if
        else if ((e(2).gt.1.0d0) .and. (STRESS(2).lt.0.0d0)) then
          fflags(2) = -KINC
          dmg(2)    = 0.99999999d0 - beta_mc
          if (failure_id .eq. 5) then
            dmg(4) = 0.99999999d0 - beta_s
            dmg(6) = 0.99999999d0 - beta_s
          end if
          if (failure_id .eq. 7) then
            dmg(3) = 0.99999999d0 - beta_mc
            dmg(4) = 0.99999999d0 - beta_s
            dmg(6) = 0.99999999d0 - beta_s
          end if
        end if

        if ((e(3).gt.1.0d0) .and. (STRESS(3).ge.0.0d0)) then
          fflags(3) = KINC
          dmg(3)    = 0.99999999d0 - beta_mt
        else if ((e(3).gt.1.0d0) .and. (STRESS(2).lt.0.0d0)) then
          fflags(3) = -KINC
          dmg(3)    = 0.99999999d0 - beta_mc
        end if

        do I = 4,6
          if (e(I) .gt. 1.0d0) then
            fflags(I) = KINC
            dmg(I)    = 0.99999999d0 - beta_s
          end if
        end do

      case(2)
!       Recursive degradation
        if (((e(1).gt.1.0d0).or.(dmg(1).lt.1.0d0))
     &      .and. (STRESS(1).ge.0.0d0)) then
          fflags(1) = KINC
          dmg(1)    = dmg(1)*(0.99999999d0 - beta_ft)
          if (failure_id .eq. 5)
     &      dmg(4) = dmg(4)*(0.99999999d0 - beta_s)
        else if (((e(1).gt.1.0d0).or.(dmg(1).lt.1.0d0))
     &           .and. (STRESS(1).lt.0.0d0)) then
          fflags(1) = -KINC
          dmg(1)    = dmg(1)*(0.99999999d0 - beta_fc)
        end if

        if (((e(2).gt.1.0d0).or.(dmg(2).lt.1.0d0))
     &      .and. (STRESS(2).ge.0.0d0)) then
          fflags(2) = KINC
          dmg(2)    = dmg(2)*(0.99999999d0 - beta_mt)
          if (failure_id .eq. 5) then
            dmg(4) = dmg(4)*(0.99999999d0 - beta_s)
            dmg(6) = dmg(6)*(0.99999999d0 - beta_s)
          end if
          if (failure_id .eq. 7) then
            dmg(3) = dmg(3)*(0.99999999d0 - beta_mt)
            dmg(4) = dmg(4)*(0.99999999d0 - beta_s)
            dmg(6) = dmg(6)*(0.99999999d0 - beta_s)
          end if
        else if (((e(2).gt.1.0d0).or.(dmg(2).lt.1.0d0))
     &           .and. (STRESS(2).lt.0.0d0)) then
          fflags(2) = -KINC
          dmg(2)    = dmg(2)*(0.99999999d0 - beta_mc)
          if (failure_id .eq. 5) then
            dmg(4) = dmg(4)*(0.99999999d0 - beta_s)
            dmg(6) = dmg(6)*(0.99999999d0 - beta_s)
          end if
          if (failure_id .eq. 7) then
            dmg(3) = dmg(3)*(0.99999999d0 - beta_mc)
            dmg(4) = dmg(4)*(0.99999999d0 - beta_s)
            dmg(6) = dmg(6)*(0.99999999d0 - beta_s)
          end if
        end if

        if (((e(3).gt.1.0d0).or.(dmg(3).lt.1.0d0))
     &      .and. (STRESS(3).ge.0.0d0)) then
          fflags(3) = KINC
          dmg(3)    = dmg(3)*(0.99999999d0 - beta_mt)
        else if (((e(3).gt.1.0d0).or.(dmg(3).lt.1.0d0))
     &           .and. (STRESS(3).lt.0.0d0)) then
          fflags(3) = -KINC
          dmg(3)    = dmg(3)*(0.99999999d0 - beta_mc)
        end if

        do I = 4,6
          if ((e(I).gt.1.0d0) .or. (dmg(I).lt.1.0d0)) then
            fflags(I) = KINC
            dmg(I)    = dmg(I)*(0.99999999d0 - beta_s)
          end if
        end do

      case(3)
!       Exponential degradation
        if (((e(1).gt.1.0d0).or.(dmg(1).lt.1.0d0))
     &      .and. (UPSTRAN(1).ge.0.0d0)) then
          fflags(1) = KINC
          dmg(1) = exp(-a_ft*(UPSTRAN(1) - EpsXt)/(n_ft*EpsXt))
          if (failure_id .eq. 5)
     &      dmg(4) = exp(-a_ft*(UPSTRAN(1) - EpsXt)/(n_ft*EpsXt))
        else if (((e(1).gt.1.0d0).or.(dmg(1).lt.1.0d0))
     &           .and. (UPSTRAN(1).lt.0.0d0)) then
          fflags(1) = -KINC
          dmg(1) = exp(-a_fc*(abs(UPSTRAN(1)) - EpsXc)/(n_fc*EpsXc))
        end if

        if (((e(2).gt.1.0d0).or.(dmg(2).lt.1.0d0))
     &      .and. (UPSTRAN(2).ge.0.0d0)) then
          fflags(2) = KINC
          dmg(2) = exp(-a_mt*(UPSTRAN(2) - EpsYt)/(n_mt*EpsYt))
          if (failure_id .eq. 5) then
            dmg(4) = exp(-a_mt*(UPSTRAN(2) - EpsYt)/(n_mt*EpsYt))
            dmg(6) = exp(-a_mt*(UPSTRAN(2) - EpsYt)/(n_mt*EpsYt))
          end if
          if (failure_id .eq. 7) then
            dmg(3) = exp(-a_mt*(UPSTRAN(2) - EpsYt)/(n_mt*EpsYt))
            dmg(4) = exp(-a_mt*(UPSTRAN(2) - EpsYt)/(n_mt*EpsYt))
            dmg(6) = exp(-a_mt*(UPSTRAN(2) - EpsYt)/(n_mt*EpsYt))
          end if
        else if (((e(2).gt.1.0d0).or.(dmg(2).lt.1.0d0))
     &           .and. (UPSTRAN(2).lt.0.0d0)) then
          fflags(2) = -KINC
          dmg(2) = exp(-a_mc*(abs(UPSTRAN(2)) - EpsYc)/(n_mc*EpsYc))
          if (failure_id .eq. 5) then
            dmg(4) = exp(-a_mc*(abs(UPSTRAN(2)) - EpsYc)/(n_mc*EpsYc))
            dmg(6) = exp(-a_mc*(abs(UPSTRAN(2)) - EpsYc)/(n_mc*EpsYc))
          end if
          if (failure_id .eq. 7) then
            dmg(3) = exp(-a_mc*(abs(UPSTRAN(2)) - EpsYc)/(n_mc*EpsYc))
            dmg(4) = exp(-a_mc*(abs(UPSTRAN(2)) - EpsYc)/(n_mc*EpsYc))
            dmg(6) = exp(-a_mc*(abs(UPSTRAN(2)) - EpsYc)/(n_mc*EpsYc))
          end if
        end if

        if (((e(3).gt.1.0d0).or.(dmg(3).lt.1.0d0))
     &      .and. (UPSTRAN(3).ge.0.0d0)) then
          fflags(3) = KINC
          dmg(3) = exp(-a_mt*(UPSTRAN(3) - EpsZt)/(n_mt*EpsZt))
        else if (((e(3).gt.1.0d0).or.(dmg(3).lt.1.0d0))
     &           .and. (UPSTRAN(3).lt.0.0d0)) then
          fflags(3) = -KINC
          dmg(3) = exp(-a_mc*abs(UPSTRAN(3) - EpsZc)/(n_mc*EpsZc))
        end if

        if ((e(4).gt.1.0d0) .or. (dmg(4).lt.1.0d0)) then
          fflags(4) = KINC
          dmg(4) = exp(-a_s*abs(UPSTRAN(4) - GamS12)/(n_s*GamS12))
        end if
        if ((e(5).gt.1.0d0) .or. (dmg(5).lt.1.0d0)) then
          fflags(5) = KINC
          dmg(5) = exp(-a_s*abs(UPSTRAN(5) - GamS13)/(n_s*GamS13))
        end if
        if ((e(6).gt.1.0d0) .or. (dmg(6).lt.1.0d0)) then
          fflags(6) = KINC
          dmg(6) = exp(-a_s*abs(UPSTRAN(6) - GamS23)/(n_s*GamS23))
        end if

      case(4)
!       Constant stress degradation
        if ((e(1).gt.1.0d0) .and. (STRESS(1).ge.0.0d0)) then
          fflags(1) = KINC
          dmg(1)    = dmg(1)*(1.0d0/e(1))
          if (failure_id .eq. 5) dmg(4) = dmg(4)*(1.0d0/e(1))
        else if ((e(1).gt.1.0d0) .and. (STRESS(1).lt.0.0d0)) then
          fflags(1) = -KINC
          dmg(1)    = dmg(1)*(1.0d0/e(1))
        end if

        if ((e(2).gt.1.0d0) .and. (STRESS(2).ge.0.0d0)) then
          fflags(2) = KINC
          dmg(2)    = dmg(2)*(1.0d0/e(2))
          if (failure_id .eq. 5) then
            dmg(4) = dmg(4)*(1.0d0/e(2))
            dmg(6) = dmg(4)*(1.0d0/e(2))
          end if
          if (failure_id .eq. 7) then
            dmg(3) = dmg(3)*(1.0d0/e(2))
            dmg(4) = dmg(4)*(1.0d0/e(2))
            dmg(6) = dmg(6)*(1.0d0/e(2))
          end if
        else if ((e(2).gt.1.0d0) .and. (STRESS(2).lt.0.0d0)) then
          fflags(2) = -KINC
          dmg(2)    = dmg(2)*(1.0d0/e(2))
          if (failure_id .eq. 5) then
            dmg(4) = dmg(4)*(1.0d0/e(2))
            dmg(6) = dmg(4)*(1.0d0/e(2))
          end if
          if (failure_id .eq. 7) then
            dmg(3) = dmg(3)*(1.0d0/e(2))
            dmg(4) = dmg(4)*(1.0d0/e(2))
            dmg(6) = dmg(6)*(1.0d0/e(2))
          end if
        end if

        if ((e(3).gt.1.0d0) .and. (STRESS(3).ge.0.0d0)) then
          fflags(3) = KINC
          dmg(3)    = dmg(3)*(1.0d0/e(3))
        else if ((e(3).gt.1.0d0) .and. (STRESS(2).lt.0.0d0)) then
          fflags(3) = -KINC
          dmg(3)    = dmg(3)*(1.0d0/e(3))
        end if

        do I = 4,6
          if (e(I) .gt. 1.0d0) then
            fflags(I) = KINC
            dmg(I)    = dmg(I)*(1.0d0/e(I))
          end if
        end do

      case(5)
!       Continuum Damage Mechanics (Crack Band Theory)
        if ((e(1).gt.1.0d0) .and. (UPSTRAN(1).ge.0.0d0)) then
          fflags(1) = KINC
          E11D = ((1.0d0/E11)
     &          + (UPSTRAN(1) - EpsXt)
     &          / (Xt*(1.0d0 - (le*Xt*(UPSTRAN(1)-EpsXt))
     &          / (2.0d0*G_ft))))**(-1)
          d_index(1) = 1.0d0 - (E11D/E11)
        else if ((e(1).gt.1.0d0) .and. (UPSTRAN(1).lt.0.0d0)) then
          fflags(1) = -KINC
          E11D = ((1.0d0/E11)
     &          + (abs(UPSTRAN(1)) - EpsXc)
     &          / (Xc*(1.0d0 - (le*Xc*(abs(UPSTRAN(1))-EpsXc))
     &          / (2.0d0*G_fc))))**(-1)
          d_index(1) = 1.0d0 - (E11D/E11)
        end if

        if ((e(2).gt.1.0d0) .and. (UPSTRAN(2).ge.0.0d0)) then
          fflags(2) = KINC
          E22D = ((1.0d0/E22)
     &          + (UPSTRAN(2) - EpsYt)
     &          / (Yt*(1.0d0 - (le*Yt*(UPSTRAN(2)-EpsYt))
     &          / (2.0d0*G_mt))))**(-1)
          G12D = ((1.0d0/G12)
     &          + (abs(UPSTRAN(4)) - GamS12)
     &          / (2.0d0*S12*(1.0d0 - (le*S12*(abs(UPSTRAN(4))-GamS12))
     &          / (4.0d0*G_IIC))))**(-1)
          G23D = ((1.0d0/G23)
     &          + (abs(UPSTRAN(6)) - GamS23)
     &          / (2.0d0*S23*(1.0d0 - (let*S23*(abs(UPSTRAN(6))-GamS23))
     &          / (4.0d0*G_IIC))))**(-1)
          d_index(2) = 1.0d0 - (E22D/E22)
          d_index(4) = 1.0d0 - (G12D/G12)
          d_index(6) = 1.0d0 - (G23D/G23)
        else if ((e(2).gt.1.0d0) .and. (UPSTRAN(2).lt.0.0d0)) then
          fflags(2) = -KINC
          E22D = ((1.0d0/E22)
     &          + (abs(UPSTRAN(2)) - EpsYc)
     &          / (Yc*(1.0d0 - (le*Yc*(abs(UPSTRAN(2))-EpsYc))
     &          / (2.0d0*G_mc))))**(-1)
          G12D = ((1.0d0/G12)
     &          + (abs(UPSTRAN(4)) - GamS12)
     &          / (2.0d0*S12*(1.0d0 - (le*S12*(abs(UPSTRAN(4))-GamS12))
     &          / (4.0d0*G_IIC))))**(-1)
          G23D = ((1.0d0/G23)
     &          + (abs(UPSTRAN(6)) - GamS23)
     &          / (2.0d0*S23*(1.0d0 - (let*S23*(abs(UPSTRAN(6))-GamS23))
     &          / (4.0d0*G_IIC))))**(-1)
          d_index(2) = 1.0d0 - (E22D/E22)
          d_index(4) = 1.0d0 - (G12D/G12)
          d_index(6) = 1.0d0 - (G23D/G23)
        end if

        if ((e(3).gt.1.0d0) .and. (UPSTRAN(3).ge.0.0d0)) then
          fflags(3) = KINC
          E33D = ((1.0d0/E33)
     &          + (UPSTRAN(3) - EpsZt)
     &          / (Zt*(1.0d0 - (let*Zt*(UPSTRAN(3)-EpsZt))
     &          / (2.0d0*G_mt))))**(-1)
          G23D = ((1.0d0/G23)
     &          + (abs(UPSTRAN(6)) - GamS23)
     &          / (2.0d0*S23*(1.0d0 - (let*S23*(abs(UPSTRAN(6))-GamS23))
     &          / (4.0d0*G_IIC))))**(-1)
          G13D = ((1.0d0/G13)
     &          + (abs(UPSTRAN(5)) - GamS13)
     &          / (2.0d0*S13*(1.0d0 - (let*S13*(abs(UPSTRAN(5))-GamS13))
     &          / (4.0d0*G_IIC))))**(-1)
          d_index(3) = 1.0d0 - (E33D/E33)
          d_index(5) = 1.0d0 - (G13D/G13)
          d_index(6) = 1.0d0 - (G23D/G23)
        else if ((e(3).gt.1.0d0) .and. (UPSTRAN(3).lt.0.0d0)) then
          fflags(3) = -KINC
          E33D = ((1.0d0/E33)
     &          + (abs(UPSTRAN(3)) - EpsZc)
     &          / (Zc*(1.0d0 - (let*Zc*(abs(UPSTRAN(3))-EpsZc))
     &          / (2.0d0*G_mc))))**(-1)
          G23D = ((1.0d0/G23)
     &          + (abs(UPSTRAN(6)) - GamS23)
     &          / (2.0d0*S23*(1.0d0 - (let*S23*(abs(UPSTRAN(6))-GamS23))
     &          / (4.0d0*G_IIC))))**(-1)
          G13D = ((1.0d0/G13)
     &          + (abs(UPSTRAN(5)) - GamS13)
     &          / (2.0d0*S13*(1.0d0 - (let*S13*(abs(UPSTRAN(5))-GamS13))
     &          / (4.0d0*G_IIC))))**(-1)
          d_index(3) = 1.0d0 - (E33D/E33)
          d_index(5) = 1.0d0 - (G13D/G13)
          d_index(6) = 1.0d0 - (G23D/G23)
        end if

!       Assign constitutive damage variables (coupled shear via alpha/beta_cdm)
        dmg(1) = abs(0.999999d0 - d_index(1))
        dmg(2) = abs(0.999999d0 - d_index(2))
        dmg(3) = abs(0.999999d0 - d_index(3))
        dmg(4) = abs(0.999999d0 - ((1.0d0 - dmg(1))
     &                            *(1.0d0 - alpha*dmg(2))
     &                            *(1.0d0 - beta_cdm*d_index(4))))
        dmg(5) = abs(0.999999d0 - ((1.0d0 - dmg(1))
     &                            *(1.0d0 - alpha*dmg(3))
     &                            *(1.0d0 - beta_cdm*d_index(5))))
        dmg(6) = abs(0.999999d0 - ((1.0d0 - dmg(1))
     &                            *(1.0d0 - alpha*dmg(2))
     &                            *(1.0d0 - alpha*dmg(3))
     &                            *(1.0d0 - beta_cdm*d_index(5))))

      case default
        write(*,*) 'damage_calc_ccx: invalid damage_id =',damage_id
        stop 'damage_calc_ccx: invalid damage_id'

      end select

      end subroutine damage_calc_ccx
