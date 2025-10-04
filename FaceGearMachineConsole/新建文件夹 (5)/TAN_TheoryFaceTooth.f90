module TAN_TheoryFaceTooth
    use iso_c_binding, only: c_ptr, c_f_pointer,c_loc
    use vector_array_module
    use TAN_BasicCoef
    use TAN_CubicSurf
    use TAN_CubicSpline
    use TAN_TheoryInvGear
    use TAN_FaceCutPara
    use TAN_FaceRoller
    use TAN_FaceWorm
    use TAN_TheoryFaceGearSurf
    use TAN_TheoryModifyInv
    implicit none
    
    type::FaceGear_Tan
        real::beta=-90*Degree
        real::alphan=25*Degree
        real::mmn=4
        real::BB=25
        real::WormN=1
        real::TransDistance
        real::i21
        real::i1w
        real::i2w
        real::iw1
        real::iw2
        real::iwg2!第六步加工时虚拟齿轮与蜗杆传动比
        real::delta1!面齿轮节锥角
        !real::rb
        real::WormXOffset=0
        type(Inv_Tan)::StandardInv
        type(TheoryFaceGearSurf_Tan)::ThoeryFaceGear
        type(TheoryModifyInv_Tan)::ThoeryModifyInvGear
        type(FaceCutPara_Tan)::CutPara
        type(FaceRoller_Tan)::Roller
        type(FaceWorm_Tan)::Worm
        !辅助计算项
        real::cos_a
        real::sin_a
        real::cos2_a
        real::sin2_a
        real::cos_sin_a
        integer::CreatMethod=0
    contains 
    !procedure M1SwForMachinePlusCoor
    end type FaceGear_Tan

contains
    !删除齿轮空间
    subroutine DeleteTheorySurfSpace_Tan(FaceSurfName)    
    implicit none
    type(FaceGear_Tan)::FaceSurfName
    call DeleteTheoryFaceGearSurfSpace_Tan(FaceSurfName%ThoeryFaceGear)    
    call DeleteTheoryModifyInvGearSpace_Tan(FaceSurfName%ThoeryModifyInvGear)   
    call DeleteWormSpace_Tan(FaceSurfName%Worm) 
    FaceSurfName%CreatMethod=0
    return
    end subroutine
    
    subroutine DefineFaceTheoryToothPara_Tan(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHaX,InHfX,InWormN,OutFaceGear)
    implicit none
    integer::InSideNotation
    real::Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHaX,InHfX,InWormN
    type(FaceGear_Tan)::OutFaceGear
    OutFaceGear%StandardInv%SideNotation=InSideNotation
    OutFaceGear%beta=Inbeta
    OutFaceGear%alphan=Inalphan
    OutFaceGear%mmn=InMn
    OutFaceGear%StandardInv%z1=InZ1
    OutFaceGear%ThoeryFaceGear%ZZ=InZ2
    OutFaceGear%BB=InBB
    OutFaceGear%StandardInv%haX=InHaX
    OutFaceGear%StandardInv%hfX=InHfX
    OutFaceGear%WormN=InWormN    
    return
    end subroutine
    
    subroutine DefineFaceRollerPara_Tan(InDg,InAlphan,InSg,InHg,InTg,OutFaceGear)
    implicit none
    real::InDg,InAlphan,InSg,InHg,InTg
    type(FaceGear_Tan)::OutFaceGear
    OutFaceGear%Roller%Dg=InDg    
    OutFaceGear%Roller%alphan=InAlphan
    OutFaceGear%Roller%Sg=InSg
    OutFaceGear%Roller%Hg=InHg
    OutFaceGear%Roller%Tg=InTg
    OutFaceGear%Roller%CorrectAngle=OutFaceGear%StandardInv%SideNotation*(abs(OutFaceGear%alphan)-abs(OutFaceGear%Roller%alphan))
    OutFaceGear%Roller%rca=OutFaceGear%Roller%Dg/2-OutFaceGear%Roller%Hg
    OutFaceGear%Roller%rcm=FGetRcm_Tan(OutFaceGear%Roller%rca, OutFaceGear%StandardInv%hf1, OutFaceGear%Roller%alphan, OutFaceGear%Roller%CorrectAngle)    
    return
    end subroutine
    
    subroutine DefineFaceWormPara_Tan(InDaWorm,InSpiralNotation,OutFaceGear)
    implicit none
    real::InDaWorm
    integer::InSpiralNotation
    type(FaceGear_Tan)::OutFaceGear
    
    OutFaceGear%Worm%Da=InDaWorm
    OutFaceGear%Worm%SpiralNotation=InSpiralNotation
    OutFaceGear%Worm%Dm=OutFaceGear%Worm%Da-2*OutFaceGear%StandardInv%ha1
    OutFaceGear%Worm%Rm=OutFaceGear%Worm%Dm/2
    OutFaceGear%Worm%XOffset=OutFaceGear%StandardInv%rm1-OutFaceGear%Worm%Rm
    OutFaceGear%Worm%LeadAngle=-OutFaceGear%Worm%SpiralNotation*atan(OutFaceGear%StandardInv%rm1/(OutFaceGear%Worm%Rm)*OutFaceGear%i1w)
    return
    end subroutine DefineFaceWormPara_Tan
    
    subroutine CalTheoryFaceToothParaWithoutPara_Tan(OutFaceGear)
    use TAN_TheoryInvGear
    implicit none
    type(FaceGear_Tan)::OutFaceGear
    OutFaceGear%i21 = OutFaceGear%StandardInv%z1/ OutFaceGear%ThoeryFaceGear%ZZ
    OutFaceGear%i1w = OutFaceGear%WormN/OutFaceGear%StandardInv%z1
    OutFaceGear%i2w = OutFaceGear%WormN/OutFaceGear%ThoeryFaceGear%ZZ
    OutFaceGear%delta1=ATAN(OutFaceGear%StandardInv%z1/OutFaceGear%ThoeryFaceGear%ZZ)!面齿轮节锥角,目前只适用于90度的情况
    OutFaceGear%ThoeryFaceGear%delta=ATAN(OutFaceGear%ThoeryFaceGear%ZZ/OutFaceGear%StandardInv%z1)
    OutFaceGear%StandardInv%ha1=OutFaceGear%StandardInv%haX*OutFaceGear%mmn
    OutFaceGear%StandardInv%hf1=OutFaceGear%StandardInv%hfX*OutFaceGear%mmn
    OutFaceGear%StandardInv%dm1=OutFaceGear%StandardInv%z1 * OutFaceGear%mmn
    OutFaceGear%StandardInv%da1=OutFaceGear%StandardInv%dm1+2*OutFaceGear%StandardInv%ha1
    OutFaceGear%StandardInv%df1=OutFaceGear%StandardInv%dm1-2*OutFaceGear%StandardInv%hf1
    OutFaceGear%StandardInv%rm1=OutFaceGear%StandardInv%dm1/2
    OutFaceGear%StandardInv%ra1=OutFaceGear%StandardInv%da1/2
    OutFaceGear%StandardInv%rf1=OutFaceGear%StandardInv%df1/2
    !OutFaceGear%rb=
    OutFaceGear%StandardInv%rb=OutFaceGear%StandardInv%dm1/2*COS(OutFaceGear%alphan) 
    OutFaceGear%ThoeryFaceGear%FaceGearRMean=OutFaceGear%ThoeryFaceGear%ZZ*OutFaceGear%mmn/2
    OutFaceGear%ThoeryFaceGear%FaceGearRMin=OutFaceGear%ThoeryFaceGear%FaceGearRMean-OutFaceGear%BB/2
    OutFaceGear%ThoeryFaceGear%FaceGearRMax=OutFaceGear%ThoeryFaceGear%FaceGearRMean+OutFaceGear%BB/2
    OutFaceGear%StandardInv%tInDf1=GetInvParaByRadius_Tan(OutFaceGear%StandardInv%rf1, OutFaceGear%StandardInv%SideNotation*0.1, OutFaceGear%StandardInv%rb)
    OutFaceGear%StandardInv%tInDm1=GetInvParaByRadius_Tan(OutFaceGear%StandardInv%rm1, OutFaceGear%StandardInv%SideNotation*0.1, OutFaceGear%StandardInv%rb)
    OutFaceGear%StandardInv%tInDa1=GetInvParaByRadius_Tan(OutFaceGear%StandardInv%ra1, OutFaceGear%StandardInv%SideNotation*0.1, OutFaceGear%StandardInv%rb)
    OutFaceGear%StandardInv%InitialAngle=IniRotFor_Tan(OutFaceGear%StandardInv%rm1,OutFaceGear%StandardInv%rb,OutFaceGear%StandardInv%SideNotation) 
    OutFaceGear%ThoeryFaceGear%InitialAngle=OutFaceGear%StandardInv%InitialAngle*OutFaceGear%i21
    OutFaceGear%CutPara%ToothHeightAxisOffset=OutFaceGear%StandardInv%rm1
    OutFaceGear%iwg2=1/OutFaceGear%i1w*OutFaceGear%Worm%SpiralNotation
    OutFaceGear%StandardInv%SemiToothThickness=pi*OutFaceGear%StandardInv%rm1/OutFaceGear%StandardInv%z1
    OutFaceGear%ThoeryModifyInvGear%NormalPlus=-SIGN(1d0,OutFaceGear%alphan)
    !这里是否要考虑正负？
    call OutFaceGear%CutPara%init(OutFaceGear%StandardInv%rm1)
    OutFaceGear%CutPara%itg=OutFaceGear%StandardInv%rm1
    OutFaceGear%cos_a =cos( OutFaceGear%alphan)
    OutFaceGear%sin_a = sin(OutFaceGear%alphan)
    OutFaceGear%cos2_a = OutFaceGear%cos_a**2
    OutFaceGear%sin2_a = OutFaceGear%sin_a**2
    OutFaceGear%cos_sin_a = OutFaceGear%cos_a * OutFaceGear%sin_a  
    return
    end subroutine
    
    subroutine CalTheoryFaceToothPara_Tan(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,InWormN,OutFaceGear)    
    implicit none
    integer::InSideNotation!
    real::Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,InWormN
    type(FaceGear_Tan)::OutFaceGear
    call DefineFaceTheoryToothPara_Tan(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,InWormN,OutFaceGear)
    call CalTheoryFaceToothParaWithoutPara_Tan(OutFaceGear)    
    return
    end subroutine

end module