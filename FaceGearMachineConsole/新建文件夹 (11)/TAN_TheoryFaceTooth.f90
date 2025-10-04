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
    
    type::FaceGearPair_Tan
        real::i21
        real::i1w
        real::i2w
        real::iw1
        real::iw2
        real::iwg2!第六步加工时虚拟齿轮与蜗杆传动比
        type(Inv_Tan)::StandardInv
        type(FaceGear_Tan)::ThoeryFaceGear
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
    end type FaceGearPair_Tan

contains
    !删除齿轮空间
    subroutine DeleteTheorySurfSpace_Tan(FaceSurfName)    
    implicit none
    type(FaceGearPair_Tan)::FaceSurfName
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
    type(FaceGearPair_Tan)::OutFaceGear
    
    ! 使用各组件的DefinePara方法，传递所有必要参数
    call OutFaceGear%StandardInv%DefinePara(InSideNotation,Inalphan,InMn,InZ1,InHaX,InHfX,InBB)
    call OutFaceGear%ThoeryFaceGear%DefinePara(InSideNotation,Inalphan,InMn,InZ2,Inbeta,InBB)
    call OutFaceGear%Worm%DefinePara(InWormN)
    
    return
    end subroutine
    
    subroutine DefineFaceRollerPara_Tan(InDg,InAlphan,InSg,InHg,InTg,OutFaceGear)
    implicit none
    real::InDg,InAlphan,InSg,InHg,InTg
    type(FaceGearPair_Tan)::OutFaceGear
    
    ! 使用FaceRoller的DefinePara方法
    call OutFaceGear%Roller%DefinePara(InDg,InAlphan,InSg,InHg,InTg)
    call OutFaceGear%Roller%CalcPara(OutFaceGear%StandardInv)
        
    return
    end subroutine
    
    subroutine DefineFaceWormPara_Tan(InDaWorm,InSpiralNotation,OutFaceGear)
    implicit none
    real::InDaWorm
    integer::InSpiralNotation
    type(FaceGearPair_Tan)::OutFaceGear
    
    ! 使用FaceWorm的DefineGeometryPara方法设置几何参数
    call OutFaceGear%Worm%DefineGeometryPara(InDaWorm,InSpiralNotation)
    call OutFaceGear%Worm%CalcPara(OutFaceGear%StandardInv,OutFaceGear%i1w)
    return
    end subroutine DefineFaceWormPara_Tan
    
    subroutine CalTheoryFaceToothParaWithoutPara_Tan(OutFaceGear)
    use TAN_TheoryInvGear
    implicit none
    type(FaceGearPair_Tan)::OutFaceGear
    ! 计算传动比
    OutFaceGear%i21 = OutFaceGear%StandardInv%z1/ OutFaceGear%ThoeryFaceGear%ZZ
    OutFaceGear%i1w = OutFaceGear%Worm%N/OutFaceGear%StandardInv%z1
    OutFaceGear%i2w = OutFaceGear%Worm%N/OutFaceGear%ThoeryFaceGear%ZZ
    OutFaceGear%iwg2=1/OutFaceGear%i1w*OutFaceGear%Worm%SpiralNotation
    ! 调用各组件的计算方法
    call OutFaceGear%StandardInv%CalcPara(OutFaceGear%ThoeryFaceGear%ZZ)
    call OutFaceGear%ThoeryFaceGear%CalcPara(OutFaceGear%StandardInv%z1,OutFaceGear%StandardInv%InitialAngle,OutFaceGear%i21)
    ! 设置其他参数
    OutFaceGear%CutPara%ToothHeightAxisOffset=OutFaceGear%StandardInv%rm1
    OutFaceGear%ThoeryModifyInvGear%NormalPlus=-SIGN(1d0,OutFaceGear%StandardInv%alphan)
    ! 初始化CutPara
    call OutFaceGear%CutPara%init(OutFaceGear%StandardInv%rm1)
    OutFaceGear%CutPara%itg=OutFaceGear%StandardInv%rm1    
    ! 计算辅助项
    OutFaceGear%cos_a =cos( OutFaceGear%StandardInv%alphan)
    OutFaceGear%sin_a = sin(OutFaceGear%StandardInv%alphan)
    OutFaceGear%cos2_a = OutFaceGear%cos_a**2
    OutFaceGear%sin2_a = OutFaceGear%sin_a**2
    OutFaceGear%cos_sin_a = OutFaceGear%cos_a * OutFaceGear%sin_a      
    return
    end subroutine
    
    subroutine CalTheoryFaceToothPara_Tan(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,InWormN,OutFaceGear)    
    implicit none
    integer::InSideNotation!
    real::Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,InWormN
    type(FaceGearPair_Tan)::OutFaceGear
    call DefineFaceTheoryToothPara_Tan(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,InWormN,OutFaceGear)
    call CalTheoryFaceToothParaWithoutPara_Tan(OutFaceGear)    
    return
    end subroutine

end module