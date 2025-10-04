module TAN_FaceGearPair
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
    implicit none
    
    type::FaceGearPair_Tan
        real::i21
        real::i1w
        real::i2w
        real::iw1
        real::iw2
        real::iwg2!第六步加工时虚拟齿轮与蜗杆传动比
        type(InvGear_Tan)::ThoeryInvGear  ! 新的合并类替换原有的StandardInv和ThoeryModifyInvGear
        type(FaceGear_Tan)::ThoeryFaceGear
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
    call FaceSurfName%ThoeryInvGear%DeleteSpace()  ! 使用新的合并类的删除方法
    call DeleteWormSpace_Tan(FaceSurfName%Worm) 
    FaceSurfName%CreatMethod=0
    return
    end subroutine
    
    subroutine DefineFaceTheoryToothPara_Tan(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHaX,InHfX,InWormN,OutFaceGear)
    implicit none
    integer::InSideNotation
    real::Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHaX,InHfX,InWormN
    type(FaceGearPair_Tan)::OutFaceGear
    
    ! 使用新的合并类的DefinePara方法
    call OutFaceGear%ThoeryInvGear%DefinePara(InSideNotation,Inalphan,InMn,InZ1,InHaX,InHfX,InBB)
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
    call OutFaceGear%Roller%CalcPara(OutFaceGear%ThoeryInvGear)  ! 更新为使用新的合并类
        
    return
    end subroutine
    
    subroutine DefineFaceWormPara_Tan(InDaWorm,InSpiralNotation,OutFaceGear)
    implicit none
    real::InDaWorm
    integer::InSpiralNotation
    type(FaceGearPair_Tan)::OutFaceGear
    
    ! 使用FaceWorm的DefineGeometryPara方法设置几何参数
    call OutFaceGear%Worm%DefineGeometryPara(InDaWorm,InSpiralNotation)
    call OutFaceGear%Worm%CalcPara(OutFaceGear%ThoeryInvGear,OutFaceGear%i1w)  ! 更新为使用新的合并类
    return
    end subroutine DefineFaceWormPara_Tan
    
    subroutine CalTheoryFaceToothParaWithoutPara_Tan(OutFaceGear)
    use TAN_TheoryInvGear
    implicit none
    type(FaceGearPair_Tan)::OutFaceGear
    ! 计算传动比
    OutFaceGear%i21 = OutFaceGear%ThoeryInvGear%z1/ OutFaceGear%ThoeryFaceGear%Z2  ! 更新为使用新的合并类
    OutFaceGear%i1w = OutFaceGear%Worm%N/OutFaceGear%ThoeryInvGear%z1  ! 更新为使用新的合并类
    OutFaceGear%i2w = OutFaceGear%Worm%N/OutFaceGear%ThoeryFaceGear%Z2
    OutFaceGear%iwg2=1/OutFaceGear%i1w*OutFaceGear%Worm%SpiralNotation
    ! 调用各组件的计算方法
    call OutFaceGear%ThoeryInvGear%CalcPara(OutFaceGear%ThoeryFaceGear%Z2)  ! 更新为使用新的合并类
    call OutFaceGear%ThoeryFaceGear%CalcPara(OutFaceGear%ThoeryInvGear%z1,OutFaceGear%ThoeryInvGear%InitialAngle,OutFaceGear%i21)  ! 更新为使用新的合并类
    ! 设置其他参数
    OutFaceGear%CutPara%ToothHeightAxisOffset=OutFaceGear%ThoeryInvGear%rm1  ! 更新为使用新的合并类
    OutFaceGear%ThoeryInvGear%NormalPlus=-SIGN(1d0,OutFaceGear%ThoeryInvGear%alphan)  ! 更新为使用新的合并类的NormalPlus属性
    ! 初始化CutPara
    call OutFaceGear%CutPara%init(OutFaceGear%ThoeryInvGear%rm1)  ! 更新为使用新的合并类
    OutFaceGear%CutPara%itg=OutFaceGear%ThoeryInvGear%rm1      ! 更新为使用新的合并类
    ! 计算辅助项
    OutFaceGear%cos_a =cos( OutFaceGear%ThoeryInvGear%alphan)  ! 更新为使用新的合并类
    OutFaceGear%sin_a = sin(OutFaceGear%ThoeryInvGear%alphan)  ! 更新为使用新的合并类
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