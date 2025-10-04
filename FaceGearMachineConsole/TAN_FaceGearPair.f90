module TAN_FaceGearPair
    use iso_c_binding, only: c_ptr, c_f_pointer,c_loc
    use vector_array_module
    use TAN_BasicCoef
    use TAN_CubicSurf
    use TAN_CubicSpline
    use TAN_InvGear
    use TAN_FaceCutPara
    use TAN_FaceRoller
    use TAN_FaceWorm
    use TAN_FaceGear
    implicit none
    
    type::FaceGearPair_Tan
        real::i21
        !real::i1w
        !real::i2w
        !real::iw1
        !real::iw2
        !real::iwg2!第六步加工时虚拟齿轮与蜗杆传动比
        type(InvGear_Tan)::InvGear  ! 新的合并类替换原有的StandardInv和ThoeryModifyInvGear
        type(FaceGear_Tan)::FaceGear
        !type(FaceCutPara_Tan)::CutPara
        !type(FaceRoller_Tan)::Roller
        type(FaceWorm_Tan)::Worm
        !辅助计算项
        !real::cos_a
        !real::sin_a
        !real::cos2_a
        !real::sin2_a
        !real::cos_sin_a
        integer::CreatMethod=0
    contains 
    !procedure M1SwForMachinePlusCoor
    end type FaceGearPair_Tan

contains
    !删除齿轮空间
    subroutine DeleteTheorySurfSpace_Tan(FaceSurfName)    
    implicit none
    type(FaceGearPair_Tan)::FaceSurfName
    call DeleteTheoryFaceGearSurfSpace_Tan(FaceSurfName%FaceGear)    
    call FaceSurfName%InvGear%DeleteSpace()  ! 使用新的合并类的删除方法
    call DeleteWormSpace_Tan(FaceSurfName%Worm) 
    FaceSurfName%CreatMethod=0
    return
    end subroutine
    !定义齿轮副基本参数
    subroutine DefineFaceTheoryToothPara_Tan(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHaX,InHfX,OutFaceGear)
    implicit none
    integer::InSideNotation
    real::Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHaX,InHfX,InWormN
    type(FaceGearPair_Tan)::OutFaceGear    
    ! 使用新的合并类的DefinePara方法
    call OutFaceGear%InvGear%DefinePara(InSideNotation,Inalphan,InMn,InZ1,InHaX,InHfX,InBB)
    call OutFaceGear%FaceGear%DefinePara(InSideNotation,Inalphan,InMn,InZ2,Inbeta,InBB)
    !call OutFaceGear%Worm%DefinePara(InWormN)
    return
    end subroutine
    !计算齿轮副基本参数
    subroutine CalTheoryFaceToothPara_Tan(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,OutFaceGear)    
    implicit none
    integer::InSideNotation!
    real::Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf
    type(FaceGearPair_Tan)::OutFaceGear
    call DefineFaceTheoryToothPara_Tan(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,OutFaceGear)
    call CalTheoryFaceToothParaWithoutPara_Tan(OutFaceGear)    
    return
    end subroutine
    
    !subroutine DefineFaceRollerPara_Tan(InDg,InAlphan,InSg,InHg,InTg,OutFaceGear)
    !implicit none
    !real::InDg,InAlphan,InSg,InHg,InTg
    !type(FaceGearPair_Tan)::OutFaceGear
    !
    !! 使用FaceRoller的DefinePara方法
    !call OutFaceGear%Worm%Roller%DefinePara(InDg,InAlphan,InSg,InHg,InTg)
    !call OutFaceGear%Worm%Roller%CalcPara(OutFaceGear%InvGear)  ! 更新为使用新的合并类
    !    
    !return
    !end subroutine
    
    !subroutine DefineFaceWormPara_Tan(InDaWorm,InSpiralNotation,OutFaceGear)
    !implicit none
    !real::InDaWorm
    !integer::InSpiralNotation
    !type(FaceGearPair_Tan)::OutFaceGear
    !
    !! 使用FaceWorm的DefineGeometryPara方法设置几何参数
    !call OutFaceGear%Worm%DefineGeometryPara(1.,InDaWorm,InSpiralNotation)
    !call OutFaceGear%Worm%CalcPara(OutFaceGear%InvGear,OutFaceGear%i1w)  ! 更新为使用新的合并类
    !return
    !end subroutine DefineFaceWormPara_Tan
    
    subroutine CalTheoryFaceToothParaWithoutPara_Tan(OutFaceGear)
    use TAN_InvGear
    implicit none
    type(FaceGearPair_Tan)::OutFaceGear
    !! 计算传动比
    !OutFaceGear%i21 = OutFaceGear%InvGear%z1/ OutFaceGear%FaceGear%Z2  ! 更新为使用新的合并类
    !OutFaceGear%i1w = OutFaceGear%Worm%N/OutFaceGear%InvGear%z1  ! 更新为使用新的合并类
    !OutFaceGear%i2w = OutFaceGear%Worm%N/OutFaceGear%FaceGear%Z2
    !OutFaceGear%iwg2=1/OutFaceGear%i1w*OutFaceGear%Worm%SpiralNotation
    ! 调用各组件的计算方法
    call OutFaceGear%InvGear%CalcPara(OutFaceGear%FaceGear%Z2)  ! 更新为使用新的合并类
    !call OutFaceGear%FaceGear%CalcPara(OutFaceGear%InvGear%z1,OutFaceGear%InvGear%InitialAngle)  ! 更新为使用新的合并类
    call OutFaceGear%FaceGear%CalcPara(OutFaceGear%InvGear)
    ! 设置其他参数
    !OutFaceGear%CutPara%ToothHeightAxisOffset=OutFaceGear%InvGear%rm1  ! 更新为使用新的合并类
    OutFaceGear%InvGear%NormalPlus=-SIGN(1d0,OutFaceGear%InvGear%alphan)  ! 更新为使用新的合并类的NormalPlus属性
    ! 初始化CutPara
    !call OutFaceGear%CutPara%init(OutFaceGear%InvGear%rm1)  ! 更新为使用新的合并类
    !OutFaceGear%CutPara%itg=OutFaceGear%InvGear%rm1      ! 更新为使用新的合并类
    !! 计算辅助项
    !OutFaceGear%cos_a =cos( OutFaceGear%InvGear%alphan)  ! 更新为使用新的合并类
    !OutFaceGear%sin_a = sin(OutFaceGear%InvGear%alphan)  ! 更新为使用新的合并类
    !OutFaceGear%cos2_a = OutFaceGear%cos_a**2
    !OutFaceGear%sin2_a = OutFaceGear%sin_a**2
    !OutFaceGear%cos_sin_a = OutFaceGear%cos_a * OutFaceGear%sin_a      
    return
    end subroutine
    


end module