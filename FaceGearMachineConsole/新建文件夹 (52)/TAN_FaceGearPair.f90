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
    type::FaceGearPairInput_Tan
        !齿轮副基本参数
        integer:: SideNotation=1  !对应齿轮面，1-Z正向面，-1-Z反向面
        real:: beta=-90*degree  !面齿轮轴线与蜗杆轴线夹角，单位度
        real:: alphan=25*degree  !齿轮法向压力角，单位度
        real:: Mn=1.d0  !模数
        real:: Z1=23.d0  !小齿轮齿数
        real:: Z2=86.d0  !面齿轮齿数
        real:: BB=20.d0  !齿宽
        real:: HaX=1.25d0  !顶高系数
        real:: HfX=1.d0  !根高系数
        !滚轮基本参数
        real:: Dg=160.d0  !滚轮直径
        real:: AlphanTooth=20.0*degree  !滚轮法向压力角
        real:: Sg=1.3d0  !滚轮齿顶厚
        real:: Hg=1.0d0  !滚轮齿高收缩量
        real:: Tg=45.d0  !滚轮宽度
        real:: Ypm=-247.5
        !蜗杆基本参数
        real:: DaWorm=250.d0  !蜗杆大径
        real:: WormN=1.d0  !蜗杆齿数
        integer::SpiralNotation=-1!旋向标识，-1右旋，1左旋    
        !机床基本参数
        
    end type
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
    procedure,pass(OutFaceGear):: DefinePara=>DefineFaceGearPairParaByObj_Tan
    procedure,pass(OutFaceGear):: GenBasicFace=>GenFaceGearPairBasicFace_Tan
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
    !call OutFaceGear%Worm%CalcPara(OutFaceGear%InvGear,OutFaceGear%I1w)  ! 更新为使用新的合并类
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
    !根据FaceGearPairInput_Tan定义和计算齿轮副基本参数
    subroutine DefineFaceGearPairParaByObj_Tan(InFaceGearPairInput,OutFaceGear)
    implicit none
    type(FaceCutPara_Tan)::TestCut
    type(FaceGearPairInput_Tan)::InFaceGearPairInput
    class(FaceGearPair_Tan)::OutFaceGear
    !定义齿轮副基本参数
    call CalTheoryFaceToothPara_Tan(InFaceGearPairInput%SideNotation,InFaceGearPairInput%beta,InFaceGearPairInput%SideNotation*abs(InFaceGearPairInput%alphan),InFaceGearPairInput%Mn,InFaceGearPairInput%Z1,InFaceGearPairInput%Z2,InFaceGearPairInput%BB,InFaceGearPairInput%HaX,InFaceGearPairInput%HfX,OutFaceGear)
    !定义滚轮参数
    call OutFaceGear%Worm%Roller%init(InFaceGearPairInput%Sg,InFaceGearPairInput%Dg,InFaceGearPairInput%SideNotation*abs(InFaceGearPairInput%AlphanTooth),InFaceGearPairInput%Hg,InFaceGearPairInput%Tg,inYpw=InFaceGearPairInput%Ypm)    
    call OutFaceGear%Worm%Roller%CalcPara(OutFaceGear%InvGear)
    OutFaceGear%Worm%Roller%rcm=OutFaceGear%Worm%Roller%GetRcm(OutFaceGear%InvGear%hf1)
    !定义蜗杆参数
    call OutFaceGear%Worm%DefinePara(InFaceGearPairInput%WormN,InFaceGearPairInput%DaWorm,InFaceGearPairInput%SpiralNotation)
    call OutFaceGear%Worm%CutPara%init(OutFaceGear%InvGear%rm1)
    call OutFaceGear%Worm%CalcPara(OutFaceGear%InvGear,OutFaceGear%FaceGear%Z2)  
    return
    end subroutine

    !生成齿轮对基本齿面
    subroutine GenFaceGearPairBasicFace_Tan(OutFaceGear)
    use TAN_BasicFunction    
    implicit none
    !type(FaceGearPairInput_Tan)::InFaceGearPairInput
    class(FaceGearPair_Tan)::OutFaceGear
    real::tmpWidth,tmpThetaG2Min,tmpThetaG2Max
    real,allocatable::pTmpThetaG2(:)
    !调用定义参数的子程序
    !call DefineFaceGearPairParaByObj_Tan(InFaceGearPairInput,OutFaceGear)
    !面齿轮
    call GenTheroyFaceSurfByRH_Tan(OutFaceGear%FaceGear%RMin,OutFaceGear%FaceGear%RMax,21,-OutFaceGear%InvGear%ra1,-OutFaceGear%InvGear%rf1,11,OutFaceGear%InvGear,OutFaceGear%FaceGear)
    !,182.,21,-51.,-42.,11,testFaceGear%InvGear,OutFaceGear%FaceGear)
    call ExportUGSurfPoint(OutFaceGear%FaceGear%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FFaceSurf.dat')
    tmpWidth=abs(OutFaceGear%FaceGear%RMax-OutFaceGear%FaceGear%RMean)
    call GenTheroyModifyInvSurfByRW_Tan(OutFaceGear%InvGear%ra1,OutFaceGear%InvGear%rf1,11,-tmpWidth,tmpWidth,21,OutFaceGear%Worm%CutPara,OutFaceGear%InvGear)
    call ExportUGSurfPoint(OutFaceGear%InvGear%Surf,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FInvSurf.dat')
    allocate(pTmpThetaG2(2))
    pTmpThetaG2(1)=-0.46*OutFaceGear%FaceGear%sideNotation
    pTmpThetaG2(2)=0.3*OutFaceGear%FaceGear%sideNotation
    tmpThetaG2Min=minval(pTmpThetaG2)
    tmpThetaG2Max=maxval(pTmpThetaG2)
    call GenTheoryRollerWormSurfByThetaG2AndH_Tan(tmpThetaG2Min,tmpThetaG2Max,101,-OutFaceGear%InvGear%hf1,OutFaceGear%InvGear%ha1,61,OutFaceGear%Worm,OutFaceGear%Worm)
    call ExportUGSurfPoint(OutFaceGear%Worm%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FWormSurf.dat')
    deallocate(pTmpThetaG2)
    return
    end subroutine

end module