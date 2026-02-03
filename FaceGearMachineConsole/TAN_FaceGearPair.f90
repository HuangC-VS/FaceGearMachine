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
        real:: Z12= 23.0d0!原始小轮齿数
        real:: Z2=86.d0  !面齿轮齿数
        real:: BB=20.d0  !齿宽
        real:: HaX=1.25d0  !顶高系数
        real:: HfX=1.d0  !根高系数
        real:: R1=162 !面齿轮内径
        real:: R2=182 !面齿轮外径
        real:: InvNormalModify=0.0!法向修形量
        !滚轮基本参数
        real:: Dg=160.d0  !滚轮直径
        real:: AlphanTooth=20.0*degree  !滚轮法向压力角
        real:: Sg=1.3d0  !滚轮齿顶厚
        real:: Hg=1.0d0  !滚轮齿高收缩量
        real:: Tg=45.d0  !滚轮宽度
        real:: Ypm=-247.5
        !蜗杆基本参数
        real:: Dwa0=250.16d0  !蜗杆初始大径
        real:: DaWorm=250d0  !蜗杆大径
        real:: Tw=42.d0  !蜗杆毛坯厚度
        real:: S=41.d0  !蜗杆刃宽
        real::deltaS=0.02!半径方向的修整进给量
        real::SideTolerence=0.08!砂轮当前余量RL，图16
        real:: DeltaDepthForCylinda=0.02d0  !蜗杆外圆修整吃刀量        
        real:: WormN=1.d0  !蜗杆齿数
        integer::SpiralNotation=-1!旋向标识，-1右旋，1左旋    
        !机床基本参数,基于MachineBase_TAN，机床基本参数结构体
        real :: ypw = -247.5d0           ! 滚轮基准位置
        real :: ycw = -196.165d0         ! 砂轮基准位置
        real :: zbd = 1068.443d0         ! 轴向基准位置
        real :: transsp = 0d0            ! 传动参数
        real :: xbc = 0.068d0            ! X轴偏置
        real :: t = 60d0                 ! 厚度参数T
        real :: tf = 57d0                ! 厚度参数Tf
        real :: deltaac = 0.48d0         ! AC方向偏差
        real :: deltaab = -0.5d0         ! AB方向偏差         
        !加工参数设置
        integer::Niap=41!螺旋线数
        real::z0=0d0!初始对刀时Z坐标，应对应齿顶位置
        real::CInit=0d0!初始对刀时C轴位置
        real::StartDepth=7.7!磨削深度
        real::TargeDepth=9!磨削深度
        real::DepthIncr=0.01!磨削深度增量
        real::GrindSpeed=2000!砂轮转速
        real::GrindFeedSpeed=16!进刀速度
        real::WormModifySpeed=0d0!蜗杆修整转速
        !测量参数设置
        real::DeltaRIn
        real::DeltaROut
        real::HDeltaGen
        real::HDeltaDing
        real::B1
        real::H1
        real::B2
        real::H2
        integer::MeasureRCount
        integer::MeasureHCount
        !反算时原始修整参数
        integer::IsSetWormModifyPara=1!是否设定原始蜗杆修整系数,1-设定，0-不设定
        real::A0P !第一面0阶修整系数，也要作为输出
        real::A1P !第一面1阶修整系数，也要作为输出
        real::A2P !第一面2阶修整系数，也要作为输出
        real::A0N !第二面0阶修整系数，也要作为输出
        real::A1N !第二面1阶修整系数，也要作为输出
        real::A2N !第二面2阶修整系数，也要作为输出
        real::UYOffset !3阶修整系数
        real::UZOffset !4阶修整系数
        real::ReferPointX !参考点X坐标
        real::ReferPointY !参考点Y坐标
        !TCA分析参数
        real::VOffset=0d0!小齿轮轴向偏置量
        real::HOffset=0d0!面齿轮轴向偏置量
        real::JOffset=0d0!小轮轴线方向偏置量
        !输出部分
        real::WormMinWidth=0d0  !蜗杆最小宽度
        !不需要输入部分
        real:: OverCutLengthForCylinda=2d0  !蜗杆外圆两端超切量
        real:: ExCircleThetaIncr=0.3d0  !车外圆时角度分割度数
        integer::RoughCutCount=3  !粗切角度分割数
        integer:: TheoryInvGearRowCount=21  !齿宽方向点量
        integer:: TheoryInvGearColCount=11  !齿高方向点量
        integer:: TheoryFaceGearRowCount=21  !齿宽方向点量
        integer:: TheoryFaceGearColCount=11  !齿高方向点量
        integer:: TheoryWormRowCount=101  !齿宽方向点量
        integer:: TheoryWormColCount=61  !齿高方向点量
    end type
    type::FaceGearPair_Tan
        real::i21
        !real::i1w
        !real::i2w
        !real::iw1
        !real::iw2
        !real::iwg2!第六步加工时虚拟齿轮与蜗杆传动比
        type(InvGear_Tan)::InvGear  ! 新的合并类替换原有的StandardInv和ThoeryModifyInvGear
        !type(InvGear_Tan)::StandardInvGear  ! 标准渐开线齿轮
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
    !procedure,pass(OutFaceGear):: GenBasicFace=>GenFaceGearPairBasicFace_Tan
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

    subroutine CalTheoryFaceToothParaWithoutPara_Tan(OutFaceGear)    
    use TAN_InvGear
    implicit none
    type(FaceGearPair_Tan)::OutFaceGear
    ! 调用各组件的计算方法
    call OutFaceGear%InvGear%CalcPara(OutFaceGear%FaceGear%Z2,pi-abs(OutFaceGear%FaceGear%beta))  ! 更新为使用新的合并类
    call OutFaceGear%FaceGear%CalcPara(OutFaceGear%InvGear)
    ! 设置其他参数
    OutFaceGear%InvGear%NormalPlus=-SIGN(1d0,OutFaceGear%InvGear%alphan)  ! 更新为使用新的合并类的NormalPlus属性 
    return
    end subroutine
    !根据FaceGearPairInput_Tan定义和计算齿轮副基本参数
    subroutine DefineFaceGearPairParaByObj_Tan(InFaceGearPairInput,OutFaceGear)
    implicit none
    type(FaceCutPara_Tan)::TestCut
    type(FaceGearPairInput_Tan)::InFaceGearPairInput
    class(FaceGearPair_Tan)::OutFaceGear
    !定义齿轮副基本参数
    call OutFaceGear%InvGear%DefinePara(InFaceGearPairInput%SideNotation,&
        InFaceGearPairInput%SideNotation*abs(InFaceGearPairInput%alphan),&
        InFaceGearPairInput%Mn,&
        InFaceGearPairInput%Z1,&
        InFaceGearPairInput%HaX,&
        InFaceGearPairInput%HfX,&
        InFaceGearPairInput%BB)
    call OutFaceGear%FaceGear%DefinePara(&
        InFaceGearPairInput%SideNotation,&
        InFaceGearPairInput%SideNotation*abs(InFaceGearPairInput%alphan),&
        InFaceGearPairInput%Mn,&
        InFaceGearPairInput%Z2,&
        InFaceGearPairInput%beta,&
        InFaceGearPairInput%BB,&
        InFaceGearPairInput%R1,&
        InFaceGearPairInput%R2)
    OutFaceGear%i21=real(OutFaceGear%InvGear%Z1)/real(OutFaceGear%FaceGear%Z2)
    call CalTheoryFaceToothParaWithoutPara_Tan(OutFaceGear)  
    !计算理论修形运动参数
    OutFaceGear%InvGear%ModifyCutPara%ItgCoef(3)=FGetA2ByObj(OutFaceGear%InvGear, -InFaceGearPairInput%InvNormalModify*InFaceGearPairInput%SideNotation)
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
    !生成蜗杆曲面
    subroutine GenFaceGearPairWormSurf_Tan(InRowCount,InColCount,OutFaceGear)
    implicit none
    integer::InRowCount,InColCount
    type(FaceGearPair_Tan)::OutFaceGear
    real,allocatable::pTmpThetaG2(:)
    !得到蜗杆齿面范围
    allocate(pTmpThetaG2(4))
    call GetTheoryThetaG2RangeByTAndR_TAN(OutFaceGear%FaceGear,pTmpThetaG2(1:2))
    pTmpThetaG2(3)=minval(pTmpThetaG2(1:2))-0.02
    pTmpThetaG2(4)=maxval(pTmpThetaG2(1:2))+0.02
    call GenTheoryRollerWormSurfByThetaG2AndH_Tan(pTmpThetaG2(3),pTmpThetaG2(4),InRowCount,-OutFaceGear%InvGear%hf1,OutFaceGear%InvGear%ha1,InColCount,OutFaceGear%Worm,OutFaceGear%Worm)
    return
    end subroutine

    !生成齿轮对基本齿面,包括含修形渐开线状曲面形状和对应无修形标注面齿轮
    subroutine GenFaceGearPairBasicFace_Tan(OutFaceGear,InFaceRowCount,InFaceColCount,InWormRowCount,InWormColCount,InOptIsNotSetCutPara,InOptCalSurfNotation)
    use TAN_BasicFunction    
    implicit none
    !type(FaceGearPairInput_Tan)::InFaceGearPairInput
    type(FaceGearPair_Tan)::OutFaceGear
    integer::InFaceRowCount,InFaceColCount,InWormRowCount,InWormColCount
    integer,optional::InOptIsNotSetCutPara !有输入就不设置蜗杆加工参数
    integer,optional::InOptCalSurfNotation !计算曲面类型标识符，无输入，全部计算，0-蜗杆面和修形面齿轮都不计算,1-只计算面齿轮，2-只计算蜗杆面
    real::tmpWidth1,tmpWidth2
    !real::tmpThetaG2Min,tmpThetaG2Max
    !real,allocatable::pTmpThetaG2(:)
    !调用定义参数的子程序
    !call DefineFaceGearPairParaByObj_Tan(InFaceGearPairInput,OutFaceGear)    
    !生成修形渐开线齿面  
    tmpWidth1=-abs(OutFaceGear%FaceGear%RMin-OutFaceGear%FaceGear%RMean)
    tmpWidth2=abs(OutFaceGear%FaceGear%RMax-OutFaceGear%FaceGear%RMean)
    call GenTheroyModifyInvSurfByRW_Tan(OutFaceGear%InvGear%ra1,OutFaceGear%InvGear%rf1,11,tmpWidth1,tmpWidth2,21,OutFaceGear%InvGear%ModifyCutPara,OutFaceGear%InvGear)    
    
    !生成理论面齿轮
    call GenTheroyFaceSurfByRH_Tan(OutFaceGear%FaceGear%RMin,OutFaceGear%FaceGear%RMax,InFaceRowCount,-OutFaceGear%InvGear%ra1,-OutFaceGear%InvGear%rf1,InFaceColCount,OutFaceGear%InvGear,OutFaceGear%FaceGear)
    !生成过渡曲线
    call GenTransitionCurve_TAN(OutFaceGear%FaceGear,21,OutFaceGear%FaceGear%TransitionLineByR,OutFaceGear%FaceGear%TransitionRHLineByR)
    if(present(InOptCalSurfNotation)) then
        if(InOptCalSurfNotation==1) then
            !生成修形齿面
            call GenModifyFaceSurfByInternalRH_Tan(InFaceRowCount,InFaceColCount,OutFaceGear%FaceGear)
        else if(InOptCalSurfNotation==2) then
            !生成蜗杆面
            call GenFaceGearPairWormSurf_Tan(InWormRowCount,InWormColCount,OutFaceGear)  
        else
        end if             
    else
        !生成初步的蜗杆面
        call GenFaceGearPairWormSurf_Tan(InWormRowCount,InWormColCount,OutFaceGear)  
        !生成修形齿面
        call GenModifyFaceSurfByInternalRH_Tan(InFaceRowCount,InFaceColCount,OutFaceGear%FaceGear)
    end if

    !生成对应修形面齿轮的蜗杆面加工参数
    !write(6,*) OutFaceGear%Worm%CutPara%ItgCoef
    if(present(InOptIsNotSetCutPara)) then
    else
        call GetWormProfileCutPara_Tan(OutFaceGear%InvGear,OutFaceGear%Worm,OutFaceGear%Worm%CutPara)    
    end if
    !call ExportUGCurvePoint_Tan(OutFaceGear%InvGear%Curve%Cscoef(:,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\TestInvSurf.dat')
    !write(6,*) OutFaceGear%Worm%CutPara%ItgCoef
    return
    end subroutine
    
    !!生成齿轮对面齿轮修形齿面
    !subroutine GenFaceGearPairModifyFace_Tan(InRowCount,InColCount,OutFaceGearPair)
    !use TAN_BasicFunction    
    !implicit none
    !!type(FaceGearPairInput_Tan)::InFaceGearPairInput
    !type(FaceGearPair_Tan)::OutFaceGear
    !real::tmpWidth,tmpThetaG2Min,tmpThetaG2Max
    !real,allocatable::pTmpThetaG2(:)
    !
    !!生成渐开线齿轮
    !tmpWidth=abs(OutFaceGear%FaceGear%RMax-OutFaceGear%FaceGear%RMean)
    !call GenTheroyModifyInvSurfByRW_Tan(OutFaceGear%InvGear%ra1,OutFaceGear%InvGear%rf1,11,-tmpWidth,tmpWidth,21,OutFaceGear%Worm%CutPara,OutFaceGear%InvGear)
    !
    !
    !
    !!调用定义参数的子程序
    !!call DefineFaceGearPairParaByObj_Tan(InFaceGearPairInput,OutFaceGear)
    !!面齿轮
    !!生成RH网格
    !call GenTheroyFaceSurfByRH_Tan(OutFaceGear%FaceGear%RMin,OutFaceGear%FaceGear%RMax,21,-OutFaceGear%InvGear%ra1,-OutFaceGear%InvGear%rf1,11,OutFaceGear%InvGear,OutFaceGear%FaceGear)
    !!,182.,21,-51.,-42.,11,testFaceGear%InvGear,OutFaceGear%FaceGear)
    !!call ExportUGSurfPoint(OutFaceGear%FaceGear%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FFaceSurf.dat')
    !
    !!call ExportUGSurfPoint(OutFaceGear%InvGear%Surf,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FInvSurf.dat')
    !allocate(pTmpThetaG2(2))
    !pTmpThetaG2(1)=-0.46*OutFaceGear%FaceGear%sideNotation
    !pTmpThetaG2(2)=0.3*OutFaceGear%FaceGear%sideNotation
    !tmpThetaG2Min=minval(pTmpThetaG2)
    !tmpThetaG2Max=maxval(pTmpThetaG2)
    !call GenTheoryRollerWormSurfByThetaG2AndH_Tan(tmpThetaG2Min,tmpThetaG2Max,101,-OutFaceGear%InvGear%hf1,OutFaceGear%InvGear%ha1,61,OutFaceGear%Worm,OutFaceGear%Worm)
    !!call ExportUGSurfPoint(OutFaceGear%Worm%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FWormSurf.dat')
    !deallocate(pTmpThetaG2)
    !return
    !end subroutine GenFaceGearPairModifyFace_Tan
    

    !在文件中输出齿轮对基本齿面
    subroutine ExportFaceGearPairBasicFaceToFile_Tan(InFaceGearPair,OutPath,InOptExportedFaceSurfType,InOptIsExportWorm)
    use TAN_BasicFunction    
    implicit none
    type(FaceGearPair_Tan), intent(in) :: InFaceGearPair
    character(len=*), intent(in) :: OutPath
    integer,optional::InOptExportedFaceSurfType !不输入就输出修形齿面，否则输出无修形齿面
    integer,optional::InOptIsExportWorm !是否输出蜗杆齿面，有输入参量才输出
    real,allocatable::pTmpTransitionLineRH(:,:)
    allocate(pTmpTransitionLineRH(2,size(InFaceGearPair%FaceGear%TransitionRHLineByR%Cscoef(:,1::2),2)))
    if(InFaceGearPair%FaceGear%SideNotation==1) then
        if(present(InOptExportedFaceSurfType)) then
            call ExportUGSurfPoint(InFaceGearPair%FaceGear%Surf%SurfCoef(:,1::2,1::2),OutPath//'FaceGearSurfP.dat')
        else
            call ExportUGSurfPoint(InFaceGearPair%FaceGear%ModifySurf%SurfCoef(:,1::2,1::2),OutPath//'FaceGearSurfP.dat')
        end if
        call ExportUGSurfPoint(InFaceGearPair%InvGear%Surf,OutPath//'InvGearSurfP.dat')
        if(present(InOptIsExportWorm)) then
            call ExportUGSurfPoint(InFaceGearPair%Worm%Surf%SurfCoef(:,1::2,1::2),OutPath//'WormSurfP.dat')
        end if
        call ExportUGCurvePoint_Tan(InFaceGearPair%FaceGear%TransitionLineByR%Cscoef(:,1::2),OutPath//'TransitionLineP.dat')    
        pTmpTransitionLineRH(1,:)=InFaceGearPair%FaceGear%TransitionRHLineByR%OriginPointPara
        pTmpTransitionLineRH(2,:)=InFaceGearPair%FaceGear%TransitionRHLineByR%Cscoef(1,1::2)
        call ExportUGCurvePoint_Tan(pTmpTransitionLineRH,OutPath//'TransitionLineRHP.dat') !过渡曲线RH坐标列表
    else
        if(present(InOptExportedFaceSurfType)) then
            call ExportUGSurfPoint(InFaceGearPair%FaceGear%Surf%SurfCoef(:,1::2,1::2),OutPath//'FaceGearSurfN.dat')
        else
            call ExportUGSurfPoint(InFaceGearPair%FaceGear%ModifySurf%SurfCoef(:,1::2,1::2),OutPath//'FaceGearSurfN.dat')
        end if
        call ExportUGSurfPoint(InFaceGearPair%InvGear%Surf,OutPath//'InvGearSurfN.dat')
        if(present(InOptIsExportWorm)) then
            call ExportUGSurfPoint(InFaceGearPair%Worm%Surf%SurfCoef(:,1::2,1::2),OutPath//'WormSurfN.dat')
        end if        
        call ExportUGCurvePoint_Tan(InFaceGearPair%FaceGear%TransitionLineByR%Cscoef(:,1::2),OutPath//'TransitionLineN.dat') 
        pTmpTransitionLineRH(1,:)=InFaceGearPair%FaceGear%TransitionRHLineByR%OriginPointPara
        pTmpTransitionLineRH(2,:)=InFaceGearPair%FaceGear%TransitionRHLineByR%Cscoef(1,1::2)
        call ExportUGCurvePoint_Tan(pTmpTransitionLineRH,OutPath//'TransitionLineRHN.dat')  !过渡曲线RH坐标列表
    end if
    
    deallocate(pTmpTransitionLineRH)
    
    return
    end subroutine
    

end module