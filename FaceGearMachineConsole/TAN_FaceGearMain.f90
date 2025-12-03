
    module TAN_FaceGearMain 
    use TAN_FaceGearPair
    use TAN_FaceGear
    use TAN_MachineWorm
    use TAN_MachineModify
    use TAN_MachineWormModify
    use TAN_MachineFaceGrind
    use TAn_MachineWormExCircle
    implicit none
    type::FaceGearMain_Tan
        type(FaceGearPair_TAN)::GearSideP!Z轴正面齿轮
        type(FaceGearPair_TAN)::GearSideN!Z轴负面齿轮
        type(FaceMachineDev_TAN)::MachineDev!机床坐标系误差
        type(MachineWorm_TAN)::MachineWorm!蜗杆基本参数
        type(MachineBase_Tan)::MachineBase!机床基本参数
        type(MachineModify_TAN)::MachineModify!机床修正基础模型
        type(MachineWormModify_TAN)::MachineWormModifyP,MachineWormModifyN!蜗杆修整模型
        TYPE(MachineFaceGrind_TAN)::FaceGrindMachine!面齿轮磨齿模型
    end type FaceGearMain_Tan
    contains
    !对象初始化
    !只初始化理论部分
    subroutine FaceGearPairMachine_ThoeryInit_TAN(this,InGearPairPara)
        implicit none
        type(FaceGearMain_Tan),intent(inout)::this
        type(FaceGearPairInput_Tan)::InGearPairPara
        integer::tmpSideNotation
        !real,allocatable::pTmpThetaG2(:)
        !基本齿面
        tmpSideNotation=InGearPairPara%SideNotation
        InGearPairPara%SideNotation=1
        call this%GearSideP%DefinePara(InGearPairPara)
        call this%GearSideP%GenBasicFace()
        InGearPairPara%SideNotation=-1
        call this%GearSideN%DefinePara(InGearPairPara)
        call this%GearSideN%GenBasicFace()
        !生成初步的蜗杆面
        call GenFaceGearPairWormSurf_Tan(InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount,this%GearSideP)
        call GenFaceGearPairWormSurf_Tan(InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount,this%GearSideN)
        
        !修形齿面
        call GenModifyFaceSurfByInternalRH_Tan(101,61,this%GearSideP%FaceGear)
        call GenModifyFaceSurfByInternalRH_Tan(101,61,this%GearSideN%FaceGear)
        !蜗杆参数反调
        call GetWormProfileCutPara_Tan(this%GearSideP%InvGear,this%GearSideP%Worm,this%GearSideP%Worm%CutPara)
        call GetWormProfileCutPara_Tan(this%GearSideN%InvGear,this%GearSideN%Worm,this%GearSideN%Worm%CutPara)

        
        
        !allocate(pTmpThetaG2(4))
        !call GetTheoryThetaG2RangeByTAndR_TAN(this%GearSideP%FaceGear,pTmpThetaG2)
        !
        !
        !call GenTheoryRollerWormSurfByThetaG2AndH_Tan(tmpThetaG2Min,tmpThetaG2Max,101,-OutFaceGear%InvGear%hf1,OutFaceGear%InvGear%ha1,61,OutFaceGear%Worm,OutFaceGear%Worm)
        
        !!根据反调参数重新生成基础齿面
        !call this%GearSideP%GenBasicFace()
        !call this%GearSideN%GenBasicFace()
        !还原初始参数
        InGearPairPara%SideNotation=tmpSideNotation
        !deallocate(pTmpThetaG2)
    return
    end subroutine
    !初始化加工部分
    subroutine FaceGearPairMachine_MachineInit_TAN(this,gear)
        implicit none
        type(FaceGearMain_Tan),intent(inout)::this
        type(FaceGearPairInput_Tan)::gear
        type(FaceRoller_TAN)::tmpRoller
        ! 初始化
        call FaceGearPairMachine_ThoeryInit_TAN(this,gear)
        ! 这里注意补充加工参数反调的内容，也就是
        !call GetWormProfileCutPara_Tan(TestMachine%GearSideN%InvGear,TestMachine%GearSideN%Worm,testCutParaN)
        !call GetWormProfileCutPara_Tan(TestMachine%GearSideP%InvGear,TestMachine%GearSideP%Worm,testCutParaP)    
        !机床加工代码参数初始化
        call this%MachineBase%init(gear%ypw, gear%ycw, gear%zbd, gear%transsp, gear%xbc, gear%t, gear%tf, gear%deltaac, gear%deltaab)
        call this%MachineWorm%init(gear%Dwa0, gear%DaWorm, gear%Tw, gear%S, gear%DeltaDepthForCylinda, gear%OverCutLengthForCylinda, abs(this%GearSideP%Worm%XOffset))
        !基础蜗杆参数计算
        call machineWormCalculateTMeanToW(this%MachineWorm,this%MachineBase%Tf,this%MachineBase%T)
        !蜗杆砂轮修整测试,修整基础运动模型初始化
        call this%MachineModify%init(this%MachineBase,this%MachineWorm,this%GearSideP%Worm%Roller)
         ! 更新：使用新的初始化方法，现在只需要一个滚轮对象
        call tmpRoller%init(this%GearSideP%Worm%Roller,gear%Hg)
        call this%MachineWormModifyP%init(this%GearSideP,this%MachineModify,tmpRoller,this%MachineWorm,&
            InDeepFeedRought=gear%deltaS,&
            InDeepFeedFine=gear%deltaS,&            
            InSideTolerence=gear%SideTolerence,&
            InThetaG2Interp=0.3,&
            InWormSpeed=gear%WormModifySpeed)
        call tmpRoller%init(this%GearSideN%Worm%Roller,gear%Hg)
        call this%MachineWormModifyN%init(this%GearSideN,this%MachineModify,tmpRoller,this%MachineWorm,&
            InDeepFeedRought=gear%deltaS,&
            InDeepFeedFine=gear%deltaS,&
            InSideTolerence=gear%SideTolerence,&
            InThetaG2Interp=0.3,&
            InWormSpeed=gear%WormModifySpeed)
    return
    end subroutine
    
    
    
    !机床原点偏差计算
    !通过两齿轮面求机床坐标系原点偏差，标准齿面FGenSensitiveMatrixForTwoSide
    subroutine CalOriginDevByTwoSide_Tan(InRCount,InHCount,InDevVector,InObj,OutDevObj)
    use TAN_BasicFunction
    use TAN_NumericAlgebra
    implicit none
    type(FaceGearMain_Tan)::InObj
    type(FaceMachineDev_TAN)::OutDevObj
    integer::InRCount,InHCount
    real::InDevVector(:)
    real,allocatable::pTmpMatrix(:,:)
    real,allocatable::pTmpRoot(:)
    integer::DevCount
    integer::Count1Side
    integer::i
    Count1Side=InRCount*InHCount
    DevCount=size(InObj%GearSideP%FaceGear%DevIndex)
    allocate(pTmpMatrix(2*Count1Side,DevCount))
    allocate(pTmpRoot(5+DevCount))
    pTmpRoot(1:5)=0d0
    call GenSensitiveMatrixForOneSide_TAN(InObj%GearSideP%FaceGear%RMin,InObj%GearSideP%FaceGear%RMax,InRCount,-InObj%GearSideP%InvGear%ra1,-InObj%GearSideP%InvGear%rf1,InHCount,InObj%GearSideP%FaceGear,pTmpMatrix(1:Count1Side,:))
    !call PrintMatrixByDeviceNum_Tan(pTmpMatrix(1:Count1Side,:),6)
    call GenSensitiveMatrixForOneSide_TAN(InObj%GearSideN%FaceGear%RMin,InObj%GearSideN%FaceGear%RMax,InRCount,-InObj%GearSideN%InvGear%ra1,-InObj%GearSideN%InvGear%rf1,InHCount,InObj%GearSideN%FaceGear,pTmpMatrix((Count1Side+1):(2*Count1Side),:))
    !call PrintMatrixByDeviceNum_Tan(pTmpMatrix((Count1Side+1):(2*Count1Side),:),6)
    call SolveLinearEquByLeastSquare_Tan(pTmpMatrix,InDevVector,pTmpRoot(6:(5+DevCount)))
    do i=1,DevCount
        pTmpRoot(InObj%GearSideP%FaceGear%DevIndex(i))=pTmpRoot(5+i)
    end do
    OutDevObj%ThetaCX=pTmpRoot(1)
    OutDevObj%CUX=pTmpRoot(2)
    OutDevObj%CUY=pTmpRoot(3)
    OutDevObj%CUZ=pTmpRoot(4)
    OutDevObj%betaCorrect=pTmpRoot(5)
    !call SolveLinearEquByLeastSquare_Tan(pTmpEqu(:,1:3),pTmpEqu(:,4),pTmpEqu(:,4))
    deallocate(pTmpMatrix)
    deallocate(pTmpRoot)    
    return
    end subroutine 
    !基于修形的插值曲面计算机床原点偏差，无对应mathematica函数,InDevVector测得的偏差向量，两边，先正面后负面
    subroutine CalOriginDevByTwoSideInterp_Tan(InDeltaRIn,InDeltaROut,InHDeltaGen,InHDeltaDing,InB1,InH1,InB2,InH2,InRCount,InHCount,InDevVector,InObj,OutDevObj)
    use TAN_BasicFunction
    use TAN_NumericAlgebra
    implicit none
    type(FaceGearMain_Tan)::InObj
    type(FaceMachineDev_TAN)::OutDevObj
    real::InDeltaRIn,InDeltaROut,InHDeltaGen,InHDeltaDing,InB1,InH1,InB2,InH2
    integer::InRCount,InHCount
    real::InDevVector(:)
    real,allocatable::pTmpRHTable(:,:,:)!临时存储的RH表格
    real,allocatable::pTmpMatrix(:,:)
    real,allocatable::pTmpRoot(:)
    integer::DevCount
    integer::Count1Side
    integer::i
    Count1Side=InRCount*InHCount
    DevCount=size(InObj%GearSideP%FaceGear%DevIndex)
    !allocate(pTmpRHTable(2,InRCount,InHCount))
    allocate(pTmpMatrix(2*Count1Side,DevCount))
    allocate(pTmpRoot(5+DevCount))
    pTmpRoot(1:5)=0d0
    !先生成RH表格
    call GenInterpDevMeasureRH_TAN(InDeltaRIn,InDeltaROut,InHDeltaGen,InHDeltaDing,InB1,InH1,InB2,InH2,InRCount,InHCount, InObj%GearSideP%FaceGear,pTmpRHTable)!生成插值测量表格，也在这里分配RH内存
    !分别生成两侧的误差敏感矩阵
    call GenSensitiveMatrixForOneSideInterp_TAN(pTmpRHTable,InObj%GearSideP%FaceGear,pTmpMatrix(1:Count1Side,:))
    call GenSensitiveMatrixForOneSideInterp_TAN(pTmpRHTable,InObj%GearSideN%FaceGear,pTmpMatrix((Count1Side+1):(2*Count1Side),:))
    !call PrintMatrixByDeviceNum_Tan(pTmpMatrix(1:Count1Side,:),6)
    !call PrintMatrixByDeviceNum_Tan(pTmpMatrix((Count1Side+1):(2*Count1Side),:),6)
    call SolveLinearEquByLeastSquare_Tan(pTmpMatrix,InDevVector,pTmpRoot(6:(5+DevCount)))
    !将求解出的根和误差模型对应
    do i=1,DevCount
        pTmpRoot(InObj%GearSideP%FaceGear%DevIndex(i))=pTmpRoot(5+i)
    end do
    OutDevObj%ThetaCX=pTmpRoot(1)
    OutDevObj%CUX=pTmpRoot(2)
    OutDevObj%CUY=pTmpRoot(3)
    OutDevObj%CUZ=pTmpRoot(4)
    OutDevObj%betaCorrect=pTmpRoot(5)
    !call SolveLinearEquByLeastSquare_Tan(pTmpEqu(:,1:3),pTmpEqu(:,4),pTmpEqu(:,4))
    deallocate(pTmpRHTable)
    deallocate(pTmpMatrix)
    deallocate(pTmpRoot)    
    return
    end subroutine CalOriginDevByTwoSideInterp_Tan
    !接口函数定义
    ! 生成齿轮副表面点
    subroutine GenGearPairSurfPoint_TAN(this,InGearPairPara,filePath,InOptIsExportWorm)    
    implicit none
    type(FaceGearMain_Tan), intent(inout) :: this
    type(FaceGearPairInput_Tan) :: InGearPairPara
    character(len=*), intent(in) :: filePath
    integer,optional:: InOptIsExportWorm
    call FaceGearPairMachine_ThoeryInit_TAN(this,InGearPairPara)
    !!生成反调后的蜗杆面
    if(present(InOptIsExportWorm)) then
        call GenFaceGearPairWormSurf_Tan(InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount,this%GearSideP)
        call GenFaceGearPairWormSurf_Tan(InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount,this%GearSideN)        
        call ExportFaceGearPairBasicFaceToFile_Tan(this%GearSideP,filePath,1)
        call ExportFaceGearPairBasicFaceToFile_Tan(this%GearSideN,filePath,1)
    else
        call ExportFaceGearPairBasicFaceToFile_Tan(this%GearSideP,filePath)
        call ExportFaceGearPairBasicFaceToFile_Tan(this%GearSideN,filePath)
    end if    
    return
    end subroutine GenGearPairSurfPoint_TAN
    
  
    
    ! 生成齿轮副理论加工代码
    subroutine GenGearPairMachiningNCCode_TAN(this,gear,filePath)
    implicit none
    type(FaceGearMain_Tan),intent(inout)::this
    type(FaceGearPairInput_Tan)::gear
    character(len=*), intent(in) :: filePath
    type(vector_array_real)::tmpNCOutPointList
    ! 初始化
    call FaceGearPairMachine_MachineInit_TAN(this,gear)
    !加工代码生成
    !粗切代码生成
    !call GenRoughModifyNCCoor_TAN(3,this%MachineWormModifyP,this%MachineWormModifyN,tmpNCOutPointList)
    !call ExportNCCode6AxisToFile_TAN(tmpNCOutPointList,[1,1,1,1,1,0],filePath//'RC.dat')
    call GenWormRoughNCCodeToFile_TAN(3,this%MachineWormModifyP,this%MachineWormModifyN,filePath//'RC.NC')
    !精切代码
    !正面
    call GenWormFineNCCodeToFile_TAN(this%MachineWormModifyP, gear%Niap,filePath//'FCP.NC')
    !负面
    call GenWormFineNCCodeToFile_TAN(this%MachineWormModifyN, gear%Niap,filePath//'FCN.NC')
    !外圆修整代码    
    call GenWormExCircleNCCodeToFile_TAN(Gear%ExCircleThetaIncr,Gear%WormModifySpeed, this%MachineWormModifyP%RollerRough, this%MachineWormModifyP%MachineWormObj,this%MachineWormModifyP%MachineModifyObj,filePath//'ECC.NC') 
    !!call GenFineModifyNCCoorForOneSide_TAN(this%MachineWormModifyP, gear%Niap, tmpNCOutPointList)
    !!call ExportNCCode6AxisToFile_TAN(tmpNCOutPointList,[1,1,1,1,1,0],filePath//'FCP.dat')
    !!负面
    !call GenFineModifyNCCoorForOneSide_TAN(this%MachineWormModifyN, gear%Niap, tmpNCOutPointList)
    !call ExportNCCode6AxisToFile_TAN(tmpNCOutPointList,[1,1,1,1,1,0],filePath//'FCN.dat')
    !外圆修整代码
    !call FGenExCircleModifyCoor_TAN(Gear%ExCircleThetaIncr, this%MachineWormModifyP%RollerRough, this%MachineWormModifyP%MachineWormObj,this%MachineWormModifyP%MachineModifyObj, tmpNCOutPointList)
    !call ExportNCCode6AxisToFile_TAN(tmpNCOutPointList,[1,1,1,1,1,0],filePath//'ECC.dat')
    !磨齿轮
    call MachineFaceGrind_Init_TAN(this%FaceGrindMachine, this%MachineWormModifyP, Gear%Z0)!可选是否加入误差参数
    !call GenGearGrindNCCoor_TAN(this%FaceGrindMachine, gear%GrindDepth, tmpNCOutPointList)
    call GenGearGrindNCCodeToFile_TAN(this%FaceGrindMachine, gear%StartDepth, gear%TargeDepth, gear%DepthIncr,gear%GrindSpeed,gear%GrindFeedSpeed,gear%CInit,&
        this%MachineWormModifyP%GearPair%Worm%N,&
        this%MachineWormModifyP%GearPair%FaceGear%Z2,&
        filePath//'FaceGrind.dat')
    !call ExportNCCode6AxisToFile_TAN(tmpNCOutPointList,[1,1,1,0,0,0],filePath//'FaceGrind.dat')
    
    !call machineWormCalculateTMeanToW(this%MachineWorm,TestMachineBase%Tf,TestMachineBase%T)
    end subroutine

    end module TAN_FaceGearMain