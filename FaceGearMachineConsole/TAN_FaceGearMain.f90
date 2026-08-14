
    module TAN_FaceGearMain 
    use TAN_FaceGearPair
    use TAN_FaceGear
    use TAN_MachineWorm
    use TAN_MachineModify
    use TAN_MachineWormModify
    use TAN_MachineFaceGrind
    use TAn_MachineWormExCircle
    use TAN_FaceGearTCA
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
        type(FaceGearTCA_Tan)::TCAObject!齿轮副TCA实例对象
    end type FaceGearMain_Tan
    contains
    !对象初始化
    !只初始化理论部分
    subroutine FaceGearPairMachine_ThoeryInit_TAN(this,InGearPairPara)
        implicit none
        type(FaceGearMain_Tan),intent(inout)::this
        type(FaceGearPairInput_Tan)::InGearPairPara
        real,allocatable::pTmpWormZLimit(:)
        integer::tmpSideNotation
        !real,allocatable::pTmpThetaG2(:)
        !基本齿面
        tmpSideNotation=InGearPairPara%SideNotation
        InGearPairPara%SideNotation=1
        call this%GearSideP%DefinePara(InGearPairPara)
        !write(6,*)  this%GearSideP%Worm%CutPara%ItgCoef
        
        !call this%GearSideP%GenBasicFace(InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount)
        InGearPairPara%SideNotation=-1
        call this%GearSideN%DefinePara(InGearPairPara)
        !write(6,*)  this%GearSideP%Worm%CutPara%ItgCoef
        !是否手动设定蜗杆修整参数
        if (InGearPairPara%IsSetWormModifyPara==1) then
            this%GearSideP%Worm%CutPara%ItgCoef(1)=InGearPairPara%A0P
            this%GearSideP%Worm%CutPara%ItgCoef(2)=InGearPairPara%A1P
            this%GearSideP%Worm%CutPara%ItgCoef(3)=InGearPairPara%A2P
            this%GearSideN%Worm%CutPara%ItgCoef(1)=InGearPairPara%A0N
            this%GearSideN%Worm%CutPara%ItgCoef(2)=InGearPairPara%A1N
            this%GearSideN%Worm%CutPara%ItgCoef(3)=InGearPairPara%A2N
            call GenFaceGearPairBasicFace_Tan(this%GearSideP,InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount,1)
            call GenFaceGearPairBasicFace_Tan(this%GearSideN,InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount,1)
        else
            call GenFaceGearPairBasicFace_Tan(this%GearSideP,InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount)
            call GenFaceGearPairBasicFace_Tan(this%GearSideN,InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount)
        end if
        !write(6,*)  this%GearSideP%Worm%CutPara%ItgCoef
        !write(6,*)  this%GearSideN%Worm%CutPara%ItgCoef
        !蜗杆最小厚度
        allocate(pTmpWormZLimit(4))
        call GetTheoryThetaG2RangeInterp_TAN(this%GearSideP%FaceGear,OutOptWormZRange=pTmpWormZLimit(1:2))
        call GetTheoryThetaG2RangeInterp_TAN(this%GearSideN%FaceGear,OutOptWormZRange=pTmpWormZLimit(3:4))   
        InGearPairPara%WormMinWidth=MaxVal(pTmpWormZLimit(1:4))-MinVal(pTmpWormZLimit(1:4))+1.0
        deallocate(pTmpWormZLimit)
        !call this%GearSideN%GenBasicFace(InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount)
        !生成初步的蜗杆面
        !call GenFaceGearPairWormSurf_Tan(InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount,this%GearSideP)
        !call GenFaceGearPairWormSurf_Tan(InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount,this%GearSideN)
        
        !!修形齿面
        !call GenModifyFaceSurfByInternalRH_Tan(InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,this%GearSideP%FaceGear)
        !call GenModifyFaceSurfByInternalRH_Tan(InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,this%GearSideN%FaceGear)
        !!蜗杆参数反调
        !call GetWormProfileCutPara_Tan(this%GearSideP%InvGear,this%GearSideP%Worm,this%GearSideP%Worm%CutPara)
        !call GetWormProfileCutPara_Tan(this%GearSideN%InvGear,this%GearSideN%Worm,this%GearSideN%Worm%CutPara)

        
        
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
    call GenInterpDevMeasureRH_TAN(InDeltaRIn,InDeltaROut,InHDeltaGen,InHDeltaDing,InB1,InH1,InB2,InH2,InRCount,InHCount, InObj%GearSideP%FaceGear,pTmpRHTable,1)!生成插值测量表格，也在这里分配RH内存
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
    type(FaceMachineDev_TAN)::TmpMachineDev
    type(vector_array_real)::tmpNCOutPointList
    ! 初始化
    call FaceGearPairMachine_MachineInit_TAN(this,gear)
    !加工代码生成
    !外圆修整代码    
    call GenWormExCircleNCCodeToFile_TAN(Gear%ExCircleThetaIncr,Gear%WormModifySpeed, this%MachineWormModifyP%RollerRough, this%MachineWormModifyP%MachineWormObj,this%MachineWormModifyP%MachineModifyObj,filePath//'ECC.NC') 
    !粗切代码生成
    call GenWormRoughNCCodeToFile_TAN(3,this%MachineWormModifyP,this%MachineWormModifyN,filePath//'RC.NC')
    !精切代码
    !正面
    call GenWormFineNCCodeToFile_TAN(this%MachineWormModifyP, gear%Niap,filePath//'FCP.NC')
    !负面
    call GenWormFineNCCodeToFile_TAN(this%MachineWormModifyN, gear%Niap,filePath//'FCN.NC')

    if(abs(gear%UYOffset)>0.001 .or. abs(gear%UZOffset)>0.001) then
        TmpMachineDev%ThetaCX=0
        TmpMachineDev%CUX=0
        TmpMachineDev%CUY=0
        TmpMachineDev%CUZ=0
        TmpMachineDev%betaCorrect=0
        TmpMachineDev%CUY=gear%UYOffset
        TmpMachineDev%CUX=gear%UZOffset
        call MachineFaceGrind_Init_TAN(this%FaceGrindMachine, this%MachineWormModifyP, Gear%Z0,InMachineDev=TmpMachineDev)!可选是否加入误差参数
    else
        call MachineFaceGrind_Init_TAN(this%FaceGrindMachine, this%MachineWormModifyP, Gear%Z0)!可选是否加入误差参数
    end if    
    !call GenGearGrindNCCoor_TAN(this%FaceGrindMachine, gear%GrindDepth, tmpNCOutPointList)
    call GenGearGrindNCCodeToFile_TAN(this%FaceGrindMachine, gear%StartDepth, gear%TargeDepth, gear%DepthIncr,gear%GrindSpeed,gear%GrindFeedSpeed,gear%CInit,&
        this%MachineWormModifyP%GearPair%Worm%N,&
        this%MachineWormModifyP%GearPair%FaceGear%Z2,&
        filePath//'FaceGrind.dat')
    !生成机床对刀坐标
    call GenMachineReferPointCoor_TAN(this,gear,gear%ReferPointX,gear%ReferPointY)
    

    return
    end subroutine
    ! 用手动输入调整量生成齿轮副精修代码，未编写
    
    ! 用手动输入机床补偿量生成加工代码，未编写

    
    ! 生成齿轮副理论测量代码
    !InOptIsCalGear是否重新计算齿轮参数，默认计算
    subroutine GenGearPairMachiningMeasureCode_TAN(this,gear,filePath,InIsCalGear)
        implicit none
        type(FaceGearMain_Tan),intent(inout)::this
        type(FaceGearPairInput_Tan)::gear
        character(len=*), intent(in) :: filePath
        integer,optional:: InIsCalGear!默认为1,需要重新计算齿轮参数
        integer::TmpIsCalGear
        !real,allocatable::pTmpRHTable(:,:,:),pTmpMeasureSurfP(:,:,:),pTmpMeasureSurfN(:,:,:)
        if (present(InIsCalGear)) then
            TmpIsCalGear=InIsCalGear
        else
            TmpIsCalGear=1
        end if
        if (TmpIsCalGear==1) then
            call FaceGearPairMachine_ThoeryInit_TAN(this,gear)
        end if
        !基本几何参数导出
        call ExportKLGearMeasureBasicGeometryFile_TAN(this%GearSideP%FaceGear,filePath//'geomgear.dat')
        call GenAndExportKLGearMeasurePointCloudFileForModify_TAN(gear%DeltaRIn,gear%DeltaROut,gear%HDeltaGen,gear%HDeltaDing,gear%B1,gear%H1,gear%B2,gear%H2,gear%MeasureRCount,gear%MeasureHCount, this%GearSideP%FaceGear,filePath//'sollmes3.dat')
        call  GenAndExportKLGearMeasurePointCloudFileForModify_TAN(gear%DeltaRIn,gear%DeltaROut,gear%HDeltaGen,gear%HDeltaDing,gear%B1,gear%H1,gear%B2,gear%H2,gear%MeasureRCount,gear%MeasureHCount, this%GearSideN%FaceGear,filePath//'sollmes4.dat')
        return
    end subroutine GenGearPairMachiningMeasureCode_TAN
    !导入测量坐标并计算机床原点偏差
    !InFilePath读入文件目录
    !OutFilePath输出文件目录
    !可选输入参数，InIsRegenerateNCCode是否重新生成加工代码，默认不生成
    !InIsCalGear是否重新计算齿轮参数，默认计算
    subroutine ImportMeasureDataAndCalDev_TAN(this,gear,InFilePath,OutFilePath,OutErrorCode,InIsRegenerateNCCode,InIsCalGear)
        implicit none
        type(FaceGearMain_Tan),intent(inout)::this
        type(FaceGearPairInput_Tan)::gear
        character(len=*), intent(in) :: InFilePath
        character(len=*), intent(in) :: OutFilePath
        integer:: OutErrorCode
        integer,optional:: InIsCalGear,InIsRegenerateNCCode!默认为1,需要重新计算齿轮参数
        integer::TmpIsCalGear,TmpIsRegenerateNCCode
        real,allocatable::pTmpErrorVector1(:),pTmpErrorVector2(:),pTmpErrorVector(:)
        integer::TmpSingleFacePointCount1,TmpSingleFacePointCount2
        type(FaceCutPara_TAN)::TmpFaceCutPara
        type(FaceMachineDev_TAN)::TmpMachineDev

        if (present(InIsCalGear)) then
            TmpIsCalGear=InIsCalGear
        else
            TmpIsCalGear=1
        end if
        if (present(InIsRegenerateNCCode)) then
            TmpIsRegenerateNCCode=InIsRegenerateNCCode
        else
            TmpIsRegenerateNCCode=0
        end if
        if (TmpIsCalGear==1) then
            call FaceGearPairMachine_ThoeryInit_TAN(this,gear)
        end if
        !读取测点数据,如果要反调齿面就要生成偏差齿面
        if (TmpIsRegenerateNCCode==1) then
            call ImportKLGearMeasurePointCloudFileObj_TAN(InFilePath//'istmess3.dat',gear%MeasureRCount,gear%MeasureHCount,pTmpErrorVector1,OutErrorCode,this%GearSideP%FaceGear%DevSurf)
        else
            call ImportKLGearMeasurePointCloudFileObj_TAN(InFilePath//'istmess3.dat',gear%MeasureRCount,gear%MeasureHCount,pTmpErrorVector1,OutErrorCode)
        end if
        if (OutErrorCode==1) then
            return
        end if
        TmpSingleFacePointCount1=size(pTmpErrorVector1)
        if (TmpIsRegenerateNCCode==1) then
            call ImportKLGearMeasurePointCloudFileObj_TAN(InFilePath//'istmess4.dat',gear%MeasureRCount,gear%MeasureHCount,pTmpErrorVector2,OutErrorCode,this%GearSideN%FaceGear%DevSurf)
        else
            call ImportKLGearMeasurePointCloudFileObj_TAN(InFilePath//'istmess4.dat',gear%MeasureRCount,gear%MeasureHCount,pTmpErrorVector2,OutErrorCode)
        end if
        if (OutErrorCode==1) then
            return
        end if
        !call  ExportUGSurfPoint(this%GearSideP%FaceGear%DevSurf%SurfCoef(:,1::2,1::2),OutFilePath//'MeasurfSurfP.dat')
        !call  ExportUGSurfPoint(this%GearSideN%FaceGear%DevSurf%SurfCoef(:,1::2,1::2),OutFilePath//'MeasurfSurfN.dat')
        TmpSingleFacePointCount2=size(pTmpErrorVector2)
        allocate(pTmpErrorVector(TmpSingleFacePointCount1+TmpSingleFacePointCount2))  ! Fixed allocation syntax
        pTmpErrorVector(1:TmpSingleFacePointCount1)=pTmpErrorVector1
        pTmpErrorVector((TmpSingleFacePointCount1+1):(TmpSingleFacePointCount1+TmpSingleFacePointCount2))=pTmpErrorVector2  ! Corrected the indexing here
        !得到机床原点偏差量
        call CalOriginDevByTwoSideInterp_Tan(gear%DeltaRIn,gear%DeltaROut,gear%HDeltaGen,gear%HDeltaDing,gear%B1,gear%H1,gear%B2,gear%H2,gear%MeasureRCount,gear%MeasureHCount, pTmpErrorVector,this,TmpMachineDev)
        !重新生成加工代码
        !得到偏差齿面,生成RH网络,重新生成数控代码
        if(TmpIsRegenerateNCCode==1) then
            if (gear%IsSetWormModifyPara==0) then
                call GetWormProfileCutParaByFaceToothCorrect_TAN(this%GearSideP%FaceGear%DevSurf, TmpMachineDev, this%GearSideP%FaceGear,this%GearSideP%Worm,this%GearSideP%Worm%CutPara,this%GearSideP%Worm%CutPara)
                call GetWormProfileCutParaByFaceToothCorrect_TAN(this%GearSideN%FaceGear%DevSurf, TmpMachineDev, this%GearSideN%FaceGear,this%GearSideN%Worm,this%GearSideN%Worm%CutPara,this%GearSideN%Worm%CutPara)
            else
                !第一面修整
                call TmpFaceCutPara%init(1.0)
                TmpFaceCutPara%ItgCoef(1)=gear%A0P
                TmpFaceCutPara%ItgCoef(2)=gear%A1P
                TmpFaceCutPara%ItgCoef(3)=gear%A2P
                call GetWormProfileCutParaByFaceToothCorrect_TAN(this%GearSideP%FaceGear%DevSurf, TmpMachineDev, this%GearSideP%FaceGear,this%GearSideP%Worm,TmpFaceCutPara,this%GearSideP%Worm%CutPara)
                gear%A0P=this%GearSideP%Worm%CutPara%ItgCoef(1)
                gear%A1P=this%GearSideP%Worm%CutPara%ItgCoef(2)
                gear%A2P=this%GearSideP%Worm%CutPara%ItgCoef(3)
                !第二面修整
                TmpFaceCutPara%ItgCoef(1)=gear%A0N
                TmpFaceCutPara%ItgCoef(2)=gear%A1N
                TmpFaceCutPara%ItgCoef(3)=gear%A2N
                call GetWormProfileCutParaByFaceToothCorrect_TAN(this%GearSideN%FaceGear%DevSurf, TmpMachineDev, this%GearSideN%FaceGear,this%GearSideN%Worm,TmpFaceCutPara,this%GearSideN%Worm%CutPara)
                gear%A0N=this%GearSideN%Worm%CutPara%ItgCoef(1)
                gear%A1N=this%GearSideN%Worm%CutPara%ItgCoef(2)
                gear%A2N=this%GearSideN%Worm%CutPara%ItgCoef(3)
            end if            
            !精切代码
            !正面
            call GenWormFineNCCodeToFile_TAN(this%MachineWormModifyP, gear%Niap,OutFilePath//'FCP.NC')
            !负面
            call GenWormFineNCCodeToFile_TAN(this%MachineWormModifyN, gear%Niap,OutFilePath//'FCN.NC')
            !外圆修整代码    
            call GenWormExCircleNCCodeToFile_TAN(Gear%ExCircleThetaIncr,Gear%WormModifySpeed, this%MachineWormModifyP%RollerRough, this%MachineWormModifyP%MachineWormObj,this%MachineWormModifyP%MachineModifyObj,OutFilePath//'ECC.NC') 
        end if
        !call MachineFaceGrind_FGetFaceToothMachineCoorAtAFaceR_TAN(this%FaceGrindMachine,-(this%GearSideP%FaceGear%RMean), 0., TmpMachineCoor)
        !磨齿轮
        !call GenMachineReferPointCoor_TAN(this,gear,gear%ReferPointX,gear%ReferPointY)
        !应该要将误差反向才是补偿误差
        TmpMachineDev%ThetaCX=-TmpMachineDev%ThetaCX
        TmpMachineDev%CUX=-TmpMachineDev%CUX
        TmpMachineDev%CUY=-TmpMachineDev%CUY
        TmpMachineDev%CUZ=-TmpMachineDev%CUZ
        TmpMachineDev%betaCorrect=-TmpMachineDev%betaCorrect
        gear%UYOffset=TmpMachineDev%CUY
        gear%UZOffset=TmpMachineDev%CUX
        call MachineFaceGrind_Init_TAN(this%FaceGrindMachine, this%MachineWormModifyP, Gear%Z0,InMachineDev=TmpMachineDev)!可选是否加入误差参数
        call GenGearGrindNCCodeToFile_TAN(this%FaceGrindMachine, gear%StartDepth, gear%TargeDepth, gear%DepthIncr,gear%GrindSpeed,gear%GrindFeedSpeed,gear%CInit,&
            this%MachineWormModifyP%GearPair%Worm%N,&
            this%MachineWormModifyP%GearPair%FaceGear%Z2,&
            OutFilePath//'FaceGrind.dat')
        !生成机床对刀坐标
        call GenMachineReferPointCoor_TAN(this,gear,gear%ReferPointX,gear%ReferPointY)
        deallocate(pTmpErrorVector1)
        deallocate(pTmpErrorVector2)
        deallocate(pTmpErrorVector)
        !deallocate(this%pTmpErrorVector)        
    end subroutine ImportMeasureDataAndCalDev_TAN
    !生成对刀点坐标
    subroutine GenMachineReferPointCoor_TAN(this,gear,OutReferX,OutReferY)
    implicit none
    type(FaceGearMain_Tan),intent(in)::this
    type(FaceGearPairInput_Tan), intent(in) :: gear
    real::OutReferX, OutReferY
    real,allocatable::TmpMachineCoor(:)
    allocate(TmpMachineCoor(4))
    call MachineFaceGrind_FGetFaceToothMachineCoorAtAFaceR_TAN(this%FaceGrindMachine, -this%GearSideP%FaceGear%RMean, 0., TmpMachineCoor)
    OutReferX=TmpMachineCoor(1)
    OutReferY=TmpMachineCoor(2)
    !gear%ReferPointX=TmpMachineCoor(1) !参考点X坐标，输出
    !gear%ReferPointY=TmpMachineCoor(2) !参考点Y坐标，输出
    deallocate(TmpMachineCoor)
    end subroutine GenMachineReferPointCoor_TAN
    
    
    
    !TCA函数接口
    !EaseOff曲面
    subroutine GenGearPairEaseOffData_TAN(this,InGearPairPara,filePath)
    implicit none
        type(FaceGearMain_Tan),intent(inout)::this
        type(FaceGearPairInput_Tan)::InGearPairPara
        character(len=*), intent(in) :: filePath
        integer::tmpSideNotation
        real,allocatable::ptmpStorage(:)
        !基本齿面
        allocate(ptmpStorage(3))
        ptmpStorage(1)=InGearPairPara%VOffset
        ptmpStorage(2)=InGearPairPara%HOffset
        ptmpStorage(3)=InGearPairPara%JOffset
        InGearPairPara%VOffset =0d0
        InGearPairPara%HOffset =0d0
        InGearPairPara%JOffset =0d0
        tmpSideNotation=InGearPairPara%SideNotation
        InGearPairPara%SideNotation=1
        !初始化原始齿面数据
        call FaceGearPairMachine_ThoeryInit_TAN(this,InGearPairPara)
        call this%TCAObject%init()
        !生成TCA分析模型所需的两个齿面，注意这里是修形后的齿面
        call FaceGearTCA_GetFaceGearSurf_TAN(this%TCAObject,InGearPairPara,this%GearSideP%FaceGear%ModifySurf,InGearPairPara%HOffset)
        call GenAndExportFaceGearEaseOffSurfByObj_TAN(this%TCAObject,filePath//'EaseOffFaceP\')
        InGearPairPara%SideNotation=-1
        call FaceGearPairMachine_ThoeryInit_TAN(this,InGearPairPara)
        call this%TCAObject%init()
        call FaceGearTCA_GetFaceGearSurf_TAN(this%TCAObject,InGearPairPara,this%GearSideN%FaceGear%ModifySurf,InGearPairPara%HOffset)
        call GenAndExportFaceGearEaseOffSurfByObj_TAN(this%TCAObject,filePath//'EaseOffFaceN\')
        InGearPairPara%SideNotation=tmpSideNotation
        InGearPairPara%VOffset =ptmpStorage(1)
        InGearPairPara%HOffset =ptmpStorage(2)
        InGearPairPara%JOffset =ptmpStorage(3)
        deallocate(ptmpStorage)
        !
        !
        !
        !gear%SideNotation=tmpSideNotation
        !
        !!生成TCA分析模型所需的两个齿面，注意这里是修形后的齿面
        !call FaceGearTCA_GetFaceGearSurf_TAN(this%TCAObject,gear,this%GearSideP%FaceGear%ModifySurf,gear%HOffset)
        !
        !!生成渐开线齿面，这里是标准齿面，后续要添加修形渐开线齿面
        !call FaceGearTCA_GetInvGearSurf_TAN(this%TCAObject,gear,this%GearSideP%FaceGear%RMean)
        !call ExportUGSurfPoint(this%TCAObject%InvGearSurf%SurfCoef(:,1::2,1::2),filePath//'TCAInvSurfP.dat')
        !call ExportUGSurfPoint(this%TCAObject%ModifyFaceSurf%SurfCoef(:,1::2,1::2),filePath//'TCAFaceSurfP.dat')
        

    return
    end subroutine GenGearPairEaseOffData_TAN
    
    subroutine GenGearPairTCAData_TAN(this,gear,filePath)
    implicit none
        type(FaceGearMain_Tan),intent(inout)::this
        type(FaceGearPairInput_Tan)::gear
        character(len=*), intent(in) :: filePath
        integer::tmpSideNotation
        real,allocatable::pTmpTCADataTable(:,:)
        tmpSideNotation=gear%SideNotation
        !初始化原始齿面数据
        gear%SideNotation=1
        call FaceGearPairMachine_ThoeryInit_TAN(this,gear)        
        !第1面
        call this%TCAObject%init()
        !生成TCA分析模型所需的两个齿面，注意这里是修形后的齿面
        call FaceGearTCA_GetFaceGearSurf_TAN(this%TCAObject,gear,this%GearSideP%FaceGear%ModifySurf,gear%HOffset)
        !生成渐开线齿面，这里是标准齿面，后续要添加修形渐开线齿面
        call FaceGearTCA_GetInvGearSurf_TAN(this%TCAObject,gear,this%GearSideP%FaceGear%RMean)
        call ExportUGSurfPoint(this%TCAObject%InvGearSurf%SurfCoef(:,1::2,1::2),filePath//'TCAInvSurfP.dat')
        call ExportUGSurfPoint(this%TCAObject%ModifyFaceSurf%SurfCoef(:,1::2,1::2),filePath//'TCAFaceSurfP.dat')
        !传动误差和接触区综合函数
        call GenMajorAxisAndTransErrorData_TAN(this%TCAObject,21,[1,1],pTmpTCADataTable)
        call ExportMatrixToFile_Tan(pTmpTCADataTable,filePath//'TCAAngTransErrorContPointMajorAxisPointP.dat',1)
        deallocate(pTmpTCADataTable)
        !第2面
        gear%SideNotation=-1
        call this%TCAObject%init()
        !生成TCA分析模型所需的两个齿面，注意这里是修形后的齿面
        call FaceGearTCA_GetFaceGearSurf_TAN(this%TCAObject,gear,this%GearSideN%FaceGear%ModifySurf,gear%HOffset)
        !生成渐开线齿面，这里是标准齿面，后续要添加修形渐开线齿面
        call FaceGearTCA_GetInvGearSurf_TAN(this%TCAObject,gear,this%GearSideN%FaceGear%RMean)
        call ExportUGSurfPoint(this%TCAObject%InvGearSurf%SurfCoef(:,1::2,1::2),filePath//'TCAInvSurfN.dat')
        call ExportUGSurfPoint(this%TCAObject%ModifyFaceSurf%SurfCoef(:,1::2,1::2),filePath//'TCAFaceSurfN.dat')
        !传动误差和接触区综合函数
        call GenMajorAxisAndTransErrorData_TAN(this%TCAObject,21,[-1,-1],pTmpTCADataTable)
        call ExportMatrixToFile_Tan(pTmpTCADataTable,filePath//'TCAAngTransErrorContPointMajorAxisPointN.dat',1)
        deallocate(pTmpTCADataTable)
        gear%SideNotation=tmpSideNotation

    return
    end subroutine GenGearPairTCAData_TAN

    end module TAN_FaceGearMain