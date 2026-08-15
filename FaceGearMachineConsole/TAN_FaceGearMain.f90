
    module TAN_FaceGearMain 
    use TAN_FaceGearPair
    use TAN_FaceGear
    use TAN_MachineWorm
    use TAN_MachineModify
    use TAN_MachineWormModify
    use TAN_MachineFaceGrind
    use TAn_MachineWormExCircle
    use TAN_FaceGearTCA
    use HC_NewAddedParam
    implicit none
    type::FaceGearMain_Tan
        type(FaceGearPair_TAN)::GearSideP!Z���������
        type(FaceGearPair_TAN)::GearSideN!Z�Ḻ�����
        type(FaceMachineDev_TAN)::MachineDev!��������ϵ���
        type(MachineWorm_TAN)::MachineWorm!�ϸ˻�������
        type(MachineBase_Tan)::MachineBase!������������
        type(MachineModify_TAN)::MachineModify!������������ģ��
        type(MachineWormModify_TAN)::MachineWormModifyP,MachineWormModifyN!�ϸ�����ģ��
        TYPE(MachineFaceGrind_TAN)::FaceGrindMachine!�����ĥ��ģ��
        type(FaceGearTCA_Tan)::TCAObject!���ָ�TCAʵ������
    end type FaceGearMain_Tan
    contains
    !�����ʼ��
    !ֻ��ʼ�����۲���
    subroutine FaceGearPairMachine_ThoeryInit_TAN(this,InGearPairPara,InNewParam)
        implicit none
        type(FaceGearMain_Tan),intent(inout)::this
        type(FaceGearPairInput_Tan)::InGearPairPara
        type(HC_NewParam_Tan),intent(in)::InNewParam
        real,allocatable::pTmpWormZLimit(:)
        integer::tmpSideNotation
        !real,allocatable::pTmpThetaG2(:)
        !��������
        tmpSideNotation=InGearPairPara%SideNotation
        InGearPairPara%SideNotation=1
        call this%GearSideP%DefinePara(InGearPairPara)
        !write(6,*)  this%GearSideP%Worm%CutPara%ItgCoef
        
        !call this%GearSideP%GenBasicFace(InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount)
        InGearPairPara%SideNotation=-1
        call this%GearSideN%DefinePara(InGearPairPara)
        !write(6,*)  this%GearSideP%Worm%CutPara%ItgCoef
        !�Ƿ��ֶ��趨�ϸ���������
        if (InGearPairPara%IsSetWormModifyPara==1) then
            this%GearSideP%Worm%CutPara%ItgCoef(1)=InGearPairPara%A0P
            this%GearSideP%Worm%CutPara%ItgCoef(2)=InGearPairPara%A1P
            this%GearSideP%Worm%CutPara%ItgCoef(3)=InGearPairPara%A2P
            this%GearSideN%Worm%CutPara%ItgCoef(1)=InGearPairPara%A0N
            this%GearSideN%Worm%CutPara%ItgCoef(2)=InGearPairPara%A1N
            this%GearSideN%Worm%CutPara%ItgCoef(3)=InGearPairPara%A2N
            call GenFaceGearPairBasicFace_Tan(this%GearSideP,InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount,InNewParam,1)
            call GenFaceGearPairBasicFace_Tan(this%GearSideN,InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount,InNewParam,1)
        else
            call GenFaceGearPairBasicFace_Tan(this%GearSideP,InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount,InNewParam)
            call GenFaceGearPairBasicFace_Tan(this%GearSideN,InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount,InNewParam)
        end if
        !write(6,*)  this%GearSideP%Worm%CutPara%ItgCoef
        !write(6,*)  this%GearSideN%Worm%CutPara%ItgCoef
        !�ϸ���С���
        allocate(pTmpWormZLimit(4))
        call GetTheoryThetaG2RangeInterp_TAN(this%GearSideP%FaceGear,OutOptWormZRange=pTmpWormZLimit(1:2))
        call GetTheoryThetaG2RangeInterp_TAN(this%GearSideN%FaceGear,OutOptWormZRange=pTmpWormZLimit(3:4))   
        InGearPairPara%WormMinWidth=MaxVal(pTmpWormZLimit(1:4))-MinVal(pTmpWormZLimit(1:4))+1.0
        deallocate(pTmpWormZLimit)
        !call this%GearSideN%GenBasicFace(InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount)
        !���ɳ������ϸ���
        !call GenFaceGearPairWormSurf_Tan(InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount,this%GearSideP)
        !call GenFaceGearPairWormSurf_Tan(InGearPairPara%TheoryWormRowCount,InGearPairPara%TheoryWormColCount,this%GearSideN)
        
        !!���γ���
        !call GenModifyFaceSurfByInternalRH_Tan(InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,this%GearSideP%FaceGear)
        !call GenModifyFaceSurfByInternalRH_Tan(InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,this%GearSideN%FaceGear)
        !!�ϸ˲�������
        !call GetWormProfileCutPara_Tan(this%GearSideP%InvGear,this%GearSideP%Worm,this%GearSideP%Worm%CutPara)
        !call GetWormProfileCutPara_Tan(this%GearSideN%InvGear,this%GearSideN%Worm,this%GearSideN%Worm%CutPara)

        
        
        !allocate(pTmpThetaG2(4))
        !call GetTheoryThetaG2RangeByTAndR_TAN(this%GearSideP%FaceGear,pTmpThetaG2)
        !
        !
        !call GenTheoryRollerWormSurfByThetaG2AndH_Tan(tmpThetaG2Min,tmpThetaG2Max,101,-OutFaceGear%InvGear%hf1,OutFaceGear%InvGear%ha1,61,OutFaceGear%Worm,OutFaceGear%Worm)
        
        !!���ݷ��������������ɻ�������
        !call this%GearSideP%GenBasicFace()
        !call this%GearSideN%GenBasicFace()
        !��ԭ��ʼ����
        InGearPairPara%SideNotation=tmpSideNotation
        !deallocate(pTmpThetaG2)
    return
    end subroutine
    !��ʼ���ӹ�����
    subroutine FaceGearPairMachine_MachineInit_TAN(this,gear,InNewParam)
        implicit none
        type(FaceGearMain_Tan),intent(inout)::this
        type(FaceGearPairInput_Tan)::gear
        type(HC_NewParam_Tan),intent(in)::InNewParam
        type(FaceRoller_TAN)::tmpRoller
        ! ��ʼ��
        call FaceGearPairMachine_ThoeryInit_TAN(this,gear,InNewParam)
        ! ����ע�ⲹ��ӹ��������������ݣ�Ҳ����
        !call GetWormProfileCutPara_Tan(TestMachine%GearSideN%InvGear,TestMachine%GearSideN%Worm,testCutParaN)
        !call GetWormProfileCutPara_Tan(TestMachine%GearSideP%InvGear,TestMachine%GearSideP%Worm,testCutParaP)    
        !�����ӹ����������ʼ��
        call this%MachineBase%init(gear%ypw, gear%ycw, gear%zbd, gear%transsp, gear%xbc, gear%t, gear%tf, gear%deltaac, gear%deltaab)
        call this%MachineWorm%init(gear%Dwa0, gear%DaWorm, gear%Tw, gear%S, gear%DeltaDepthForCylinda, gear%OverCutLengthForCylinda, abs(this%GearSideP%Worm%XOffset))
        !�����ϸ˲�������
        call machineWormCalculateTMeanToW(this%MachineWorm,this%MachineBase%Tf,this%MachineBase%T)
        !�ϸ�ɰ����������,���������˶�ģ�ͳ�ʼ��
        call this%MachineModify%init(this%MachineBase,this%MachineWorm,this%GearSideP%Worm%Roller)
         ! ���£�ʹ���µĳ�ʼ������������ֻ��Ҫһ�����ֶ���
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
    
    
    
    !����ԭ��ƫ�����
    !ͨ�������������������ϵԭ��ƫ���׼����FGenSensitiveMatrixForTwoSide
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
    !�������εĲ�ֵ����������ԭ��ƫ��޶�Ӧmathematica����,InDevVector��õ�ƫ�����������ߣ����������
    subroutine CalOriginDevByTwoSideInterp_Tan(InDeltaRIn,InDeltaROut,InHDeltaGen,InHDeltaDing,InB1,InH1,InB2,InH2,InRCount,InHCount,InDevVector,InObj,OutDevObj)
    use TAN_BasicFunction
    use TAN_NumericAlgebra
    implicit none
    type(FaceGearMain_Tan)::InObj
    type(FaceMachineDev_TAN)::OutDevObj
    real::InDeltaRIn,InDeltaROut,InHDeltaGen,InHDeltaDing,InB1,InH1,InB2,InH2
    integer::InRCount,InHCount
    real::InDevVector(:)
    real,allocatable::pTmpRHTable(:,:,:)!��ʱ�洢��RH���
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
    !������RH���
    call GenInterpDevMeasureRH_TAN(InDeltaRIn,InDeltaROut,InHDeltaGen,InHDeltaDing,InB1,InH1,InB2,InH2,InRCount,InHCount, InObj%GearSideP%FaceGear,pTmpRHTable,1)!���ɲ�ֵ�������Ҳ���������RH�ڴ�
    !�ֱ���������������о���
    call GenSensitiveMatrixForOneSideInterp_TAN(pTmpRHTable,InObj%GearSideP%FaceGear,pTmpMatrix(1:Count1Side,:))
    call GenSensitiveMatrixForOneSideInterp_TAN(pTmpRHTable,InObj%GearSideN%FaceGear,pTmpMatrix((Count1Side+1):(2*Count1Side),:))
    !call PrintMatrixByDeviceNum_Tan(pTmpMatrix(1:Count1Side,:),6)
    !call PrintMatrixByDeviceNum_Tan(pTmpMatrix((Count1Side+1):(2*Count1Side),:),6)
    call SolveLinearEquByLeastSquare_Tan(pTmpMatrix,InDevVector,pTmpRoot(6:(5+DevCount)))
    !�������ĸ������ģ�Ͷ�Ӧ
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
    !�ӿں�������
    ! ���ɳ��ָ������
    subroutine GenGearPairSurfPoint_TAN(this,InGearPairPara,filePath,InNewParam,InOptIsExportWorm)
    implicit none
    type(FaceGearMain_Tan), intent(inout) :: this
    type(FaceGearPairInput_Tan) :: InGearPairPara
    type(HC_NewParam_Tan),intent(in)::InNewParam
    character(len=*), intent(in) :: filePath
    integer,optional:: InOptIsExportWorm
    call FaceGearPairMachine_ThoeryInit_TAN(this,InGearPairPara,InNewParam)
    !!���ɷ�������ϸ���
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
    
  
    
    ! ���ɳ��ָ����ۼӹ�����
    subroutine GenGearPairMachiningNCCode_TAN(this,gear,filePath,InNewParam)
    implicit none
    type(FaceGearMain_Tan),intent(inout)::this
    type(FaceGearPairInput_Tan)::gear
    type(HC_NewParam_Tan),intent(in)::InNewParam
    character(len=*), intent(in) :: filePath
    type(FaceMachineDev_TAN)::TmpMachineDev
    type(vector_array_real)::tmpNCOutPointList
    ! ��ʼ��
    call FaceGearPairMachine_MachineInit_TAN(this,gear,InNewParam)
    !�ӹ���������
    !��Բ��������    
    call GenWormExCircleNCCodeToFile_TAN(Gear%ExCircleThetaIncr,Gear%WormModifySpeed, this%MachineWormModifyP%RollerRough, this%MachineWormModifyP%MachineWormObj,this%MachineWormModifyP%MachineModifyObj,filePath//'ECC.NC') 
    !���д�������
    call GenWormRoughNCCodeToFile_TAN(3,this%MachineWormModifyP,this%MachineWormModifyN,filePath//'RC.NC')
    !���д���
    !����
    call GenWormFineNCCodeToFile_TAN(this%MachineWormModifyP, gear%Niap,filePath//'FCP.NC')
    !����
    call GenWormFineNCCodeToFile_TAN(this%MachineWormModifyN, gear%Niap,filePath//'FCN.NC')

    if(abs(gear%UYOffset)>0.001 .or. abs(gear%UZOffset)>0.001 .or. abs(InNewParam%lambda)>0.001) then
        TmpMachineDev%ThetaCX=InNewParam%lambda*degree  ! 绕 x 轴偏置角 λ（乘 degree 常量转弧度）
        TmpMachineDev%CUX=0
        TmpMachineDev%CUY=0
        TmpMachineDev%CUZ=0
        TmpMachineDev%betaCorrect=0
        TmpMachineDev%CUY=gear%UYOffset
        TmpMachineDev%CUX=gear%UZOffset
        call MachineFaceGrind_Init_TAN(this%FaceGrindMachine, this%MachineWormModifyP, Gear%Z0,InMachineDev=TmpMachineDev)!��ѡ�Ƿ����������
    else
        call MachineFaceGrind_Init_TAN(this%FaceGrindMachine, this%MachineWormModifyP, Gear%Z0)!��ѡ�Ƿ����������
    end if    
    !call GenGearGrindNCCoor_TAN(this%FaceGrindMachine, gear%GrindDepth, tmpNCOutPointList)
    call GenGearGrindNCCodeToFile_TAN(this%FaceGrindMachine, gear%StartDepth, gear%TargeDepth, gear%DepthIncr,gear%GrindSpeed,gear%GrindFeedSpeed,gear%CInit,&
        this%MachineWormModifyP%GearPair%Worm%N,&
        this%MachineWormModifyP%GearPair%FaceGear%Z2,&
        filePath//'FaceGrind.dat')
    !���ɻ����Ե�����
    call GenMachineReferPointCoor_TAN(this,gear,gear%ReferPointX,gear%ReferPointY)
    

    return
    end subroutine
    ! ���ֶ�������������ɳ��ָ����޴��룬δ��д
    
    ! ���ֶ�����������������ɼӹ����룬δ��д

    
    ! ���ɳ��ָ����۲�������
    !InOptIsCalGear�Ƿ����¼�����ֲ�����Ĭ�ϼ���
    subroutine GenGearPairMachiningMeasureCode_TAN(this,gear,filePath,InNewParam,InIsCalGear)
        implicit none
        type(FaceGearMain_Tan),intent(inout)::this
        type(FaceGearPairInput_Tan)::gear
        type(HC_NewParam_Tan),intent(in)::InNewParam
        character(len=*), intent(in) :: filePath
        integer,optional:: InIsCalGear!Ĭ��Ϊ1,��Ҫ���¼�����ֲ���
        integer::TmpIsCalGear
        !real,allocatable::pTmpRHTable(:,:,:),pTmpMeasureSurfP(:,:,:),pTmpMeasureSurfN(:,:,:)
        if (present(InIsCalGear)) then
            TmpIsCalGear=InIsCalGear
        else
            TmpIsCalGear=1
        end if
        if (TmpIsCalGear==1) then
            call FaceGearPairMachine_ThoeryInit_TAN(this,gear,InNewParam)
        end if
        !�������β�������
        call ExportKLGearMeasureBasicGeometryFile_TAN(this%GearSideP%FaceGear,filePath//'geomgear.dat')
        call GenAndExportKLGearMeasurePointCloudFileForModify_TAN(gear%DeltaRIn,gear%DeltaROut,gear%HDeltaGen,gear%HDeltaDing,gear%B1,gear%H1,gear%B2,gear%H2,gear%MeasureRCount,gear%MeasureHCount, this%GearSideP%FaceGear,filePath//'sollmes3.dat')
        call  GenAndExportKLGearMeasurePointCloudFileForModify_TAN(gear%DeltaRIn,gear%DeltaROut,gear%HDeltaGen,gear%HDeltaDing,gear%B1,gear%H1,gear%B2,gear%H2,gear%MeasureRCount,gear%MeasureHCount, this%GearSideN%FaceGear,filePath//'sollmes4.dat')
        return
    end subroutine GenGearPairMachiningMeasureCode_TAN
    !����������겢�������ԭ��ƫ��
    !InFilePath�����ļ�Ŀ¼
    !OutFilePath����ļ�Ŀ¼
    !��ѡ���������InIsRegenerateNCCode�Ƿ��������ɼӹ����룬Ĭ�ϲ�����
    !InIsCalGear�Ƿ����¼�����ֲ�����Ĭ�ϼ���
    subroutine ImportMeasureDataAndCalDev_TAN(this,gear,InFilePath,OutFilePath,OutErrorCode,InNewParam,InIsRegenerateNCCode,InIsCalGear)
        implicit none
        type(FaceGearMain_Tan),intent(inout)::this
        type(FaceGearPairInput_Tan)::gear
        type(HC_NewParam_Tan),intent(in)::InNewParam
        character(len=*), intent(in) :: InFilePath
        character(len=*), intent(in) :: OutFilePath
        integer:: OutErrorCode
        integer,optional:: InIsCalGear,InIsRegenerateNCCode!Ĭ��Ϊ1,��Ҫ���¼�����ֲ���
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
            call FaceGearPairMachine_ThoeryInit_TAN(this,gear,InNewParam)
        end if
        !��ȡ�������,���Ҫ���������Ҫ����ƫ�����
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
        !�õ�����ԭ��ƫ����
        call CalOriginDevByTwoSideInterp_Tan(gear%DeltaRIn,gear%DeltaROut,gear%HDeltaGen,gear%HDeltaDing,gear%B1,gear%H1,gear%B2,gear%H2,gear%MeasureRCount,gear%MeasureHCount, pTmpErrorVector,this,TmpMachineDev)
        !�������ɼӹ�����
        !�õ�ƫ�����,����RH����,�����������ش���
        if(TmpIsRegenerateNCCode==1) then
            if (gear%IsSetWormModifyPara==0) then
                call GetWormProfileCutParaByFaceToothCorrect_TAN(this%GearSideP%FaceGear%DevSurf, TmpMachineDev, this%GearSideP%FaceGear,this%GearSideP%Worm,this%GearSideP%Worm%CutPara,this%GearSideP%Worm%CutPara)
                call GetWormProfileCutParaByFaceToothCorrect_TAN(this%GearSideN%FaceGear%DevSurf, TmpMachineDev, this%GearSideN%FaceGear,this%GearSideN%Worm,this%GearSideN%Worm%CutPara,this%GearSideN%Worm%CutPara)
            else
                !��һ������
                call TmpFaceCutPara%init(1.0)
                TmpFaceCutPara%ItgCoef(1)=gear%A0P
                TmpFaceCutPara%ItgCoef(2)=gear%A1P
                TmpFaceCutPara%ItgCoef(3)=gear%A2P
                call GetWormProfileCutParaByFaceToothCorrect_TAN(this%GearSideP%FaceGear%DevSurf, TmpMachineDev, this%GearSideP%FaceGear,this%GearSideP%Worm,TmpFaceCutPara,this%GearSideP%Worm%CutPara)
                gear%A0P=this%GearSideP%Worm%CutPara%ItgCoef(1)
                gear%A1P=this%GearSideP%Worm%CutPara%ItgCoef(2)
                gear%A2P=this%GearSideP%Worm%CutPara%ItgCoef(3)
                !�ڶ�������
                TmpFaceCutPara%ItgCoef(1)=gear%A0N
                TmpFaceCutPara%ItgCoef(2)=gear%A1N
                TmpFaceCutPara%ItgCoef(3)=gear%A2N
                call GetWormProfileCutParaByFaceToothCorrect_TAN(this%GearSideN%FaceGear%DevSurf, TmpMachineDev, this%GearSideN%FaceGear,this%GearSideN%Worm,TmpFaceCutPara,this%GearSideN%Worm%CutPara)
                gear%A0N=this%GearSideN%Worm%CutPara%ItgCoef(1)
                gear%A1N=this%GearSideN%Worm%CutPara%ItgCoef(2)
                gear%A2N=this%GearSideN%Worm%CutPara%ItgCoef(3)
            end if            
            !���д���
            !����
            call GenWormFineNCCodeToFile_TAN(this%MachineWormModifyP, gear%Niap,OutFilePath//'FCP.NC')
            !����
            call GenWormFineNCCodeToFile_TAN(this%MachineWormModifyN, gear%Niap,OutFilePath//'FCN.NC')
            !��Բ��������    
            call GenWormExCircleNCCodeToFile_TAN(Gear%ExCircleThetaIncr,Gear%WormModifySpeed, this%MachineWormModifyP%RollerRough, this%MachineWormModifyP%MachineWormObj,this%MachineWormModifyP%MachineModifyObj,OutFilePath//'ECC.NC') 
        end if
        !call MachineFaceGrind_FGetFaceToothMachineCoorAtAFaceR_TAN(this%FaceGrindMachine,-(this%GearSideP%FaceGear%RMean), 0., TmpMachineCoor)
        !ĥ����
        !call GenMachineReferPointCoor_TAN(this,gear,gear%ReferPointX,gear%ReferPointY)
        !Ӧ��Ҫ��������ǲ������
        TmpMachineDev%ThetaCX=-TmpMachineDev%ThetaCX + InNewParam%lambda*degree  ! 叠加 λ 理论偏置角（乘 degree 常量转弧度）
        TmpMachineDev%CUX=-TmpMachineDev%CUX
        TmpMachineDev%CUY=-TmpMachineDev%CUY
        TmpMachineDev%CUZ=-TmpMachineDev%CUZ
        TmpMachineDev%betaCorrect=-TmpMachineDev%betaCorrect
        gear%UYOffset=TmpMachineDev%CUY
        gear%UZOffset=TmpMachineDev%CUX
        call MachineFaceGrind_Init_TAN(this%FaceGrindMachine, this%MachineWormModifyP, Gear%Z0,InMachineDev=TmpMachineDev)!��ѡ�Ƿ����������
        call GenGearGrindNCCodeToFile_TAN(this%FaceGrindMachine, gear%StartDepth, gear%TargeDepth, gear%DepthIncr,gear%GrindSpeed,gear%GrindFeedSpeed,gear%CInit,&
            this%MachineWormModifyP%GearPair%Worm%N,&
            this%MachineWormModifyP%GearPair%FaceGear%Z2,&
            OutFilePath//'FaceGrind.dat')
        !���ɻ����Ե�����
        call GenMachineReferPointCoor_TAN(this,gear,gear%ReferPointX,gear%ReferPointY)
        deallocate(pTmpErrorVector1)
        deallocate(pTmpErrorVector2)
        deallocate(pTmpErrorVector)
        !deallocate(this%pTmpErrorVector)        
    end subroutine ImportMeasureDataAndCalDev_TAN
    !���ɶԵ�������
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
    !gear%ReferPointX=TmpMachineCoor(1) !�ο���X���꣬���
    !gear%ReferPointY=TmpMachineCoor(2) !�ο���Y���꣬���
    deallocate(TmpMachineCoor)
    end subroutine GenMachineReferPointCoor_TAN
    
    
    
    !TCA�����ӿ�
    !EaseOff����
    subroutine GenGearPairEaseOffData_TAN(this,InGearPairPara,filePath,InNewParam)
        implicit none
        type(FaceGearMain_Tan),intent(inout)::this
        type(FaceGearPairInput_Tan)::InGearPairPara
        type(HC_NewParam_Tan),intent(in)::InNewParam
        character(len=*), intent(in) :: filePath
        integer::tmpSideNotation
        real,allocatable::ptmpStorage(:)
        !��������
        allocate(ptmpStorage(3))
        ptmpStorage(1)=InGearPairPara%VOffset
        ptmpStorage(2)=InGearPairPara%HOffset
        ptmpStorage(3)=InGearPairPara%JOffset
        InGearPairPara%VOffset =0d0
        InGearPairPara%HOffset =0d0
        InGearPairPara%JOffset =0d0
        tmpSideNotation=InGearPairPara%SideNotation
        InGearPairPara%SideNotation=1
        !��ʼ��ԭʼ��������
        call FaceGearPairMachine_ThoeryInit_TAN(this,InGearPairPara,InNewParam)
        call this%TCAObject%init()
        !����TCA����ģ��������������棬ע�����������κ�ĳ���
        call FaceGearTCA_GetFaceGearSurf_TAN(this%TCAObject,InGearPairPara,this%GearSideP%FaceGear%ModifySurf,InGearPairPara%HOffset,InNewParam)
        call GenAndExportFaceGearEaseOffSurfByObj_TAN(this%TCAObject,filePath//'EaseOffFaceP\')
        InGearPairPara%SideNotation=-1
        call FaceGearPairMachine_ThoeryInit_TAN(this,InGearPairPara,InNewParam)
        call this%TCAObject%init()
        call FaceGearTCA_GetFaceGearSurf_TAN(this%TCAObject,InGearPairPara,this%GearSideN%FaceGear%ModifySurf,InGearPairPara%HOffset,InNewParam)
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
        !!����TCA����ģ��������������棬ע�����������κ�ĳ���
        !call FaceGearTCA_GetFaceGearSurf_TAN(this%TCAObject,gear,this%GearSideP%FaceGear%ModifySurf,gear%HOffset)
        !
        !!���ɽ����߳��棬�����Ǳ�׼���棬����Ҫ������ν����߳���
        !call FaceGearTCA_GetInvGearSurf_TAN(this%TCAObject,gear,this%GearSideP%FaceGear%RMean)
        !call ExportUGSurfPoint(this%TCAObject%InvGearSurf%SurfCoef(:,1::2,1::2),filePath//'TCAInvSurfP.dat')
        !call ExportUGSurfPoint(this%TCAObject%ModifyFaceSurf%SurfCoef(:,1::2,1::2),filePath//'TCAFaceSurfP.dat')
        

    return
    end subroutine GenGearPairEaseOffData_TAN
    
    subroutine GenGearPairTCAData_TAN(this,gear,filePath,InNewParam)
        implicit none
        type(FaceGearMain_Tan),intent(inout)::this
        type(FaceGearPairInput_Tan)::gear
        type(HC_NewParam_Tan),intent(in)::InNewParam
        character(len=*), intent(in) :: filePath
        integer::tmpSideNotation
        real,allocatable::pTmpTCADataTable(:,:)
        tmpSideNotation=gear%SideNotation
        !��ʼ��ԭʼ��������
        gear%SideNotation=1
        call FaceGearPairMachine_ThoeryInit_TAN(this,gear,InNewParam)        
        !��1��
        call this%TCAObject%init()
        !����TCA����ģ��������������棬ע�����������κ�ĳ���
        call FaceGearTCA_GetFaceGearSurf_TAN(this%TCAObject,gear,this%GearSideP%FaceGear%ModifySurf,gear%HOffset,InNewParam)
        !���ɽ����߳��棬�����Ǳ�׼���棬����Ҫ������ν����߳���
        call FaceGearTCA_GetInvGearSurf_TAN(this%TCAObject,gear,this%GearSideP%FaceGear%RMean)
        call ExportUGSurfPoint(this%TCAObject%InvGearSurf%SurfCoef(:,1::2,1::2),filePath//'TCAInvSurfP.dat')
        call ExportUGSurfPoint(this%TCAObject%ModifyFaceSurf%SurfCoef(:,1::2,1::2),filePath//'TCAFaceSurfP.dat')
        !�������ͽӴ����ۺϺ���
        call GenMajorAxisAndTransErrorData_TAN(this%TCAObject,21,[1,1],pTmpTCADataTable)
        call ExportMatrixToFile_Tan(pTmpTCADataTable,filePath//'TCAAngTransErrorContPointMajorAxisPointP.dat',1)
        deallocate(pTmpTCADataTable)
        !��2��
        gear%SideNotation=-1
        call this%TCAObject%init()
        !����TCA����ģ��������������棬ע�����������κ�ĳ���
        call FaceGearTCA_GetFaceGearSurf_TAN(this%TCAObject,gear,this%GearSideN%FaceGear%ModifySurf,gear%HOffset,InNewParam)
        !���ɽ����߳��棬�����Ǳ�׼���棬����Ҫ������ν����߳���
        call FaceGearTCA_GetInvGearSurf_TAN(this%TCAObject,gear,this%GearSideN%FaceGear%RMean)
        call ExportUGSurfPoint(this%TCAObject%InvGearSurf%SurfCoef(:,1::2,1::2),filePath//'TCAInvSurfN.dat')
        call ExportUGSurfPoint(this%TCAObject%ModifyFaceSurf%SurfCoef(:,1::2,1::2),filePath//'TCAFaceSurfN.dat')
        !�������ͽӴ����ۺϺ���
        call GenMajorAxisAndTransErrorData_TAN(this%TCAObject,21,[-1,-1],pTmpTCADataTable)
        call ExportMatrixToFile_Tan(pTmpTCADataTable,filePath//'TCAAngTransErrorContPointMajorAxisPointN.dat',1)
        deallocate(pTmpTCADataTable)
        gear%SideNotation=tmpSideNotation

    return
    end subroutine GenGearPairTCAData_TAN

    end module TAN_FaceGearMain