program main
    use TAN_NumericAlgebra
    use TAN_BasicFunction
    use TAN_FaceGearPair
    use TAN_FaceGear
    use TAN_InvGear
    use TAN_CubicSurf
    use TAN_MachineFaceGrind
    use TAN_MachineWormExCircle
    use TAN_FaceGearMain
     !use TAN_FaceGearPairMachine
    !use TAN_MachineFaceGrind
    !use TAN_CutPara
    use ConvexHull2D
    use convex_hull_graham
    !use TAN_FaceGearPairMachine
    use TAN_FaceRoller  ! 更新：使用合并后的TAN_FaceRoller模块
    use TAN_MachineWorm
    use TAN_MachineModify
    use TAN_MachineWormModify   ! 更新：使用新的模块名
    use iso_c_binding, only: c_ptr, c_f_pointer,c_loc
    implicit none
    type(FaceGearPair_Tan),target::testFaceGear,testFaceGear2
    type(FaceGearMain_Tan)::TestMachine
    type(FaceMachineDev_TAN)::TestMachineDev,testMachineDev2
    type(c_ptr),pointer::testFunPtr(:)
    type(FaceCutPara_Tan)::testCutParaP,testCutParaN
    type(FaceGearPairInput_Tan)::gear
    type(FaceCutPara_Tan)::testCutPara
    integer::FineThetaG3Count=41
    integer::i,j
    REAL::testCoor(10)
    real,pointer::ptestHList(:),ptestTList(:),pTestInvPoint(:,:,:),pTestPoint(:,:,:)
    real,allocatable,target::testVector(:),testVector2(:),Testvector3(:)
    real,allocatable,target::TestMatrix(:,:),TestvectorMachine(:)
    real,allocatable::TestMatrixMachine(:,:)
    integer::testHCount=21,testTCount=15
    real,target::TestThetaG2,TestH
    real,allocatable::TestOutPointTable(:,:,:)
    type(MachineWorm_TAN)::TestMachineWorm
    type(FaceRoller_Tan)::TestMachineRoughRoller  ! 更新：使用合并后的FaceRoller_Tan类型
    type(FaceRoller_Tan)::TestMachineFineRoller
    type(MachineModify_TAN)::TestMachineModify
    type(machineBase_Tan)::TestMachineBase
    type(MachineWormModify_TAN)::TestMachineWormModifyP,TestMachineWormModifyN
    type(MachineWormExCircle_TAN)::TestMachineWormExCircle
    type(vector_array_real)::TestNCInPointTable(4),TestNCOutPointList
    type(vector_array_real),allocatable::TmpNCPointStorageTable(:)
    real::testThetaG2RangeTable(2,2)
    real::testThetaG3Range(2)
    real,allocatable::testThetaG3List(:)!为奇数，保证有0的点
    real,allocatable::TestFineModifyEndStorage(:,:)!精加工进刀和退刀存储
    real,allocatable::TestFineThetaG3Range(:)!ThetaG3范围
    real,allocatable::TestFineThetaG3List(:)!精加工ThetaG3存储
    type(vector_array_real)::TmpTotalRoughSortedCoor!粗加工坐标临时存储
    type(vector_array_real),allocatable::TmpPointTable(:)!临时存储点坐标,用于排序
    type(vector_array_real),allocatable::TestFineModifyNCCoor(:)!精修线点，前后加1行，对应起刀和退刀
    real,allocatable::TestFineModifyStorageCoorList(:,:)!精修点起刀和退刀坐标临时存储
    real,allocatable::TestMeasureSurf(:,:,:)
    real,allocatable::TestRHDevTable(:,:,:)
    integer::testErrorCode,testRCount
    real,allocatable::TestRList(:),TestHList(:),TestRHTable(:,:,:)
    !type(TAN_FaceGearPairMachine)::TestMachineMain
    !type(MachineFaceGrind_TAN)::TestFaceGrindMachine
    real::tmpRotA
    TYPE(MachineFaceGrind_TAN)::TestFaceGrindMachine
    integer::tmpMidIndex,tmpEndIndex
    integer, allocatable :: hull(:)
        real :: points(2, 5)
    allocate(ptestHList(testHCount))
    allocate(ptestTList(testTCount))
    allocate(pTestInvPoint(4,testTCount,testHCount))
    allocate(pTestPoint(4,41,29))
    allocate(testFunPtr(5))
    allocate(TestvectorMachine(90))    
    
    allocate(TestMatrix(90,4))
    
    
    !allocate(TestMatrix(90,4))
    TestMachineDev%CUX=0.5
    TestMachineDev%CUY=-0.2
    TestMachineDev%betaCorrect=0.1*degree
    
!    基本参数定义
     ! 齿轮副基本参数赋值
    gear%SideNotation = 1
    gear%beta = -90*degree
    gear%alphan = 25*degree
    gear%Mn = 4.0d0
    gear%Z1 = 23.0d0
    gear%Z2 = 86.0d0
    gear%BB = 20.0d0
    gear%HaX = 1.25d0
    gear%HfX = 1.0d0
        
    ! 滚轮基本参数赋值
    gear%Dg = 160.0d0
    gear%AlphanTooth = 20.0*degree
    gear%Sg = 1.3d0
    gear%Hg = 1.0d0
    gear%Tg = 45.0d0
    gear%Ypm =-247.5d0        
    ! 蜗杆基本参数赋值
    gear%DaWorm = 250.0d0
    gear%WormN = 1.0d0
    gear%SpiralNotation = -1
    call testCutPara%init(1.0)
    call TestMachine%GearSideP%DefinePara(gear)
    call TestMachine%GearSideP%GenBasicFace()
    call ExportFaceGearPairBasicFaceToFile_Tan(TestMachine%GearSideP,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\')
    gear%SideNotation=-1
    call TestMachine%GearSideN%DefinePara(gear)
    call TestMachine%GearSideN%GenBasicFace()
    !call testCutParaP%Init(1.0)
    !call testCutParaN%Init(1.0)
    !write(6,*)'第一面齿廓偏差测试'
    call GetWormProfileCutPara_Tan(TestMachine%GearSideN%InvGear,TestMachine%GearSideN%Worm,testCutParaN)
    call GetWormProfileCutPara_Tan(TestMachine%GearSideP%InvGear,TestMachine%GearSideP%Worm,testCutParaP)

    write(6,*) testCutParaP%ItgCoef
    write(6,*) testCutParaN%ItgCoef
    !write(6,*) MeshEquForwtForthetaG2ForRollGeneral_Tan(-0.1,0.2,0.1,TestMachine%GearSideP%Worm)
    !write(6,*)  GetRollerThetaG2ByThetaG3H_Tan(25*degree,4.,TestMachine%GearSideP%Worm) 
    
    !!call GenSensitiveMatrixForOneSide_TAN(162.,182.,9,-51.,-42.,5,testFaceGear%FaceGear,TestMatrix(1:45,1:3))
    !!齿廓偏差测试
    !write(6,*)'第一面齿廓偏差测试'
    !call GetWormProfileCutPara_Tan(TestMachine%GearSideP%InvGear,TestMachine%GearSideP%Worm,TestMachine%GearSideP%Worm%CutPara)
    !write(6,*) TestMachine%GearSideP%Worm%CutPara%ItgCoef
    !write(6,*)'第二面齿廓偏差测试'
    !call GetWormProfileCutPara_Tan(TestMachine%GearSideN%InvGear,TestMachine%GearSideN%Worm,TestMachine%GearSideN%Worm%CutPara)
    !write(6,*) TestMachine%GearSideN%Worm%CutPara%ItgCoef
    !write(6,*)'机床坐标偏差测试'
    !call GenDevVarVector_TAN(162.,182.,9,-51.,-42.,5,TestMachine%GearSideP%FaceGear,TestMachineDev,TestvectorMachine(1:45))    
    !write(6,*) TestMatrix(1:45,4)
    !write(6*)'第二面机床坐标偏差测试'
    !
    !call GenDevVarVector_TAN(162.,182.,9,-51.,-42.,5,TestMachine%GearSideN%FaceGear,TestMachineDev,TestvectorMachine(46:90))
    !!write(6,*) TestMatrix(46:90,4)
    !call CalOriginDevByTwoSide_Tan(9,5,TestvectorMachine,TestMachine,TestMachine%MachineDev)
    !!测量曲面生成
    !write(6,*)'测量曲面生成'
    !call GenFaceGearMeasurePointByRH_Tan(162.,182.,9,-51.,-42.,5,TestMachine%GearSideP%FaceGear)
    !call GenFaceGearDevSurfObjByDevVector_Tan(TestvectorMachine(1:45),TestMachine%GearSideP%FaceGear)
    !call ExportUGSurfPoint(TestMachine%GearSideP%FaceGear%DevSurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FDevFaceSurf.dat')
    !!计算文本4测试
    !TestvectorMachine(1:45)=0d0
    !call GenFaceGearDevSurfObjByDevVector_Tan(TestvectorMachine(1:45),TestMachine%GearSideP%FaceGear)
    !call ExportUGSurfPoint(TestMachine%GearSideP%FaceGear%DevSurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FDevFaceSurf.dat')
    !CALL TestMachine%GearSideP%FaceGear%DevSurf%CalPoint(171.2,-47.,TestvectorMachine)
    !write(6,*) MesheEquFaceToothCorrect(0.1,171.2,-47.,TestMachine%GearSideP%FaceGear%DevSurf, testMachineDev2, TestMachine%GearSideP%FaceGear )
    !call GenV12InS2FaceToothCorrectMatrixByObj_TAN(0.1,TestMachine%GearSideP%FaceGear,testMachineDev,TestMatrix(1:3,1:4))
    !write(6,*) TestvectorMachine(1:3)
    !write(6,*) GetInvSurfByFaceToothCorrectZ_TAN(0.1,171.2,-47.,TestMachine%GearSideP%FaceGear%DevSurf, testMachineDev2, TestMachine%GearSideP%FaceGear)
    !call CalTheta1AndRRByFaceToothCorrect_TAN([0.242277,172.],-49.5,0.0,TestMachine%GearSideP%FaceGear%DevSurf, testMachineDev2, TestMachine%GearSideP%FaceGear,TestMatrix(1:2,1))
    !call GetWormProfileCutParaByFaceToothCorrect_TAN(TestMachine%GearSideP%FaceGear%DevSurf, testMachineDev2, TestMachine%GearSideP%FaceGear,TestMachine%GearSideP%Worm,TestMachine%GearSideP%Worm%CutPara)
    !机床转码测试
    call TestMachineWorm%init(250.16, 250.0, 42.0, 41.0, 0.02, 2.0,abs(TestMachine%GearSideP%Worm%XOffset))
    call machineWormCalculateTMeanToW(TestMachineWorm,TestMachineBase%Tf,TestMachineBase%T)
    !基础蜗杆参数计算
    call TestMachineBase%init(-247.5, -196.165, 1068.443, 0.0, 0.068, 60.0, 57.0, 0.48, -0.5)
    
    !根据各边初始化滚轮
    
    !do i=1,size(TestNCInPointTable)
    !    call TestNCInPointTable(i)%init(4)
    !end do
    !call TestNCInPointTable(1)%push_back([0., -63.35, 863.383, 1.])
    !call TestNCInPointTable(1)%push_back([0., -110.65, 863.383, 1.])
    !call TestNCInPointTable(2)%push_back([0., -63.35, 863.403, 1.])
    !call TestNCInPointTable(2)%push_back([0., -110.65, 863.403, 1.])
    !call TestNCInPointTable(3)%push_back([0., -63.35, 863.423, 1.])
    !call TestNCInPointTable(3)%push_back([0., -110.65, 863.423, 1.])
    !call TestNCInPointTable(4)%push_back([0., -63.35, 863.443, 1.])
    !call TestNCInPointTable(4)%push_back([0., -110.65, 863.443, 1.])
    !call TestNCOutPointList%init(4)
    !call FConvertOneWayPointToDoubleWayList_TAN(TestNCInPointTable,TestNCOutPointList)
    !call printMatrixByDeviceNum_TAN(TestNCOutPointList%data(:,1:8),6,1)    
    !write(6,*) FGetRotA(1., 0., 1., 0.36397) 
    
    !! 方法2：基于现有 FaceRoller 初始化（自动选择 faceRollerInitFromFaceRoller）
    !! 显式设置ypw为-247.5
    !write(6,*) '基于现有 FaceRoller 初始化（ypw=-247.5）...'
    !call TestMachineRollerExternal%init(TestMachineRoller, 0.0, -247.5)
    !write(6,*) '  计算结果: da =', TestMachineRollerExternal%da, ', ra =', TestMachineRollerExternal%ra
    !write(6,*) '  ypw =', TestMachineRollerExternal%ypw
    
    !蜗杆砂轮修整测试
    call TestMachineModify%init(TestMachineBase,TestMachineWorm,TestMachine%GearSideP%Worm%Roller)

    
    !! 更新：使用新的初始化方法，现在只需要一个滚轮对象
    !call TestMachineRoughRoller%Init(TestMachine%GearSideP%Worm%Roller,0.0)
    !call TestMachineWormModifyP%init(TestMachine%GearSideP,TestMachineModify,TestMachineRoughRoller,TestMachineWorm)
    !call TestMachineRoughRoller%Init(TestMachine%GearSideN%Worm%Roller,0.0)
    !call TestMachineWormModifyN%init(TestMachine%GearSideN,TestMachineModify,TestMachineRoughRoller,TestMachineWorm)
    
    ! 更新：使用新的初始化方法，现在只需要一个滚轮对象
    call TestMachineFineRoller%Init(TestMachine%GearSideP%Worm%Roller,1.0)
    call TestMachineWormModifyP%init(TestMachine%GearSideP,TestMachineModify,TestMachineFineRoller,TestMachineWorm)
    call TestMachineFineRoller%Init(TestMachine%GearSideN%Worm%Roller,1.0)
    call TestMachineWormModifyN%init(TestMachine%GearSideN,TestMachineModify,TestMachineFineRoller,TestMachineWorm)
    !call TestMachineWormModifyP%mw0StAFix(0.3, -0.586095434444360, TestMatrix(1:4,1:4))
    !call printMatrixByDeviceNum_TAN(TestMatrix(1:4,1:4),6)
    !!! 更新：使用新的函数名（从类方法调用改为直接调用成员函数）
    !!write(6,*) TestMachineWormModify%FGetRotAByVectorModify([0., 1., 1., 0.],[0.2, 3.1, 4.2, 0.])
    !!call TestMachineWormModify%mw0StAFix(0.1,0.2,TestMatrix(1:4,1:4))
    !!call printMatrixByDeviceNum_TAN(TestMatrix(1:4,1:4),6)
    !!call TestMachineWormModify%mtSw0AFix(0.1,0.2,TestMatrix(1:4,1:4))
    !!call printMatrixByDeviceNum_TAN(TestMatrix(1:4,1:4),6)
    !!call TestMachineWormModify%STheoryRollLineInSt(1.1,TestMatrix(1:4,1))
    !!write(6,*) TestMatrix(1:4,1)
    !!call TestMachineWormModify%STheoryRollLineInStDh(TestMatrix(1:4,1))
    !!write(6,*) TestMatrix(1:4,1)
    !!call TestMachineWormModify%STheoryRollLineInStpDh(TestMatrix(1:4,1))
    !!write(6,*) TestMatrix(1:4,1)
    !!write(6,*) TestMachineWormModify%FGetHByThoeryLineHightInSt(4.0)
    !!call TestMachineWormModify%FGetTheoryPTForOneRough(4.0,TestMatrix(1:4,1:2))
    !!call printMatrixByDeviceNum_TAN(TestMatrix(1:4,1:2),6,1)
    !!write(6,*) TestMachineWormModify%RollerRough%CutterPT(:,1)
    !call TestMachineWormModifyP%FGetMachineCoorByPointAtSt(0.1,0.2,[1., 2., 3., 1.],[0.9396926207859084,0.,0.3420201433256687,0.],TestMatrix(5:9,4))
    !write(6,*) TestMatrix(5:9,4)
    !call MachineWormModify_FGetMachineCoorWithRotA_TAN(TestMachineWormModifyP,0.1,0.2,0.3,[1., 2., 3., 1.],TestMatrix(5:9,4))
    !write(6,*) TestMatrix(5:9,4)
    !call FGetthetaG2RangeOneSide_TAN(0.1,TestMachineWormModifyP,TestMatrix(1:2,1))
    !write(6,*) TestMatrix(1:2,1)
    !call FGetthetaG2RangeOneSide_TAN(0.1,TestMachineWormModifyN,TestMatrix(1:2,2))
    !write(6,*) TestMatrix(1:2,2)
    !!call FGetThetaG2TheoryRange_TAN(0.1,TestMachineWormModifyP,TestMachineWormModifyN,TestMatrix(1:2,1:2))
    !call FGetThetaG2TheoryRange_TAN(0.1,TestMachineWormModifyP,TestMachineWormModifyN,testThetaG2RangeTable)
    !call printMatrixByDeviceNum_TAN(testThetaG2RangeTable,6,1)
    !write(6,*) FaceGearREqu(0.2,0.3, TestMachine%GearSideP%FaceGear)
    !write(6,*) FaceGearHEqu(0.2,0.3, TestMachine%GearSideP%FaceGear)
    !!call GetTheoryThetaG2RangeByTAndR_TAN(TestMachine%GearSideP%FaceGear,testThetaG2RangeTable(1:2,1))
    !call GetTheoryThetaG2RangeByTAndR_TAN(TestMachine%GearSideN%FaceGear,testThetaG2RangeTable(1:2,1))
    !write(6,*) testThetaG2RangeTable(1:2,1)
    !write(6,*) FGetThetaG3ByThetaG2AndH_Tan(0.1,1.0,TestMachine%GearSideP%Worm)
    !write(6,*) FGetThetaG3ByThetaG2AndH_Tan(0.1,1.0,TestMachine%GearSideN%Worm)
    !!call FGetThetaG3RangeForOneSide_TAN(TestMachineWormModifyP,testThetaG2RangeTable(1:2,1))
    !write(6,*) TestMachineWormModifyN%ThetaG3ModifyRange
    !call FGetCutterPointForRough_TAN(0.0,TestMachineWormModifyP,TestMachineWormModifyP%GearPair%Worm%Roller,TestMatrix(1:4,1))
    !write(6,*) TestMatrix(1:4,1)
    !call FGetThetaG2TheoryRange_TAN(0.0,TestMachineWormModifyP,TestMachineWormModifyN,testThetaG2RangeTable)
    !allocate(TestMatrixMachine(10,20))
    !call MachineWormModify_FGetZMeshEndInSw0ForSingleSideRough_TAN(TestMachineWormModifyP,0.2,testThetaG2RangeTable(:,1),0.,TestMatrixMachine(1:4,1:4),TestMatrixMachine(1:4,5))
    !call printMatrixByDeviceNum_TAN(TestMatrixMachine(1:4,1:4),6,1)
    !write(6,*) TestMatrixMachine(1:4,5)
    !call MachineWormModify_FGetWormCutEdge_TAN(TestMachineWormModifyP, TestMatrixMachine(1:4,1:4), TestMatrixMachine(1:2,6))
    !write(6,*) TestMatrixMachine(1:2,6)
    !!write(6,*) FGetThetaG2ByZw0ThoeryPointWithA_Tan(0.1,0.1,0.2,-21.,TestMachineWormModifyP%GearPair%Worm)
    !write(6,*) FGetThetaG2ByZw0ThoeryPointWithA_Tan(0.1,[0.1,0.,0.2],-21.,TestMachineWormModifyP%GearPair%Worm)
    !!call  FGetRoughCutMachineCoorWithHWithRotA(-4., 0., testThetaG2RangeTable, 0., TestMachineWormModifyP, TestMachineWormModifyN)
    !call FGetToothTipInStForSingleSideRough_TAN(TestMachineWormModifyP, 0.1, 0.2, TestMatrixMachine(1:4,1))
    !call FGetMachineCoorByPointAtSw0WithRotA_TAN(TestMachineWormModifyN,0.1,0.2,0.3,[1., 2., 3., 1.],TestMatrixMachine(1:6,1))
    !call FGetMachineCoorByPointAtSw0_TAN(TestMachineWormModifyP,0.1,0.2,[1., 2., 3., 1.],[0.948683, 0., 0.316228, 0.],TestMatrixMachine(1:6,1))
    !call FGetTheoryCutterPointInSw0_TAN(TestMachineWormModifyN,0.1,0.2,[1., 2., 3., 1.],TestMatrixMachine(1:6,1))
    !write(6,*) FGetZDistAtThetaGAndH_TAN(0.1,0.2,[1., 2., 3., 1.],[0.3, 2.5, 1.1, 1.],TestMachineWormModifyP,TestMachineWormModifyN)
    !write(6,*) FGetDiscretCountAtThetaGAndH_TAN(0.1,0.2,[1., 2., 3., 1.],[0.3, 2.5, 1.1, 1.],TestMachineWormModifyP,TestMachineWormModifyN,1.3)
    !TestMatrixMachine=0
    !call FGetDistPointAtThetaGAndH_TAN(0.1,0.2,[1., 2., 3., 1.],[0.3, 2.5, 1.1, 1.],TestMachineWormModifyP,TestMachineWormModifyN,7,TestMatrixMachine(1:4,1:7))
    !call FGetThetaG2TheoryRange_TAN(0.0,TestMachineWormModifyP,TestMachineWormModifyN,testThetaG2RangeTable)
    !call FGetThetaG2RangeTable_TAN(1.1, 0.5, TestMachineWormModifyP, TestMachineWormModifyN, testThetaG2RangeTable)
    !!call FGetMachineCoorByThetaG2RangeAndH_TAN(-4.0, 0.3, -0.1, TestMachineWormModifyP, TestMachineWormModifyN, 1.3, TestNCOutPointList)
    !!call printMatrixByDeviceNum_TAN(TestNCOutPointList%data(:,[2,4,TestNCOutPointList%size-2,TestNCOutPointList%size]),6,1)
    !!call FGetThetaG2RangeTable_TAN(InTheoryH, InThetaG3, InMachineObjPositive, InMachineObjNegative, outThetaG2Table)
    !write(6,*) FGetZDistAtThetaGAndH_TAN(0.1,0.2,[0., 0., 0., 1.],[0., 0., 0., 1.],TestMachineWormModifyP,TestMachineWormModifyN) 
    !write(6,*) FGetDiscretCountAtThetaGAndH_TAN(0.1,0.2,[0., 0., 0., 1.],[0., 0., 0., 1.],TestMachineWormModifyP,TestMachineWormModifyN,1.2) 
    !write(6,*) WidthInSw0ByThetaGAndHForRough_TAN(-4.2, 0.3, [-0.586095, 0.1211], TestMachineWormModifyP, TestMachineWormModifyN)
    !!完整的蜗杆初切测试    testThetaG3RangeTable
    !!call FGetThetaG3RangeForOneSide_TAN(TestMachineWormModifyP,testThetaG3RangeTable(:,1))
    call FGetThetaG3RangeForTwoSide_TAN(TestMachineWormModifyP,TestMachineWormModifyN,testThetaG3Range)
    !建thetaG3等差列表
    call BuildArithmeticList_Tan(testThetaG3Range(1),testThetaG3Range(2),testThetaG3List)
    !依次输出NC点
    do i=1,size(testThetaG3List)
        call FGenMachineCoorByThetaG3ForRough_TAN(testThetaG3List(i), TestMachineWormModifyP, TestMachineWormModifyN,TestNCOutPointList)
        call ExportNCCode6AxisToFile_TAN(TestNCOutPointList,[1,1,1,1,1,0],'D:\WorkSpace\HengXiang\120\NCCode\TestRoughFortran-'//num_to_str(nint(testThetaG3List(i)/Degree))//'Degree.dat')
    end do
    
    
    !call printMatrixByDeviceNum_TAN(TestNCOutPointList%data(:,[1,4,TestNCOutPointList%size-2,TestNCOutPointList%size]),6,1)
    call FGenMachineCoorByThetaG3ForRough_TAN(0.0, TestMachineWormModifyP, TestMachineWormModifyN,TestNCOutPointList)
    !call printMatrixByDeviceNum_TAN(TestNCOutPointList%data(:,[1,2,3,TestNCOutPointList%size-1,TestNCOutPointList%size]),6,1)
    call ExportUGCurvePoint_Tan(TestNCOutPointList%data(1:3,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\TestRoughFortran.dat')
    !call TestMachineModify%mmwSmr(0.3,11.,0.,-12.,TestMatrixMachine(1:4,1:4))
    !call printMatrixByDeviceNum_TAN(TestMatrixMachine(1:4,1:4),6)

    call ExportNCCode6AxisToFile_TAN(TestNCOutPointList,[1,1,1,1,1,0],'D:\WorkSpace\HengXiang\120\NCCode\TestRoughFortran-0Degree.dat')


    write(6,*) FGetHightByWidthForRough_Tan(2.04642,0.3,[-0.586095, 0.1211],TestMachineWormModifyP,TestMachineWormModifyN)

    !精修代码测试
    !!正面精修
    !allocate(TestFineModifyEndStorage(5,5))
    !FineThetaG3Count=41
    !allocate(TestFineThetaG3Range(2))!ThetaG3范围
    !allocate(TestFineThetaG3List(FineThetaG3Count))!41为TestThetaG3螺旋线数目
    !allocate(TestFineModifyNCCoor(FineThetaG3Count+2))!精修线点，前后加1行，对应起刀和退刀
    !!real,allocatable::TestThetaG3List(:)!精加工ThetaG3存储
    !call FGetThetaG3RangeForOneSide_TAN(TestMachineWormModifyP,TestFineThetaG3Range(:))
    !call BuildArithmeticList_Tan(TestFineThetaG3Range(1),TestFineThetaG3Range(2),TestFineThetaG3List(:))
    !!生成走刀代码
    !do i=1,FineThetaG3Count-1
    !    call FGetFineModifyCoorForSingleThetaG3ForOneSide_TAN(TestMachineWormModifyP,TestFineThetaG3List(i),TestFineModifyNCCoor(i+1))
    !end do
    !i=FineThetaG3Count
    !call FGetFineModifyCoorForSingleThetaG3ForOneSide_TAN(TestMachineWormModifyP,TestFineThetaG3List(i),TestFineModifyNCCoor(i+1),OutOptRotA=tmpRotA)
    !!补充提刀代码
    !allocate(TestFineModifyStorageCoorList(5,5))
    !call GenMachineCoorListFromRetractToCut_TAN(TestMachineWormModifyP%MachineModifyObj, TestFineModifyNCCoor(2)%data(1:5,1), TestFineModifyStorageCoorList(1:5,1:4))
    !call TestFineModifyNCCoor(1)%init(5,4)
    !!压入起刀部分
    !do i=1,4
    !    call TestFineModifyNCCoor(1)%push_back(TestFineModifyStorageCoorList(:,i))
    !end do
    !!补充退刀代码
    !call GenMachineCoorListFromRetractToCut_TAN(TestMachineWormModifyP%MachineModifyObj, TestFineModifyNCCoor(FineThetaG3Count+1)%data(1:5,1), TestFineModifyStorageCoorList(1:5,1:4))
    !call GenReturnPointAfterCut_TAN(TestMachineWormModifyP%MachineModifyObj, TestFineModifyNCCoor(FineThetaG3Count+1)%get(-1), tmpRotA, TestMachineWormModifyP%CutRealDepth, TestMachineWormModifyP%CutStartHeight, TestFineModifyStorageCoorList(1:5,5))
    !call TestFineModifyNCCoor(FineThetaG3Count+2)%init(5,5)
    !!压入退刀部分
    !do i=1,5
    !    call TestFineModifyNCCoor(FineThetaG3Count+2)%push_back(TestFineModifyStorageCoorList(:,5-i+1))
    !end do
    !!生成完整代码
    !call FConvertOneWayPointToOneWayList_TAN(TestFineModifyNCCoor,TestNCOutPointList)
    !call TestNCOutPointList%shrink_to_fit()
    call GenFineModifyNCCoorForOneSide_TAN(TestMachineWormModifyP, 41, TestNCOutPointList)
    call ExportNCCode6AxisToFile_TAN(TestNCOutPointList,[1,1,1,1,1,0],'D:\WorkSpace\HengXiang\120\NCCode\TestFineFaceFortranNCPSide.dat')
    !call ExportUGCurvePoint_Tan(TestFineModifyNCCoor(2)%data(1:3,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\TestFineFacePFortran1.dat')
    !call ExportUGCurvePoint_Tan(TestFineModifyNCCoor(3)%data(1:3,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\TestFineFacePFortran2.dat')
    !call ExportNCCode6AxisToFile_TAN(TestNCOutPointList,[1,1,1,1,1,0],'D:\WorkSpace\HengXiang\120\NCCode\TestFineFacePFortranNC.dat')
    
    call GenFineModifyNCCoorForOneSide_TAN(TestMachineWormModifyN, 41, TestNCOutPointList)
    call ExportNCCode6AxisToFile_TAN(TestNCOutPointList,[1,1,1,1,1,0],'D:\WorkSpace\HengXiang\120\NCCode\TestFineFaceFortranNCNSide.dat')
    call ExportUGCurvePoint_Tan(TestNCOutPointList%data(1:3,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\TestFineFacePFortran.dat')
    call MachineFaceGrind_Init_TAN(TestFaceGrindMachine, TestMachineWormModifyP, 500.0, 1.0)
    call MachineFaceGrind_FGetMachineCoorTooth_TAN(TestFaceGrindMachine,[0.1,0.2,0.3,1.],[0.4,0.5,0.6,1.],TestMatrixMachine(1:4,1))
    call GenGearGrindNCCoor_TAN(TestFaceGrindMachine, 9.0, TestNCOutPointList)
    call ExportUGCurvePoint_Tan(TestNCOutPointList%data(1:3,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\TestGrindFacePFortran.dat')
    call ExportNCCode6AxisToFile_TAN(TestNCOutPointList,[1,1,1,0,0,0],'D:\WorkSpace\HengXiang\120\NCCode\TestGrindFaceFortranNCNSide.dat')
    call FGenExCircleModifyCoor_TAN(0.03, TestMachineWormModifyP%RollerRough, TestMachineWormModifyP%MachineWormObj,TestMachineWormModifyP%MachineModifyObj, TestNCOutPointList)
    call ExportUGCurvePoint_Tan(TestNCOutPointList%data(1:3,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\TestExCircle.dat')
    !call MachineFaceGrind_CalculateGrindPath_TAN(,TestFaceGrindMachine, TestNCOutPointList)
    !call TestFaceGrindMachine%init(TestMachineWormModifyP)
    !call FGetFineModifyCoorForSingleThetaG3ForOneSide_TAN(TestMachineWormModifyP,0.3,TestNCOutPointList)
    !    call TestMachineWormModifyP%mw0StAFix(0.3, -0.586095434444360, TestMatrix(1:4,1:4))
    !call printMatrixByDeviceNum_TAN(TestMatrix(1:4,1:4),6)


    !call printMatrixByDeviceNum_TAN(TestMatrix(1:4,5),6,1)
end program main