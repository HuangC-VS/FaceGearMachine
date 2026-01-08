!修形测试
    !2025.12.02.差对蜗杆面的CutPara的反调，所以目前即便加了修形参数也不起效果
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
    
        
!    基本参数定义
    !齿轮副基本参数  
    gear%SideNotation = 1
    gear%beta = -90*degree
    gear%alphan = 25*degree
    gear%Mn = 4.0d0
    gear%Z1 = 23.0d0
    gear%Z2 = 86.0d0
    gear%BB = 20.0d0
    gear%HaX = 1.25d0
    gear%HfX = 1.0d0
    gear%R1=162 !面齿轮内径
    gear%R2=182 !面齿轮外径
    gear%InvNormalModify=0.00
    ! 滚轮基本参数赋值
    gear%Dg = 160.0d0
    gear%AlphanTooth = 20.0*degree
    gear%Sg = 1.3d0
    gear%Hg = 1.0d0
    gear%Tg = 45.0d0
    gear%Ypm =-247.5d0        
    ! 蜗杆基本参数赋值
    gear%Dwa0=250.16d0  !蜗杆初始大径
    gear%DaWorm = 250.0d0    
    gear%Tw=42.d0  !蜗杆毛坯厚度
    gear%S=41.d0  !蜗杆刃宽
    gear%deltaS=1!半径方向的修整进给量,图5，图16
    gear%SideTolerence=0.02!砂轮当前余量RL，图16
    gear%DeltaDepthForCylinda=0.02d0  !蜗杆外圆修整吃刀量,对应图15的径向进给增量
    gear%WormN = 1.0d0
    gear%SpiralNotation = -1
    !机床基本参数,基于MachineBase_TAN，机床基本参数结构体
    gear%ypw = -247.5d0           ! 滚轮基准位置
    gear%ycw = -196.165d0         ! 砂轮基准位置
    gear%zbd = 1068.443d0         ! 轴向基准位置
    gear%transsp = 0d0            ! 传动参数
    gear%xbc = 0.068d0            ! X轴偏置
    gear%t = 60d0                 ! 厚度参数T
    gear%tf = 57d0                ! 厚度参数Tf
    gear%deltaac = 0.48d0         ! AC方向偏差
    gear%deltaab = -0.5d0         ! AB方向偏差  
    !加工参数设置
    gear%Niap=41
    !磨齿相关
    gear%z0=500d0!初始对刀时Z坐标，应对应面齿轮齿顶位置
    !图19
    gear%CInit=0d0!初始对刀时C轴位置
    gear%StartDepth=7.7!磨削深度
    gear%TargeDepth=9!磨削深度
    gear%DepthIncr=0.01!磨削深度增量
    gear%GrindSpeed=2000!砂轮转速
    gear%GrindFeedSpeed=16!进刀速度
    gear%WormModifySpeed=245d0!蜗杆修整转速r/min,图16
    !后台设定
    gear%OverCutLengthForCylinda=2d0  !蜗杆外圆两端超切量，目前先不用前端输入    
    gear%RoughCutCount=3 !粗切角度分割数,为奇数，保证有0的点,这个参数不用用户输入
    gear%TheoryInvGearRowCount=21  !齿宽方向点量
    gear%TheoryInvGearColCount=11  !齿方向点量
    gear%TheoryFaceGearRowCount=21  !齿宽方向点量
    gear%TheoryFaceGearColCount=41  !齿高方向点量
    gear%TheoryWormRowCount=201  !齿宽方向点量
    gear%TheoryWormColCount=31  !齿高方向点量

    
    !gear%SideNotation=1  !对应齿轮面，1-Z正向面，-1-Z反向面
    !gear%beta=-90*degree  !面齿轮轴线与蜗杆轴线夹角，单位度
    !gear%alphan=25*degree  !齿轮法向压力角，单位度
    !gear%Mn=1.d0  !模数
    !gear%Z1=23.d0  !小齿轮齿数
    !gear%Z2=86.d0  !面齿轮齿数
    !gear%BB=20.d0  !齿宽
    !gear%HaX=1.25d0  !顶高系数
    !gear%HfX=1.d0  !根高系数
    !!滚轮基本参数
    !gear%Dg=160.d0  !滚轮直径
    !gear%AlphanTooth=20.0*degree  !滚轮法向压力角
    !gear%Sg=1.3d0  !滚轮齿顶厚
    !gear%Hg=1.0d0  !滚轮齿高收缩量
    !gear%Tg=45.d0  !滚轮宽度
    !gear%Ypm=-247.5
    !!蜗杆基本参数
    !gear%Dwa0=250.16d0  !蜗杆初始大径
    !gear%DaWorm=250d0  !蜗杆大径
    !gear%Tw=42.d0  !蜗杆毛坯厚度
    !gear%S=41.d0  !蜗杆刃宽
    !gear%DeltaDepthForCylinda=0.02d0  !蜗杆外圆修整吃刀量
    !gear%OverCutLengthForCylinda=2d0  !蜗杆外圆两端超切量
    !gear%WormN=1.d0  !蜗杆齿数
    !gear%SpiralNotation=-1!旋向标识，-1右旋，1左旋    
    !!机床基本参数,基于MachineBase_TAN，机床基本参数结构体
    !gear%ypw = -247.5d0           ! 滚轮基准位置
    !gear%ycw = -196.165d0         ! 砂轮基准位置
    !gear%zbd = 1068.443d0         ! 轴向基准位置
    !gear%transsp = 0d0            ! 传动参数
    !gear%xbc = 0.068d0            ! X轴偏置
    !gear%t = 60d0                 ! 厚度参数T
    !gear%tf = 57d0                ! 厚度参数Tf
    !gear%deltaac = 0.48d0         ! AC方向偏差
    !gear%deltaab = -0.5d0         ! AB方向偏差         
        
    !机床误差测试参数
    !TestMachineDev%CUX=0.5
    !TestMachineDev%CUY=-0.2
    !TestMachineDev%betaCorrect=0.1*degree
    TestMachineDev%CUX=0.0
    TestMachineDev%CUY=-0.0
    TestMachineDev%betaCorrect=0.0*degree
    !初始测试，计算出蜗杆的修整参数
    !基本测试
    call testCutPara%init(1.0)
    call FaceGearPairMachine_ThoeryInit_TAN(TestMachine,gear)
    
    call TestMachine%GearSideP%DefinePara(gear)
    !TestMachine%GearSideP%InvGear%ModifyCutPara%ItgCoef(2)=TestMachine%GearSideP%InvGear%ModifyCutPara%ItgCoef(2)
    !TestMachine%GearSideP%InvGear%ModifyCutPara%ItgCoef(3)=-0.0931527
    !write(6,*) FGetA2ByObj(TestMachine%GearSideP%InvGear, -0.00)
    call GenFaceGearPairBasicFace_Tan(TestMachine%GearSideP,gear%TheoryFaceGearRowCount,gear%TheoryFaceGearColCount,gear%TheoryWormRowCount,gear%TheoryWormColCount)!生成修形渐开线和标准面齿轮和标准蜗杆
    write(6,*) TestMachine%GearSideP%Worm%CutPara%ItgCoef
    !!负向面
    gear%SideNotation=-1
    call TestMachine%GearSideN%DefinePara(gear)
    !TestMachine%GearSideN%InvGear%ModifyCutPara%ItgCoef(3)=0.0931527
    call GenFaceGearPairBasicFace_Tan( TestMachine%GearSideN,gear%TheoryFaceGearRowCount,gear%TheoryFaceGearColCount,gear%TheoryWormRowCount,gear%TheoryWormColCount)
    write(6,*) TestMachine%GearSideN%Worm%CutPara%ItgCoef
    !write(6,*) FGetA2ByObj(TestMachine%GearSideN%InvGear, 0.01)
    !生成理论面齿轮修形面，调整CutPara逼近他
    call FGetRootCutLine(TestMachine%GearSideP%FaceGear, 162., -51.,-42., 0.2)  !得到根切线  
    call GenModifyFaceRHTable(162.,182.,21,-51.,-42.,11,TestMachine%GearSideP%FaceGear,TestRList,TestHList,TestRHTable,1)!得到RH列表 
    call GenModifyFaceSurfByRH_Tan(TestRHTable,TestMachine%GearSideP%FaceGear,TestMachine%GearSideP%FaceGear%ModifySurf)!生成修形状曲面，也可以直接输出点call GenModifyFaceSurfByRH_Tan(TestRHTable,TestMachine%GearSideP%FaceGear,OutOptPointTable=TestMeasureSurf,InOptMachineDev=TestMachineDev)
    call GetWormProfileCutPara_Tan(TestMachine%GearSideP%InvGear,TestMachine%GearSideP%Worm,TestMachine%GearSideP%Worm%CutPara)
    write(6,*) TestMachine%GearSideP%Worm%CutPara%ItgCoef
    call GenModifyFaceSurfByRH_Tan(TestRHTable,TestMachine%GearSideN%FaceGear,TestMachine%GearSideN%FaceGear%ModifySurf)
    call GetWormProfileCutPara_Tan(TestMachine%GearSideN%InvGear,TestMachine%GearSideN%Worm,TestMachine%GearSideN%Worm%CutPara)
    !call GetWormProfileCutPara_Tan(TestMachine%GearSideN%InvGear,TestMachine%GearSideN%Worm,testCutParaN)
    write(6,*) TestMachine%GearSideN%Worm%CutPara%ItgCoef
    !生成加工代码,也可以直接生成加工代码
    call GenGearPairMachiningNCCode_TAN(TestMachine,gear,'D:\WorkSpace\HengXiang\120\NCCode\')
    
    !call ExportUGSurfPoint(TestMachine%GearSideP%FaceGear%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FModifyFaceSurfFortranP.dat')
    !得到理论修形面齿轮
    
    
    
    
    
    
    
    
    !
    !
    !
    !gear%SideNotation=-1
    !call TestMachine%GearSideN%DefinePara(gear)
    !TestMachine%GearSideN%Worm%CutPara%ItgCoef(3)=-0.0931527
    !call TestMachine%GearSideN%GenBasicFace()
    !

    call GenModifyFaceSurfByRH_Tan(TestRHTable,TestMachine%GearSideN%FaceGear,TestMachine%GearSideN%FaceGear%ModifySurf)
    
    
    allocate(testVector(5))
    call CalInvInterpSurfNormalInS1_Tan(TestMachine%GearSideP%InvGear,0.1,testVector(1:2))
    call TestMachine%GearSideP%InvGear%Curve%CalNormal2D(0.1,testVector(1:2))
    call ExplicitFaceGearSurfForInterp(TestMachine%GearSideP%FaceGear,0.3,0.1, testVector)
    write(6,*)  FaceGearInvtEquByHForInterp(TestMachine%GearSideP%FaceGear,0.796653535546179,-52.,-0.598729669971614)
    
    write(6,*)  FaceGearInvtEquByHForInterp(TestMachine%GearSideP%FaceGear,0.796653535546179,-52.,-0.598729669971614,InOptThetaHFunction=AuxiliaryFaceGearInvtEquByHForInterpWithDev_Tan,InOptDevObj=TestMachineDev)
    
    
    write(6,*)  FaceGearREquForInterp(TestMachine%GearSideP%FaceGear,0.3,0.1)
    write(6,*)  FaceGearInvtEquByHForInterp(TestMachine%GearSideP%FaceGear,0.3,-52.,0.0)
    write(6,*)  FhBytheta1AndtCorrect2Interp(TestMachine%GearSideP%FaceGear,0.796653535546179,-0.598729669971614,TestMachineDev)
    write(6,*)  FaceGearHEquCorrect2Interp(TestMachine%GearSideP%FaceGear, 0.3,-0.322581361353785,TestMachineDev)
    TestMachineDev%CUX=0
    TestMachineDev%CUY=1
    !call ExplicitFaceGearSurfCorrect2Interp(TestMachine%GearSideP%FaceGear,0.796653535546179,-0.598729669971614,TestMachineDev,testVector)
    call FaceGearTheta1AndTEquByRHForInterp(TestMachine%GearSideP%FaceGear,162.0,-42.,testVector(1),testVector(2),i,InOptMachineDev=TestMachineDev)
    write(6,*) testVector(1:2)

    !生成修形曲面
    call FGetRootCutLine(TestMachine%GearSideP%FaceGear, 162., -51.,-42., 0.2)    
    call GenModifyFaceRHTable(162.,182.,21,-51.,-42.,11,TestMachine%GearSideP%FaceGear,TestRList,TestHList,TestRHTable,1)
    call GenModifyFaceSurfByRH_Tan(TestRHTable,TestMachine%GearSideP%FaceGear,TestMachine%GearSideP%FaceGear%ModifySurf)
    call ExportUGSurfPoint(TestMachine%GearSideP%FaceGear%ModifySurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FModifyFaceSurfFortranP.dat')
    !生成差向量
    !误差向量测试
    TestMachineDev%CUX=0.0
    TestMachineDev%CUY=0.0
    TestRCount=9
    TestHCount=5
    call GenInterpDevMeasureRH_TAN(2.0,2.0,1.5,1.5,0.0,0.,0.,0.,TestRCount,TestHCount, TestMachine%GearSideP%FaceGear,TestRHTable)
    allocate(Testvector3(2*TestRCount*TestHCount))
    Testvector3=0
    call GenInterpSurfDevVarVector_TAN(TestRHTable,TestMachine%GearSideP%FaceGear,TestMachineDev,Testvector3(1:TestRCount*TestHCount))
    call GenInterpSurfDevVarVector_TAN(TestRHTable,TestMachine%GearSideN%FaceGear,TestMachineDev,Testvector3((TestRCount*TestHCount+1):2*TestRCount*TestHCount)) 
    call CalOriginDevByTwoSideInterp_Tan(2.0,2.0,1.5,1.5,0.0,0.,0.,0.,TestRCount,TestHCount, Testvector3,TestMachine,testMachineDev2)
    

    
    call GenModifyFaceSurfByRH_Tan(TestRHTable,TestMachine%GearSideP%FaceGear,OutOptPointTable=TestMeasureSurf,InOptMachineDev=TestMachineDev)
    call ExportUGSurfPoint(TestMeasureSurf(:,:,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FModifyFaceSurfWithDevFortranP.dat')
    !误差敏感矩阵
    call GenSensitiveMatrixForOneSideInterp_TAN(TestRHTable, TestMachine%GearSideP%FaceGear, TestMatrix(1:45,1:3))
    !call PrintMatrixByDeviceNum_Tan(TestMatrix(1:45,1:3),6)
    
    !call ExportUGCurvePoint_Tan(TestMachine%GearSideP%FaceGear%RootLineByR%Cscoef(4:6,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FaceGearRootCutLineP.dat')
    !call ExportUGSurfPoint(TestMachine%GearSideP%FaceGear%ModifySurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FModifyFaceSurfFortranP.dat')
    call ExportFaceGearPairBasicFaceToFile_Tan(TestMachine%GearSideP,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\')

    call FGetRootCutLine(TestMachine%GearSideN%FaceGear, 162., -51.,-42., 0.2)
    call GenModifyFaceSurfByRH_Tan(TestRHTable,TestMachine%GearSideN%FaceGear,TestMachine%GearSideN%FaceGear%ModifySurf)
    !call ExportUGCurvePoint_Tan(TestMachine%GearSideN%FaceGear%RootLineByR%Cscoef(4:6,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FaceGearRootCutLineN.dat')
    !call ExportUGSurfPoint(TestMachine%GearSideN%FaceGear%ModifySurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FModifyFaceSurfFortranN.dat')
    call ExportFaceGearPairBasicFaceToFile_Tan(TestMachine%GearSideN,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\')
    !    call GenModifyFaceSurfByRH_Tan(162.,182.,21,-51.,-42.,11,TestMachine%GearSideN%FaceGear,OutOptPointTable=TestMeasureSurf,InOptMachineDev=TestMachineDev)
    !call ExportUGSurfPoint(TestMeasureSurf(:,:,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FModifyFaceSurfWithDevFortranN.dat')
    !call testCutParaP%Init(1.0)
    !call testCutParaN%Init(1.0)
    !write(6,*)'第一面齿廓偏差测试'
    call GetWormProfileCutPara_Tan(TestMachine%GearSideN%InvGear,TestMachine%GearSideN%Worm,testCutParaN)
    call GetWormProfileCutPara_Tan(TestMachine%GearSideP%InvGear,TestMachine%GearSideP%Worm,testCutParaP)

    write(6,*) testCutParaP%ItgCoef
    write(6,*) testCutParaN%ItgCoef
    !allocate(TestOutPointTable(1:45))
    !!测量曲面生成
    call GenDevVarVector_TAN(162.,182.,9,-51.,-42.,5,TestMachine%GearSideP%FaceGear,TestMachineDev,TestvectorMachine(1:45))    
    call GenSensitiveMatrixForOneSide_TAN(162.,182.,9,-51.,-42.,5,TestMachine%GearSideP%FaceGear,TestMatrix(1:45,1:3))
    !测量偏差面读取
    call ImportKLGearMeasurePointCloudFileObj_TAN('D:\WorkSpace\HengXiang\120\CADModel\TestPoint\PointData\istmess3.dat',9,5,testVector,testerrorcode)
    write(6,*)'测量曲面生成'
    call GenFaceGearMeasurePointByRH_Tan(162.,182.,9,-51.,-42.,5,TestMachine%GearSideP%FaceGear)
    
    
    call GenFaceGearDevSurfObjByDevVector_Tan(TestvectorMachine(1:45),TestMachine%GearSideP%FaceGear)
    !call ExportUGSurfPoint(TestMachine%GearSideP%FaceGear%DevSurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FDevFaceSurf2.dat')
    call ExportUGSurfPoint(TestMachine%GearSideP%FaceGear%MeasurePointTable(1:3,:,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FaceMeasureSurfP.dat')
    call ExportKLGearMeasurePointCloudFile_TAN(TestMachine%GearSideP%FaceGear%MeasurePointTable(1:6,:,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\X-sollmes3.dat')
    call GenFaceGearMeasurePointByRH_Tan(162.,182.,9,-51.,-42.,5,TestMachine%GearSideN%FaceGear)
    call ExportUGSurfPoint(TestMachine%GearSideN%FaceGear%MeasurePointTable(1:3,:,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FaceMeasureSurfN.dat')
    call ExportKLGearMeasurePointCloudFile_TAN(TestMachine%GearSideN%FaceGear%MeasurePointTable(1:6,:,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\X-sollmes4.dat')
    !!机床加工代码，参数初始化
    !call TestMachineWorm%init(gear%Dwa0, gear%DaWorm, gear%Tw, gear%S, gear%DeltaDepthForCylinda, gear%OverCutLengthForCylinda, abs(TestMachine%GearSideP%Worm%XOffset))
    !!call TestMachineWorm%init(250.16, 250.0, 42.0, 41.0, 0.02, 2.0,abs(TestMachine%GearSideP%Worm%XOffset))    
    !call TestMachineBase%init(gear%ypw, gear%ycw, gear%zbd, gear%transsp, gear%xbc, gear%t, gear%tf, gear%deltaac, gear%deltaab)
    !!基础蜗杆参数计算
    !call machineWormCalculateTMeanToW(TestMachineWorm,TestMachineBase%Tf,TestMachineBase%T)
    !!call TestMachineBase%init(-247.5, -196.165, 1068.443, 0.0, 0.068, 60.0, 57.0, 0.48, -0.5)
    !!蜗杆砂轮修整测试,修整基础运动模型初始化
    !call TestMachineModify%init(TestMachineBase,TestMachineWorm,TestMachine%GearSideP%Worm%Roller)
    !! 更新：使用新的初始化方法，现在只需要一个滚轮对象
    !call TestMachineFineRoller%Init(TestMachine%GearSideP%Worm%Roller,gear%Hg)
    !call TestMachineWormModifyP%init(TestMachine%GearSideP,TestMachineModify,TestMachineFineRoller,TestMachineWorm)
    !call TestMachineFineRoller%Init(TestMachine%GearSideN%Worm%Roller,gear%Hg)
    !call TestMachineWormModifyN%init(TestMachine%GearSideN,TestMachineModify,TestMachineFineRoller,TestMachineWorm)
    !
    !!生成加工代码
    !!粗切代码生成
    !call GenRoughModifyNCCoor_TAN(3,TestMachineWormModifyP,TestMachineWormModifyN,TestNCOutPointList)
    !call ExportNCCode6AxisToFile_TAN(TestNCOutPointList,[1,1,1,1,1,0],'D:\WorkSpace\HengXiang\120\NCCode\RoughCut.dat')
    !
    !!精切代码
    !!正面
    !call GenFineModifyNCCoorForOneSide_TAN(TestMachineWormModifyP, gear%Niap, TestNCOutPointList)
    !call ExportNCCode6AxisToFile_TAN(TestNCOutPointList,[1,1,1,1,1,0],'D:\WorkSpace\HengXiang\120\NCCode\FineCutPSide.dat')
    !!负面
    !call GenFineModifyNCCoorForOneSide_TAN(TestMachineWormModifyN, 41, TestNCOutPointList)
    !call ExportNCCode6AxisToFile_TAN(TestNCOutPointList,[1,1,1,1,1,0],'D:\WorkSpace\HengXiang\120\NCCode\FineCutNSide.dat')
    !!外圆修整代码
    !call FGenExCircleModifyCoor_TAN(Gear%ExCircleThetaIncr, TestMachineWormModifyP%RollerRough, TestMachineWormModifyP%MachineWormObj,TestMachineWormModifyP%MachineModifyObj, TestNCOutPointList)
    !call ExportNCCode6AxisToFile_TAN(TestNCOutPointList,[1,1,1,1,1,0],'D:\WorkSpace\HengXiang\120\NCCode\ExCircleCut.dat')
    !
    !!磨齿轮
    !call MachineFaceGrind_Init_TAN(TestFaceGrindMachine, TestMachineWormModifyP, Gear%Z0, 1.0)!可选是否加入误差参数
    !call GenGearGrindNCCoor_TAN(TestFaceGrindMachine, 9.0, TestNCOutPointList)   

    !TmpPointTable(1)=TestNCOutPointList
    

    
    end program main