!    !TCA测试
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
    use TAN_FaceGearTCA
    use TAN_TCAAlgorithmNew
    use TAN_DifferentialGeometry
    !use TAN_TCATest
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
    type(FaceGearPairInput_Tan)::gear,tmpGearPara
    type(FaceCutPara_Tan)::testCutPara
    integer::FineThetaG3Count=41
    integer::i,j
    REAL::testCoor(10)
    real,pointer::ptestHList(:),ptestTList(:),pTestInvPoint(:,:,:),pTestPoint(:,:,:)
    real,allocatable,target::testVector(:),testVector2(:),Testvector3(:),tesNormalVec4(:)
    real,allocatable,target::TestMatrix(:,:),TestvectorMachine(:)
    real,allocatable::TestMatrixMachine(:,:)
    real,allocatable::TestCoorList(:,:)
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
    real,allocatable::TestEaseOffSurf(:,:)
    type(FaceGearTCA_Tan)::TestTCAObj,TestTCAObjWithOffset
    integer::testErrorCode,testRCount
    real,allocatable::TestRList(:),TestHList(:),TestRHTable(:,:,:),TestDistTable2(:,:,:)
    real,pointer::TestPinRotAngList(:),TestGearRotAngList(:)
    real::TestPinRotAng
    real,allocatable::TestContDisUVPointList(:,:),TestTransError(:)
    real,allocatable::TestTCAPointTable(:,:),TestUVTable(:,:,:)
    real,allocatable::TestOutCurvature(:),TestOutMetricCoor(:,:),TestContDataTable(:,:),TestTCADataTable(:,:),TestDistTable(:,:,:)
    !type(TAN_FaceGearPairMachine)::TestMachineMain
    !type(MachineFaceGrind_TAN)::TestFaceGrindMachine
    real::tmpRotA,testError
    TYPE(MachineFaceGrind_TAN)::TestFaceGrindMachine
    type(Spline_Tan)::TestSpline
    integer::tmpMidIndex,tmpEndIndex,testErrorCodeForTCA,testII,testJJ
    integer, allocatable :: hull(:)
    real,allocatable::pTestVecor4(:,:)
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
    gear%Mn = 5.3d0
    gear%Z1 = 19.0d0!加工齿轮
    gear%Z12= 19.0d0!设计齿轮齿数
    gear%Z2 = 80.0d0
    gear%BB = 480.0-396.0
    gear%HaX = 6.625/5.3!1.25d0
    gear%HfX = 1.0!1.0d0
    gear%R1=396/2 !面齿轮内径
    gear%R2=480/2 !面齿轮外径
    gear%InvNormalModify=0.00 !法向修理论修形量
    ! 滚轮基本参数赋值
    gear%Dg = 160.24d0
    gear%AlphanTooth = 25.0305*degree
    !gear%AlphanTooth = 25.000001*degree
    !gear%AlphanTooth = 25.0*degree
    gear%Sg = 0.8d0
    gear%Hg = 1.0d0
    gear%Tg = 45.0d0
    gear%Ypm =-247.5d0        
    ! 蜗杆基本参数赋值
    gear%Dwa0=350.16d0  !蜗杆初始大径
    gear%DaWorm = 350.0d0    
    gear%Tw=60.d0  !蜗杆毛坯厚度
    gear%S=59.d0  !蜗杆刃宽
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
    !测量参数
    gear%DeltaRIn=2.0
    gear%DeltaROut=2.0
    gear%HDeltaGen=1.5
    gear%HDeltaDing=1.5
    gear%B1=0.0
    gear%H1=0.0
    gear%B2=0.0
    gear%H2=0.0
    gear%MeasureRCount=9
    gear%MeasureHCount=5
    !砂轮修整参数，和机床调整参数
    gear%IsSetWormModifyPara=0!是否设定原始蜗杆修整参数,1-设定，0-不设定
    gear%A0P=0.0 !第一面0阶修整系数，也要作为输出
    gear%A1P=0.0 !第一面1阶修整系数，也要作为输出
    gear%A2P=0.0 !第一面2阶修整系数，也要作为输出
    gear%A0N=0.0 !第二面0阶修整系数，也要作为输出
    gear%A1N=0.0 !第二面1阶修整系数，也要作为输出
    gear%A2N=0.0 !第二面2阶修整系数，也要作为输出
    gear%UYOffset=0.0 !机床原点Y方向补偿量，也要作为输出
    gear%UZOffset=0.0 !机床原点Z方向补偿量，也要作为输出
    gear%ReferPointX=0.0 !参考点X坐标，输出
    gear%ReferPointY=0.0 !参考点X坐标，输出
    !TCA分析参数
    gear%VOffset=0d0!小齿轮轴向偏置量
    gear%HOffset=0d0!面齿轮轴向偏置量
    gear%JOffset=0d0!小轮轴线方向偏置量    
    !输出参数
    gear%WormMinWidth=0.0 !蜗杆最小宽度
    !后台设定
    gear%OverCutLengthForCylinda=2d0  !蜗杆外圆两端超切量，目前先不用前端输入    
    gear%RoughCutCount=3 !粗切角度分割数,为奇数，保证有0的点,这个参数不用用户输入
    gear%TheoryInvGearRowCount=21  !齿宽方向点量
    gear%TheoryInvGearColCount=11  !齿方向点量
    gear%TheoryFaceGearRowCount=21  !齿宽方向点量
    gear%TheoryFaceGearColCount=41  !齿高方向点量
    gear%TheoryWormRowCount=201  !蜗杆宽度方向点量
    gear%TheoryWormColCount=61  !蜗杆高度方向点量
    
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
    !理论齿面输出
    call GenGearPairSurfPoint_TAN(TestMachine,gear,'D:\WorkSpace\HengXiang\120\CADModel\20260630-RealData\')
    !加工代码输出
    
    
    
    call GenGearPairMachiningNCCode_TAN(TestMachine,gear,'D:\WorkSpace\HengXiang\120\CADModel\20260630-RealData\NCCode\')
    !过渡曲线测试
    !allocate(TestCoorList(3,10))
    call GenTransitionCurve_TAN(TestMachine%GearSideN%FaceGear,20,TestSpline)
    call ExportUGCurvePoint_Tan(TestSpline%Cscoef(:,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\TransitionCurve.dat')
    !!call GetTheoryThetaG2RangeInterp_TAN(TestMachine%GearSideP%FaceGear,pTestPoint(:,1,1))
    !call GetTheoryThetaG2RangeInterp_TAN(TestMachine%GearSideP%FaceGear,pTestPoint(1:2,1,1),pTestPoint(1:2,2,1))
    !call GetTheoryThetaG2RangeInterp_TAN(TestMachine%GearSideN%FaceGear,pTestPoint(3:4,1,1),pTestPoint(3:4,2,1))   
    !
    !!!call GenTransitionCurvePoint_TAN(TestMachine%GearSideP%FaceGear,TestCoorList)
    !call ExportUGCurvePoint_Tan(TestMachine%GearSideN%FaceGear%TransitionLineByR%Cscoef(:,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\TransitionCurve.dat')
    !write(6,*)Ftheta1ByFaceHForTransitionSurfSolve1(-41., 162., -pi/2, -50.906,3.09432)
    !call FaceGearTransitionSurfForRH(TestMachine%GearSideP%FaceGear,162.0, -41.0,pTestPoint(:,1,1))
    !write(6,*)pTestPoint(:,1,1)
    !write(6,*)Ftheta1ByFaceHForTransitionSurfSolve2(-41., 162., -pi/2, -50.906,3.09432)
    !端截面线测试
    call ExportFaceGearEndCurveSet(TestMachine%GearSideP%FaceGear,10,21,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\EndCurveP\')
    call ExportFaceGearEndCurveSet(TestMachine%GearSideN%FaceGear,10,21,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\EndCurveN\')
    
    !write(6,*) sqrt_expression_simple(0.1, 0.2, -pi/2, -50.906,3.09432)
    !测量和反调代码
    !!生成测量点
    !!误差向量测试
    !TestMachineDev%CUX=0.8
    !TestMachineDev%CUY=0.4
    !TestRCount=9
    !TestHCount=5
    !call GenInterpDevMeasureRH_TAN(2.0,2.0,1.5,1.5,0.0,0.,0.,0.,TestRCount,TestHCount, TestMachine%GearSideP%FaceGear,TestRHTable,1)
    !allocate(Testvector3(2*TestRCount*TestHCount))
    !Testvector3=0
    !call GenInterpSurfDevVarVector_TAN(TestRHTable,TestMachine%GearSideP%FaceGear,TestMachineDev,Testvector3(1:TestRCount*TestHCount))
    !call GenInterpSurfDevVarVector_TAN(TestRHTable,TestMachine%GearSideN%FaceGear,TestMachineDev,Testvector3((TestRCount*TestHCount+1):2*TestRCount*TestHCount)) 
    !call CalOriginDevByTwoSideInterp_Tan(2.0,2.0,1.5,1.5,0.0,0.,0.,0.,TestRCount,TestHCount, Testvector3,TestMachine,testMachineDev2)
    !
    !
    !
    !call GenModifyFaceSurfByRH_Tan(TestRHTable,TestMachine%GearSideP%FaceGear,OutOptPointTable=TestMeasureSurf,InOptMachineDev=TestMachineDev)
    !call ExportUGSurfPoint(TestMeasureSurf(:,:,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FModifyFaceSurfWithDevFortranP.dat')
    !!基本测量参数输出
    !call ExportKLGearMeasureBasicGeometryFile_TAN(TestMachine%GearSideP%FaceGear,'D:\WorkSpace\HengXiang\120\Measure\TestPoint\Testgeomgear.dat')
    
    !测量网格点输出
    call GenGearPairMachiningMeasureCode_TAN(TestMachine,gear,'D:\WorkSpace\HengXiang\120\Measure\TestPoint\PointData2\')
    !TCA分析
    gear%HOffset=0.0
    gear%JOffset=0
    call GenGearPairEaseOffData_TAN(TestMachine,gear,'D:\WorkSpace\HengXiang\120\CADModel\20260116-TCAModel\')
    !!call FaceGearPairMachine_ThoeryInit_TAN(TestMachine,gear)
    call GenGearPairTCAData_TAN(TestMachine,gear,'D:\WorkSpace\HengXiang\120\CADModel\20260116-TCAModel\')
    
    
    !测量网格点输入
    !生成误差测试面
    !误差向量测试
    !call ImportMeasureDataAndCalDev_TAN(TestMachine,gear,'D:\WorkSpace\HengXiang\120\Measure\TestPoint\PointData2 - Test\','D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\',tmpMidIndex,1)
    !!修形齿面和TCA
    !call TestTCAObj%init()
    !gear%HOffset=0.5
    !gear%JOffset=0
    !
    !!write(6,*) FGetRotAngForAnyPointToOrigin([15., 3.5, 0.], [0., 0., 1.], [1.2, 0.4, 0.],2)
    !call FaceGearTCA_GetFaceGearSurf_TAN(TestTCAObj,gear,TestMachine%GearSideP%FaceGear%ModifySurf,gear%HOffset)
    !!call FaceGearTCA_SetInitRotAng_TAN(TestTCAObj)
    !
    !call FaceGearTCA_GetInvGearSurf_TAN(TestTCAObj,gear,TestMachine%GearSideP%FaceGear%RMean)
    !call ExportUGSurfPoint(TestTCAObj%InvGearSurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20260116-TCAModel\TCAInvSurf.dat')
    !call ExportUGSurfPoint(TestTCAObj%ModifyFaceSurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20260116-TCAModel\TCAFaceSurf.dat')
    !
    !
    !!传动误差和接触区综合函数
    !call GenMajorAxisAndTransErrorData_TAN(TestTCAObj,21,[1,1],TestTCADataTable)
    !call ExportMatrixToFile_Tan(TestTCADataTable,'D:\WorkSpace\HengXiang\120\TCAData\TCAAngTransErrorContPointMajorAxisPointP.dat',1)
    !allocate(TestDistTable(3,size(TestTCAObj%InvGearSurf%SurfCoef(:,1::2,1::2),2),size(TestTCAObj%InvGearSurf%SurfCoef(:,1::2,1::2),3)))
    !TestPinRotAng=-11.7391*degree
    !!call GetPointCloudToSurfaceDistanceUV_TAN(TestTCAObj%InvGearSurf%SurfCoef(:,1::2,1::2),TestTCAObj%ModifyFaceSurf,TestDistTable,1,InOptToPointCloudRotPara=[TestPinRotAng,TestTCAObj%InvRotAxisAndApex],InOptFromSurfRotPara=[TestPinRotAng*gear%z12/gear%z2,TestTCAObj%FaceRotAxisAndApex])
    !!!call GetPointCloudToSurfaceDistanceUV_TAN(TestTCAObj%InvGearSurf%SurfCoef(:,1::2,1::2),TestTCAObj%ModifyFaceSurf,TestDistTable,1)
    !!
    !!call ExportMatrixToFile_Tan(TestDistTable(1,:,:),'D:\WorkSpace\HengXiang\120\TCAData\TCATestDist.dat',1)
    !!
    !!call GetDisPointsToSurfMinDistAndUV(TestDistTable,TestDistTable(:,1,1),testII,testJJ)
    !allocate(pTestVecor4(11,2))
    !!pTestVecor4(4:5)=TestDistTable(2:3,1,1)
    !!pTestVecor4(2)=TestTCAObj%InvGearSurf%uOriginParaList(testII)
    !!pTestVecor4(3)=TestTCAObj%InvGearSurf%vOriginParaList(testJJ)
    !
    !call GetMinDistUVInitialByGrid_TAN(TestTCAObj%InvGearSurf,TestTCAObj%ModifyFaceSurf,1,pTestVecor4(:,1),[TestPinRotAng,TestTCAObj%InvRotAxisAndApex],[TestPinRotAng*gear%z12/gear%z2,TestTCAObj%FaceRotAxisAndApex])
    !pTestVecor4(2:5,2)=pTestVecor4([4,5,2,3],1)
    !call CalOneAngContBySurfDist_Tan([TestPinRotAng,TestTCAObj%InvRotAxisAndApex],&
    !    [TestPinRotAng*gear%z12/gear%z2,TestTCAObj%FaceRotAxisAndApex],&
    !    TestTCAObj%InvGearSurf,&
    !    TestTCAObj%ModifyFaceSurf,&
    !    pTestVecor4(:,1),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
    !    testErrorCode,&
    !    1,1)
    !!call CalOneAngContBySurfDist_Tan([TestPinRotAng*gear%z12/gear%z2,TestTCAObj%FaceRotAxisAndApex],&
    !!    [TestPinRotAng,TestTCAObj%InvRotAxisAndApex],&
    !!    TestTCAObj%ModifyFaceSurf,&
    !!    TestTCAObj%InvGearSurf,&
    !!    pTestVecor4(:,2),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
    !!    testErrorCode,&
    !!    1)
    !write(6,*) pTestVecor4(6:8,2)
    !write(6,*) pTestVecor4(9:11,2)
    !call CalCubicSurfNormalVectorWithRotAndExtend_Tan(TestDistTable(2:3,1,1),TestTCAObj%ModifyFaceSurf,[0d0,TestTCAObj%FaceRotAxisAndApex],TestDistTable(:,2,1))
    !call CalCubicSurfNormalVectorWithRotAndExtend_Tan(TestDistTable(2:3,1,1)-[0.1,0.1],TestTCAObj%ModifyFaceSurf,[0d0,TestTCAObj%FaceRotAxisAndApex],TestDistTable(:,3,1))
    !
    !call BuildArithmeticListAndCreatSpace_Tan(-0.2,0.2,11,TestPinRotAngList)
    !!TestPinRotAngList=TestPinRotAngList+TestTCAObj%InvInitRotAng
    !call BuildArithmeticListAndCreatSpace_Tan(TestPinRotAngList(1)*gear%Z12/gear%Z2,TestPinRotAngList(size(TestPinRotAngList))*gear%Z12/gear%Z2,size(TestPinRotAngList),TestGearRotAngList)
    !!TestGearRotAngList=TestPinRotAngList+TestTCAObj%FaceInitRotAng
    !!!TestPinRotAngList=TestPinRotAngList+0.1*Degree
    !allocate(TestContDisUVPointList(11,size(TestPinRotAngList)))
    !allocate(TestTransError(11))
    !
    !!call CalContLineBySurfDist_TAN(TestPinRotAngList,&
    !!    TestTCAObj%InvRotAxisAndApex,&
    !!    TestGearRotAngList,&
    !!    TestTCAObj%FaceRotAxisAndApex,&
    !!    TestTCAObj%InvGearSurf,&
    !!    TestTCAObj%ModifyFaceSurf,&
    !!    TestContDisUVPointList,&
    !!    [0.5,0.5,0.5,0.5],&
    !!    1)
    !allocate(tesNormalVec4(3))
    
    
    gear%sideNotation=-1
    call TestTCAObj%init()
    gear%HOffset=0.0
    gear%JOffset=0
    call FaceGearTCA_GetFaceGearSurf_TAN(TestTCAObj,gear,TestMachine%GearSideN%FaceGear%ModifySurf,gear%HOffset)
    !call FaceGearTCA_SetInitRotAng_TAN(TestTCAObj)
    
    call FaceGearTCA_GetInvGearSurf_TAN(TestTCAObj,gear,TestMachine%GearSideN%FaceGear%RMean)
    call ExportUGSurfPoint(TestTCAObj%InvGearSurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20260116-TCAModel\TCAInvSurfN.dat')
    call ExportUGSurfPoint(TestTCAObj%ModifyFaceSurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20260116-TCAModel\TCAFaceSurfN.dat')
    !传动误差和接触区综合函数
    call GenMajorAxisAndTransErrorData_TAN(TestTCAObj,21,[-1,-1],TestTCADataTable)
    
    
    
    
    
    
    !open(UNIT=600,File='D:\WorkSpace\HengXiang\120\TCAData\TransError.dat')
    !do i=1,size(TestPinRotAngList)
    !    call TestTCAObj%InvGearSurf%CalNormal(TestContDisUVPointList(2,i),TestContDisUVPointList(3,i),tesNormalVec4)
    !    call RotVectorByAxisAndOrigin_Tan(TestContDisUVPointList(1,i),tesNormalVec4,TestTCAObj%InvRotAxisAndApex(1:3),TestTCAObj%InvRotAxisAndApex(4:6),tesNormalVec4)
    !    TestTransError(i)=FCalRotAngByNormalUWithRotDirect_TAN(TestContDisUVPointList(1,i),TestContDisUVPointList(6:8,i),tesNormalVec4,TestTCAObj%InvRotAxisAndApex(1:3),TestTCAObj%InvRotAxisAndApex(4:6))
    !    write(600,*)  TestTransError(i)
    !end do
    !
    !allocate(TestOutCurvature(2))
    !allocate(TestOutMetricCoor(4,4))
    !allocate(TestContDataTable(10,1))
    !do i=1,size(TestPinRotAngList)
    !    call CalRotSurfRelativeCurvatureAndMetricCoor(TestContDisUVPointList(2:3,i), TestContDisUVPointList(4:5,i), &
    !            TestPinRotAngList(i), TestGearRotAngList(i),&
    !            TestTCAObj%InvRotAxisAndApex, TestTCAObj%FaceRotAxisAndApex,&
    !            TestTCAObj%InvGearSurf,TestTCAObj%ModifyFaceSurf,&
    !            -1,&
    !            TestOutCurvature,TestOutMetricCoor,InOptIsExportNoRotlMetric=1)
    !   call CalMajorAxisEndPointsByCurvatureAndMetricCoor(TestOutCurvature(1),TestOutMetricCoor(1:3,4),TestOutMetricCoor(1:3,1),TestContDataTable(1:3,1),TestContDataTable(4:6,1)) 
    !   write(6,*) TestContDataTable(1:3,1)
    !   write(6,*) TestContDataTable(4:6,1)
    !   write(6,*) TestOutCurvature
    !end do
    !close(600)
    !!TestContDisUVPointList(2:5,1)=[0.5,0.5,0.7,0.3]
    !!call CalOneAngContBySurfDist_Tan([0.14,TestTCAObj%InvRotAxisAndApex],&
    !!    [0.0374419,TestTCAObj%FaceRotAxisAndApex],&
    !!    TestTCAObj%InvGearSurf,&
    !!    TestTCAObj%ModifyFaceSurf,&
    !!    TestContDisUVPointList(:,1),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
    !!    testErrorCodeForTCA)
    !!allocate(TestUVTable(2,11,11))
    !!call GenSurfUVGrid_TAN(0.7,1.0,0.7,1.0,TestUVTable)
    !
    !!TestContDisUVPointList(2:3,2)=TestUVTable(:,1,1)
    !!TestContDisUVPointList(4:5,2)=[0.5,0.5]
    !!TestContDisUVPointList(1,1)=1000d0
    !!
    !!do i=1,size(TestUVTable,2)
    !!    do j=1,size(TestUVTable,3)
    !!        
    !!        TestContDisUVPointList(2:3,2)=TestUVTable(:,i,j)
    !!        TestContDisUVPointList(4:5,2)=[0.5,0.5]
    !!        TestContDisUVPointList(1,2)=FindCubicSurfPointToCubicSurfMinL2DirectedDistanceByUV_Tan([TestPinRotAngList(1),TestTCAObj%InvRotAxisAndApex],&
    !!            [TestGearRotAngList(1),TestTCAObj%FaceRotAxisAndApex],& 
    !!            TestTCAObj%InvGearSurf,&
    !!            TestTCAObj%ModifyFaceSurf,&
    !!            1,&
    !!            TestContDisUVPointList(2:,2))
    !!        if(TestContDisUVPointList(1,1)>TestContDisUVPointList(1,2)) then
    !!            TestContDisUVPointList(1:11,1)=TestContDisUVPointList(1:11,2)
    !!        end if            
    !!    end do
    !!end do    
    !allocate(TestUVTable(2,51,11))
    !call GenSurfUVGrid_TAN(0.7,1.0,0.7,1.0,TestUVTable)
    !allocate(TestDistTable2(11,size(TestUVTable,2),size(TestUVTable,3)))
    !do i=1,size(TestUVTable,2)
    !    do j=1,size(TestUVTable,3)            
    !        TestDistTable2(2:3,i,j)=TestUVTable(:,i,j)
    !        TestDistTable2(4:5,i,j)=[0.5,0.5]
    !        TestDistTable2(1,i,j)=FindCubicSurfPointToCubicSurfMinL2DirectedDistanceByUV_Tan([TestPinRotAngList(1)+0.1*Degree,TestTCAObj%InvRotAxisAndApex],&
    !            [TestGearRotAngList(1),TestTCAObj%FaceRotAxisAndApex],& 
    !            TestTCAObj%InvGearSurf,&
    !            TestTCAObj%ModifyFaceSurf,&
    !            1,&
    !            TestDistTable2(2:,i,j))    
    !    end do
    !end do
    !call ExportMatrixToFile_Tan(TestDistTable2(1,:,:),'D:\WorkSpace\HengXiang\120\TCAData\DistTable.dat')
    !!TestContDisUVPointList(1,1)=FindSurfToSurfMinL2DirectedDistance_Tan(TestTCAObj%InvGearSurf,TestTCAObj%ModifyFaceSurf,1,TestContDisUVPointList(2:,1),[TestPinRotAngList(1),TestTCAObj%InvRotAxisAndApex], [TestGearRotAngList(1),TestTCAObj%FaceRotAxisAndApex])
    !
    !
    !write(6,*) TestContDisUVPointList(:,1)
    !
    !
    !
    !TestContDisUVPointList(1,1)=FindCubicSurfPointToCubicSurfMinL2DirectedDistanceByUV_Tan([TestPinRotAngList(1),TestTCAObj%InvRotAxisAndApex],&
    !    [TestGearRotAngList(1),TestTCAObj%FaceRotAxisAndApex],& 
    !    TestTCAObj%InvGearSurf,&
    !    TestTCAObj%ModifyFaceSurf,&
    !    -1,&
    !    TestContDisUVPointList(2:,1))
    !![-182.000000000000,11.7261617891395,-41.4533884380396]
    !![-175.999999999999,12.6855397937319,-42.8621875085756]
    !write(6,*) sqrt(FindPointToCubicSurfMinL2DistancePower_Tan([-182.000000000000,11.7261617891395,-41.4533884380396],&
    !    TestTCAObj%ModifyFaceSurf,&
    !    TestContDisUVPointList(4:5,1),&
    !    [TestGearRotAngList(1),TestTCAObj%FaceRotAxisAndApex]))
    !write(6,*) TestContDisUVPointList(6:8,1)
    !allocate(TestTCAPointTable(20,size(TestPinRotAngList)))
    !do i=1,size(TestPinRotAngList)
    !    call TestTCAObj%InvGearSurf%CalPoint(TestContDisUVPointList(2,i),TestContDisUVPointList(3,i),TestTCAPointTable(1:3,i))
    !    call TestTCAObj%ModifyFaceSurf%CalPoint(TestContDisUVPointList(4,i),TestContDisUVPointList(5,i),TestTCAPointTable(4:6,i))
    !end do
    !call ExportUGCurvePoint_Tan(TestTCAPointTable(1:3,:),'D:\WorkSpace\HengXiang\120\CADModel\20260116-TCAModel\TCALinePinion.dat')
    !call ExportUGCurvePoint_Tan(TestTCAPointTable(4:6,:),'D:\WorkSpace\HengXiang\120\CADModel\20260116-TCAModel\TCALineGear.dat')
    !
    !
    !
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    !call FaceGearTCA_GetStandardInvGearSurf_TAN(gear,TestOutPointTable)
    !call ExportUGSurfPoint(TestOutPointTable,'D:\WorkSpace\HengXiang\120\CADModel\20260116-TCAModel\TCAInvSurf.dat')
    
    !call ExportUGSurfPoint(TestTCAObj%DesignGearPair%InvGear%Surf,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\TCAInvSurf.dat')
    !call ExportUGSurfPoint(TestTCAObj%DesignGearPair%FaceGear%ModifySurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\TCAFaceSurf.dat')
    !call ExportUGSurfPoint(TestTCAObj%ModifyFaceSurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\TCAModifySurf.dat')
    !差曲面
    !call GenFaceGearEaseOffSurf_TAN(TestTCAObj%DesignGearPair%FaceGear%ModifySurf,TestTCAObj%ModifyFaceSurf,41,21,TestTCAObj%DesignGearPair%FaceGear%MachineNormalNotation,TestEaseOffSurf)
    
    
    
    !
    call GenAndExportFaceGearEaseOffSurfByObj_TAN(TestTCAObj,'D:\WorkSpace\HengXiang\120\TCAData\EaseOffFaceP\')    
    call FaceGearTCA_GetFaceGearSurf_TAN(TestTCAObj,gear,TestMachine%GearSideP%FaceGear%ModifySurf,gear%HOffset)
    
    
    
    
    gear%SideNotation=-1
    call TestTCAObj%init()
    call FaceGearTCA_GetFaceGearSurf_TAN(TestTCAObj,gear,TestMachine%GearSideN%FaceGear%ModifySurf,0d0)   
    
    call GenAndExportFaceGearEaseOffSurfByObj_TAN(TestTCAObj,'D:\WorkSpace\HengXiang\120\TCAData\EaseOffFaceN\')
    
    !call ExportMatrixToFile_Tan(TestEaseOffSurf,'D:\WorkSpace\HengXiang\120\TCAData\EaseOffFaceP.dat')
    !call 

    
    
    
    !!TestMachineDev%CUX=0.8
    !!TestMachineDev%CUY=0.4
    !!TestRCount=9
    !!TestHCount=5
    !!call GenInterpDevMeasureRH_TAN(2.0,2.0,1.5,1.5,0.0,0.,0.,0.,TestRCount,TestHCount, TestMachine%GearSideP%FaceGear,TestRHTable)
    !!allocate(Testvector3(2*TestRCount*TestHCount))
    !!Testvector3=0
    !!call GenInterpSurfDevVarVector_TAN(TestRHTable,TestMachine%GearSideP%FaceGear,TestMachineDev,Testvector3(1:TestRCount*TestHCount))
    !!call GenInterpSurfDevVarVector_TAN(TestRHTable,TestMachine%GearSideN%FaceGear,TestMachineDev,Testvector3((TestRCount*TestHCount+1):2*TestRCount*TestHCount)) 
    !!call CalOriginDevByTwoSideInterp_Tan(2.0,2.0,1.5,1.5,0.0,0.,0.,0.,TestRCount,TestHCount, Testvector3,TestMachine,testMachineDev2)
    !
    !!call ImportKLGearMeasurePointFile_TAN('D:\WorkSpace\HengXiang\120\Measure\TestPoint\Testpointgear.dat',TestNCInPointTable)
    end program main