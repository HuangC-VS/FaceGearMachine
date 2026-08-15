!    !TCA����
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
    use HC_NewAddedParam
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
    use TAN_FaceRoller  ! ���£�ʹ�úϲ����TAN_FaceRollerģ��
    use TAN_MachineWorm
    use TAN_MachineModify
    use TAN_MachineWormModify   ! ���£�ʹ���µ�ģ����
    use iso_c_binding, only: c_ptr, c_f_pointer,c_loc
    implicit none
    type(FaceGearPair_Tan),target::testFaceGear,testFaceGear2
    type(FaceGearMain_Tan)::TestMachine
    type(FaceMachineDev_TAN)::TestMachineDev,testMachineDev2
    type(c_ptr),pointer::testFunPtr(:)
    type(FaceCutPara_Tan)::testCutParaP,testCutParaN
    type(FaceGearPairInput_Tan)::gear,tmpGearPara
    type(HC_NewParam_Tan)::newParam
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
    type(FaceRoller_Tan)::TestMachineRoughRoller  ! ���£�ʹ�úϲ����FaceRoller_Tan����
    type(FaceRoller_Tan)::TestMachineFineRoller
    type(MachineModify_TAN)::TestMachineModify
    type(machineBase_Tan)::TestMachineBase
    type(MachineWormModify_TAN)::TestMachineWormModifyP,TestMachineWormModifyN
    type(MachineWormExCircle_TAN)::TestMachineWormExCircle
    type(vector_array_real)::TestNCInPointTable(4),TestNCOutPointList
    type(vector_array_real),allocatable::TmpNCPointStorageTable(:)
    real::testThetaG2RangeTable(2,2)
    real::testThetaG3Range(2)
    real,allocatable::testThetaG3List(:)!Ϊ��������֤��0�ĵ�
    real,allocatable::TestFineModifyEndStorage(:,:)!���ӹ��������˵��洢
    real,allocatable::TestFineThetaG3Range(:)!ThetaG3��Χ
    real,allocatable::TestFineThetaG3List(:)!���ӹ�ThetaG3�洢
    type(vector_array_real)::TmpTotalRoughSortedCoor!�ּӹ�������ʱ�洢
    type(vector_array_real),allocatable::TmpPointTable(:)!��ʱ�洢������,��������
    type(vector_array_real),allocatable::TestFineModifyNCCoor(:)!�����ߵ㣬ǰ���1�У���Ӧ�𵶺��˵�
    real,allocatable::TestFineModifyStorageCoorList(:,:)!���޵��𵶺��˵�������ʱ�洢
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
    
        
!    ������������
    !���ָ���������  
    gear%SideNotation = 1
    gear%beta = -90*degree
    gear%alphan = 25*degree
    gear%Mn = 5.3d0
    gear%Z1 = 19.0d0!�ӹ�����
    gear%Z12= 19.0d0!��Ƴ��ֳ���
    gear%Z2 = 80.0d0
    gear%BB = 480.0-396.0
    gear%HaX = 6.625/5.3!1.25d0
    gear%HfX = 1.0!1.0d0
    gear%R1=396/2 !������ھ�
    gear%R2=480/2 !������⾶
    gear%InvNormalModify=0.00 !����������������
    ! ���ֻ���������ֵ
    gear%Dg = 160.24d0
    gear%AlphanTooth = 25.0305*degree
    !gear%AlphanTooth = 25.000001*degree
    !gear%AlphanTooth = 25.0*degree
    gear%Sg = 0.8d0
    gear%Hg = 1.0d0
    gear%Tg = 45.0d0
    gear%Ypm =-247.5d0        
    ! �ϸ˻���������ֵ
    gear%Dwa0=350.16d0  !�ϸ˳�ʼ��
    gear%DaWorm = 350.0d0    
    gear%Tw=60.d0  !�ϸ�ë�����
    gear%S=59.d0  !�ϸ��п�
    gear%deltaS=1!�뾶���������������,ͼ5��ͼ16
    gear%SideTolerence=0.02!ɰ�ֵ�ǰ����RL��ͼ16
    gear%DeltaDepthForCylinda=0.02d0  !�ϸ���Բ�����Ե���,��Ӧͼ15�ľ����������
    gear%WormN = 1.0d0
    gear%SpiralNotation = -1
    !������������,����MachineBase_TAN���������������ṹ��
    gear%ypw = -247.5d0           ! ���ֻ�׼λ��
    gear%ycw = -196.165d0         ! ɰ�ֻ�׼λ��
    gear%zbd = 1068.443d0         ! �����׼λ��
    gear%transsp = 0d0            ! ��������
    gear%xbc = 0.068d0            ! X��ƫ��
    gear%t = 60d0                 ! ��Ȳ���T
    gear%tf = 57d0                ! ��Ȳ���Tf
    gear%deltaac = 0.48d0         ! AC����ƫ��
    gear%deltaab = -0.5d0         ! AB����ƫ��  
    !�ӹ���������
    gear%Niap=41
    !ĥ�����
    gear%z0=500d0!��ʼ�Ե�ʱZ���꣬Ӧ��Ӧ����ֳݶ�λ��
    !ͼ19
    gear%CInit=0d0!��ʼ�Ե�ʱC��λ��
    gear%StartDepth=7.7!ĥ�����
    gear%TargeDepth=9!ĥ�����
    gear%DepthIncr=0.01!ĥ���������
    gear%GrindSpeed=2000!ɰ��ת��
    gear%GrindFeedSpeed=16!�����ٶ�
    gear%WormModifySpeed=245d0!�ϸ�����ת��r/min,ͼ16
    !��������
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
    !ɰ�������������ͻ�����������
    gear%IsSetWormModifyPara=0!�Ƿ��趨ԭʼ�ϸ���������,1-�趨��0-���趨
    gear%A0P=0.0 !��һ��0������ϵ����ҲҪ��Ϊ���
    gear%A1P=0.0 !��һ��1������ϵ����ҲҪ��Ϊ���
    gear%A2P=0.0 !��һ��2������ϵ����ҲҪ��Ϊ���
    gear%A0N=0.0 !�ڶ���0������ϵ����ҲҪ��Ϊ���
    gear%A1N=0.0 !�ڶ���1������ϵ����ҲҪ��Ϊ���
    gear%A2N=0.0 !�ڶ���2������ϵ����ҲҪ��Ϊ���
    gear%UYOffset=0.0 !����ԭ��Y���򲹳�����ҲҪ��Ϊ���
    gear%UZOffset=0.0 !����ԭ��Z���򲹳�����ҲҪ��Ϊ���
    gear%ReferPointX=0.0 !�ο���X���꣬���
    gear%ReferPointY=0.0 !�ο���X���꣬���
    !TCA��������
    gear%VOffset=0d0!С��������ƫ����
    gear%HOffset=0d0!���������ƫ����
    gear%JOffset=0d0!С�����߷���ƫ����    
    !�������
    gear%WormMinWidth=0.0 !�ϸ���С���
    !��̨�趨
    gear%OverCutLengthForCylinda=2d0  !�ϸ���Բ���˳�������Ŀǰ�Ȳ���ǰ������    
    gear%RoughCutCount=3 !���нǶȷָ���,Ϊ��������֤��0�ĵ�,������������û�����
    gear%TheoryInvGearRowCount=21  !�ݿ�������
    gear%TheoryInvGearColCount=11  !�ݷ������
    gear%TheoryFaceGearRowCount=21  !�ݿ�������
    gear%TheoryFaceGearColCount=41  !�ݸ߷������
    gear%TheoryWormRowCount=201  !�ϸ˿�ȷ������
    gear%TheoryWormColCount=61  !�ϸ˸߶ȷ������
    
    !gear%SideNotation=1  !��Ӧ�����棬1-Z�����棬-1-Z������
    !gear%beta=-90*degree  !������������ϸ����߼нǣ���λ��
    !gear%alphan=25*degree  !���ַ���ѹ���ǣ���λ��
    !gear%Mn=1.d0  !ģ��
    !gear%Z1=23.d0  !С���ֳ���
    !gear%Z2=86.d0  !����ֳ���
    !gear%BB=20.d0  !�ݿ�
    !gear%HaX=1.25d0  !����ϵ��
    !gear%HfX=1.d0  !����ϵ��
    !!���ֻ�������
    !gear%Dg=160.d0  !����ֱ��
    !gear%AlphanTooth=20.0*degree  !���ַ���ѹ����
    !gear%Sg=1.3d0  !���ֳݶ���
    !gear%Hg=1.0d0  !���ֳݸ�������
    !gear%Tg=45.d0  !���ֿ��
    !gear%Ypm=-247.5
    !!�ϸ˻�������
    !gear%Dwa0=250.16d0  !�ϸ˳�ʼ��
    !gear%DaWorm=250d0  !�ϸ˴�
    !gear%Tw=42.d0  !�ϸ�ë�����
    !gear%S=41.d0  !�ϸ��п�
    !gear%DeltaDepthForCylinda=0.02d0  !�ϸ���Բ�����Ե���
    !gear%OverCutLengthForCylinda=2d0  !�ϸ���Բ���˳�����
    !gear%WormN=1.d0  !�ϸ˳���
    !gear%SpiralNotation=-1!�����ʶ��-1������1����    
    !!������������,����MachineBase_TAN���������������ṹ��
    !gear%ypw = -247.5d0           ! ���ֻ�׼λ��
    !gear%ycw = -196.165d0         ! ɰ�ֻ�׼λ��
    !gear%zbd = 1068.443d0         ! �����׼λ��
    !gear%transsp = 0d0            ! ��������
    !gear%xbc = 0.068d0            ! X��ƫ��
    !gear%t = 60d0                 ! ��Ȳ���T
    !gear%tf = 57d0                ! ��Ȳ���Tf
    !gear%deltaac = 0.48d0         ! AC����ƫ��
    !gear%deltaab = -0.5d0         ! AB����ƫ��         
        
    !���������Բ���
    !TestMachineDev%CUX=0.5
    !TestMachineDev%CUY=-0.2
    !TestMachineDev%betaCorrect=0.1*degree
    TestMachineDev%CUX=0.0
    TestMachineDev%CUY=-0.0
    TestMachineDev%betaCorrect=0.0*degree
    !���۳������
    newParam%lambda=-0.5
    call GenGearPairSurfPoint_TAN(TestMachine,gear,'D:\WorkSpace\HengXiang\120\CADModel\20260630-RealData\',newParam)
    !�ӹ��������
    
    
    
    call GenGearPairMachiningNCCode_TAN(TestMachine,gear,'D:\WorkSpace\HengXiang\120\CADModel\20260630-RealData\NCCode\',newParam)
    !�������߲���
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
    !�˽����߲���
    call ExportFaceGearEndCurveSet(TestMachine%GearSideP%FaceGear,10,21,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\EndCurveP\')
    call ExportFaceGearEndCurveSet(TestMachine%GearSideN%FaceGear,10,21,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\EndCurveN\')
    
    !write(6,*) sqrt_expression_simple(0.1, 0.2, -pi/2, -50.906,3.09432)
    !�����ͷ�������
    !!���ɲ�����
    !!�����������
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
    !!���������������
    !call ExportKLGearMeasureBasicGeometryFile_TAN(TestMachine%GearSideP%FaceGear,'D:\WorkSpace\HengXiang\120\Measure\TestPoint\Testgeomgear.dat')
    
    !������������
    call GenGearPairMachiningMeasureCode_TAN(TestMachine,gear,'D:\WorkSpace\HengXiang\120\Measure\TestPoint\PointData2\',newParam)
    !TCA����
    gear%HOffset=0.0
    gear%JOffset=0
    call GenGearPairEaseOffData_TAN(TestMachine,gear,'D:\WorkSpace\HengXiang\120\CADModel\20260116-TCAModel\',newParam)
    !!call FaceGearPairMachine_ThoeryInit_TAN(TestMachine,gear)
    call GenGearPairTCAData_TAN(TestMachine,gear,'D:\WorkSpace\HengXiang\120\CADModel\20260116-TCAModel\',newParam)
    
    
    !�������������
    !������������
    !�����������
    !call ImportMeasureDataAndCalDev_TAN(TestMachine,gear,'D:\WorkSpace\HengXiang\120\Measure\TestPoint\PointData2 - Test\','D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\',tmpMidIndex,1)
    !!���γ����TCA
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
    !!�������ͽӴ����ۺϺ���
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
    !    pTestVecor4(:,1),&!1-���룬2-5 С�ֺʹ���UV��6-11 С�ֺʹ��ֵ�
    !    testErrorCode,&
    !    1,1)
    !!call CalOneAngContBySurfDist_Tan([TestPinRotAng*gear%z12/gear%z2,TestTCAObj%FaceRotAxisAndApex],&
    !!    [TestPinRotAng,TestTCAObj%InvRotAxisAndApex],&
    !!    TestTCAObj%ModifyFaceSurf,&
    !!    TestTCAObj%InvGearSurf,&
    !!    pTestVecor4(:,2),&!1-���룬2-5 С�ֺʹ���UV��6-11 С�ֺʹ��ֵ�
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
    call FaceGearTCA_GetFaceGearSurf_TAN(TestTCAObj,gear,TestMachine%GearSideN%FaceGear%ModifySurf,gear%HOffset,newParam)
    !call FaceGearTCA_SetInitRotAng_TAN(TestTCAObj)
    
    call FaceGearTCA_GetInvGearSurf_TAN(TestTCAObj,gear,TestMachine%GearSideN%FaceGear%RMean)
    call ExportUGSurfPoint(TestTCAObj%InvGearSurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20260116-TCAModel\TCAInvSurfN.dat')
    call ExportUGSurfPoint(TestTCAObj%ModifyFaceSurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20260116-TCAModel\TCAFaceSurfN.dat')
    !�������ͽӴ����ۺϺ���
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
    !!    TestContDisUVPointList(:,1),&!1-���룬2-5 С�ֺʹ���UV��6-11 С�ֺʹ��ֵ�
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
    !������
    !call GenFaceGearEaseOffSurf_TAN(TestTCAObj%DesignGearPair%FaceGear%ModifySurf,TestTCAObj%ModifyFaceSurf,41,21,TestTCAObj%DesignGearPair%FaceGear%MachineNormalNotation,TestEaseOffSurf)
    
    
    
    !
    call GenAndExportFaceGearEaseOffSurfByObj_TAN(TestTCAObj,'D:\WorkSpace\HengXiang\120\TCAData\EaseOffFaceP\')    
    call FaceGearTCA_GetFaceGearSurf_TAN(TestTCAObj,gear,TestMachine%GearSideP%FaceGear%ModifySurf,gear%HOffset,newParam)
    
    
    
    
    gear%SideNotation=-1
    call TestTCAObj%init()
    call FaceGearTCA_GetFaceGearSurf_TAN(TestTCAObj,gear,TestMachine%GearSideN%FaceGear%ModifySurf,0d0,newParam)
    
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