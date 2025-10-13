program main
    use TAN_NumericAlgebra
    use TAN_BasicFunction
    use TAN_FaceGearPair
    use TAN_FaceGear
    use TAN_InvGear
    use TAN_CubicSurf
    use ConvexHull2D
    use convex_hull_graham
    use TAN_FaceGearPairMachine
    use TAN_MachineRoller
    use TAN_MachineWorm
    use TAN_MachineModify
    !use TAN_WormEndFace
    use iso_c_binding, only: c_ptr, c_f_pointer,c_loc
    implicit none
    type(FaceGearPair_Tan),target::testFaceGear,testFaceGear2
    type(FaceGearPairMachine_TAN)::TestMachine
    type(FaceMachineDev_TAN)::TestMachineDev,testMachineDev2
    type(c_ptr),pointer::testFunPtr(:)
    type(FaceGearPairInput_Tan)::gear
    type(FaceCutPara_Tan)::testCutPara
    integer::i,j
    REAL::testCoor(10)
    real,pointer::ptestHList(:),ptestTList(:),pTestInvPoint(:,:,:),pTestPoint(:,:,:)
    real,allocatable,target::testVector(:),testVector2(:),Testvector3(:)
    real,allocatable,target::TestMatrix(:,:),TestvectorMachine(:)
    integer::testHCount=21,testTCount=15
    real,target::TestThetaG2,TestH
    real,allocatable::TestOutPointTable(:,:,:)
    type(MachineWorm_TAN)::TestMachineWorm
    type(MachineRoller_TAN)::TestMachineRoller
    type(MachineModify_TAN)::TestMachineModify
    type(machineBase_Tan)::TestMachineBase
    
    
    integer, allocatable :: hull(:)
        real :: points(2, 5)
    allocate(ptestHList(testHCount))
    allocate(ptestTList(testTCount))
    allocate(pTestInvPoint(4,testTCount,testHCount))
    allocate(pTestPoint(4,41,29))
    allocate(testFunPtr(5))
    allocate(TestvectorMachine(90))
    
    allocate(TestMatrix(90,4))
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
        
    ! 蜗杆基本参数赋值
    gear%DaWorm = 250.0d0
    gear%WormN = 1.0d0
    gear%SpiralNotation = -1
    call testCutPara%init(1.0)
    call TestMachine%GearSideP%DefinePara(gear)
    call TestMachine%GearSideP%GenBasicFace()
    gear%SideNotation=-1
    call TestMachine%GearSideN%DefinePara(gear)
    call TestMachine%GearSideN%GenBasicFace()
    !call GenSensitiveMatrixForOneSide_TAN(162.,182.,9,-51.,-42.,5,testFaceGear%FaceGear,TestMatrix(1:45,1:3))
    !齿廓偏差测试
    write(6,*)'第一面齿廓偏差测试'
    call GetWormProfileCutPara_Tan(TestMachine%GearSideP%InvGear,TestMachine%GearSideP%Worm,TestMachine%GearSideP%Worm%CutPara)
    write(6,*) TestMachine%GearSideP%Worm%CutPara%ItgCoef
    write(6,*)'第二面齿廓偏差测试'
    call GetWormProfileCutPara_Tan(TestMachine%GearSideN%InvGear,TestMachine%GearSideN%Worm,TestMachine%GearSideN%Worm%CutPara)
    write(6,*) TestMachine%GearSideN%Worm%CutPara%ItgCoef
    write(6,*)'机床坐标偏差测试'
    call GenDevVarVector_TAN(162.,182.,9,-51.,-42.,5,TestMachine%GearSideP%FaceGear,TestMachineDev,TestvectorMachine(1:45))    
    write(6,*) TestMatrix(1:45,4)
    write(6,*)'第二面机床坐标偏差测试'

    call GenDevVarVector_TAN(162.,182.,9,-51.,-42.,5,TestMachine%GearSideN%FaceGear,TestMachineDev,TestvectorMachine(46:90))
    !write(6,*) TestMatrix(46:90,4)
    call CalOriginDevByTwoSide_Tan(9,5,TestvectorMachine,TestMachine,TestMachine%MachineDev)
    !测量曲面生成
    write(6,*)'测量曲面生成'
    call GenFaceGearMeasurePointByRH_Tan(162.,182.,9,-51.,-42.,5,TestMachine%GearSideP%FaceGear)
    call GenFaceGearDevSurfObjByDevVector_Tan(TestvectorMachine(1:45),TestMachine%GearSideP%FaceGear)
    call ExportUGSurfPoint(TestMachine%GearSideP%FaceGear%DevSurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FDevFaceSurf.dat')
    !计算文本4测试
    TestvectorMachine(1:45)=0d0
    call GenFaceGearDevSurfObjByDevVector_Tan(TestvectorMachine(1:45),TestMachine%GearSideP%FaceGear)
    call ExportUGSurfPoint(TestMachine%GearSideP%FaceGear%DevSurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FDevFaceSurf.dat')
    CALL TestMachine%GearSideP%FaceGear%DevSurf%CalPoint(171.2,-47.,TestvectorMachine)
    write(6,*) MesheEquFaceToothCorrect(0.1,171.2,-47.,TestMachine%GearSideP%FaceGear%DevSurf, testMachineDev2, TestMachine%GearSideP%FaceGear )
    call GenV12InS2FaceToothCorrectMatrixByObj_TAN(0.1,TestMachine%GearSideP%FaceGear,testMachineDev,TestMatrix(1:3,1:4))
    write(6,*) TestvectorMachine(1:3)
    write(6,*) GetInvSurfByFaceToothCorrectZ_TAN(0.1,171.2,-47.,TestMachine%GearSideP%FaceGear%DevSurf, testMachineDev2, TestMachine%GearSideP%FaceGear)
    call CalTheta1AndRRByFaceToothCorrect_TAN([0.242277,172.],-49.5,0.0,TestMachine%GearSideP%FaceGear%DevSurf, testMachineDev2, TestMachine%GearSideP%FaceGear,TestMatrix(1:2,1))
    call GetWormProfileCutParaByFaceToothCorrect_TAN(TestMachine%GearSideP%FaceGear%DevSurf, testMachineDev2, TestMachine%GearSideP%FaceGear,TestMachine%GearSideP%Worm,TestMachine%GearSideP%Worm%CutPara)
    
    call TestMachineWorm%init(250.16, 250.0, 42.0, 41.0, 0.02, 2.0)
    call TestMachineRoller%init(1.3, 160.0,20*degree, 1.0, 1.2, 45.0, -247.5, 1068.443)
    call TestMachineBase%init(-247.5, -196.165, 1068.443, 0.0, 0.068, 60.0, 57.0, 0.48, -0.5)
    
    !call mmrSmw_matrix(pi/2,0.,0.,0.,-0.5, -138., 29.315,TestMatrix(1:4,1:4))
    !call PrintMatrixByDeviceNum_Tan(TestMatrix(1:4,1:4),6)

!    call GenDevVarVector_TAN(162.,182.,9,-51.,-42.,5,testFaceGear%FaceGear,TestMachineDev,TestMatrix(1:45,4))
!    write(6,*) TestMatrix(1:45,4)
!    write(6,*)'第二面齿廓偏差测试'
!    gear%SideNotation=-1
!    call DefineFaceGearPairParaByObj_Tan(gear,testFaceGear)
!    call GenFaceGearPairBasicFace_Tan(testFaceGear)
!    call GetWormProfileCutPara_Tan(testFaceGear%InvGear,testFaceGear%Worm,testFaceGear%Worm%CutPara)
!    write(6,*)'机床坐标偏差测试'
!
!    TestMatrix=0
!    call GenSensitiveMatrixForOneSide_TAN(162.,182.,9,-51.,-42.,5,testFaceGear%FaceGear,TestMatrix(1:45,1:3))
!    call GenDevVarVector_TAN(162.,182.,9,-51.,-42.,5,testFaceGear%FaceGear,TestMachineDev,TestMatrix(1:45,4))
!        write(6,*) TestMatrix(1:45,4)
!    write(6,*)'第二面机床坐标偏差测试'
!    !第二面
!    gear%SideNotation=-1
!    call DefineFaceGearPairParaByObj_Tan(gear,testFaceGear2)
!    call GenFaceGearPairBasicFace_Tan(testFaceGear2)
!    call GenSensitiveMatrixForOneSide_TAN(162.,182.,9,-51.,-42.,5,testFaceGear2%FaceGear,TestMatrix(46:90,1:3))
!    call GenDevVarVector_TAN(162.,182.,9,-51.,-42.,5,testFaceGear2%FaceGear,TestMachineDev,TestMatrix(46:90,4))
!    write(6,*) TestMatrix(46:90,4)
!    call ExportMatrixToFile_Tan(TestMatrix,'D:\WorkSpace\HengXiang\120\Data\Machine.dat')
!    !call testFaceGear%definePara(gear)
!    !    测试面齿轮
!!    
!!    call GenTheroyFaceSurfByRH_Tan(162.,182.,21,-51.,-42.,11,testFaceGear%InvGear,testFaceGear%FaceGear)
!!!    call GenCubicSurfCoorTableAtDomain_Tan(testFaceGear%ThoeryFaceGear%Surf,pTestPoint)
!!    call ExportUGSurfPoint(testFaceGear%FaceGear%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FFaceSurf.dat')
!!    call GenTheroyModifyInvSurfByRW_Tan(51.,42.,11,-10.,10.,21,testFaceGear%Worm%CutPara,testFaceGear%InvGear)
!!    call ExportUGSurfPoint(testFaceGear%InvGear%Surf,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FInvSurf.dat')
!!    call GenTheoryRollerWormSurfByThetaG2AndH_Tan(-0.46,0.3,101,-4.0,5.0,61,testFaceGear%Worm,testFaceGear%Worm)
!!    call ExportUGSurfPoint(testFaceGear%Worm%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FWormSurf.dat')
!        !蜗杆修整参数反调
!    
!    
!    !!初始距离
!    !
!    ! call GetWormMachineOuterProfileDist_Tan(testFaceGear%InvGear,testFaceGear%Worm,21,testFaceGear%Worm%InvProfile)
!    !
!    !!反调后再计算
!    !call FitWormModifyPara_Tan(testFaceGear%InvGear%Alphan,testFaceGear%Worm%InvProfile%data(3:4,:),testFaceGear%Worm%CutPara,testFaceGear%Worm%CutPara)
!    !
!    !call GenTheoryRollerWormSurfByThetaG2AndH_Tan(-0.46,0.3,101,-4.0,5.0,61,testFaceGear%Worm,testFaceGear%Worm)    
!    !call GetWormMachineOuterProfileDist_Tan(testFaceGear%InvGear,testFaceGear%Worm,21,testFaceGear%Worm%InvProfile)
!    !call ExportUGCurvePoint_Tan(testFaceGear%Worm%InvProfile%data(1:2,:),'D:\WorkSpace\HengXiang\120\Data\FWormInvLine.dat')
!    
!    
!    write(6,*)'机床坐标偏差测试'
!    !allocate(TestMatrix(90,3))
!    !call GenSensitiveMatrixForOneSide_TAN(162.,182.,9,-51.,-42.,5,testFaceGear%FaceGear,TestMatrix(1:45,:))
!
!    
!!    call CalTheoryFaceToothPara_Tan(1,-90.*Degree,25.*Degree,4.,23.,86.,20.,1.25,1.,testFaceGear)
!!!    call DefineFaceRollerPara_Tan(160.,20*degree,1.3,1.0,45.,testFaceGear)
!!!    call DefineFaceWormPara_Tan(250.,-1,testFaceGear)
!!!    测试标准渐开线
!!    call InvSurf_Tan(1.,40.,2.,testCoor)
!!!    write(6,*) testCoor(1:4)
!!!    !testFaceGear%SideNotation=1
!!    !write(6,*) GetInvParaByRadius_Tan(testFaceGear%InvGear%rm1, testFaceGear%InvGear%SideNotation*0.1, testFaceGear%InvGear%rb)
!!!    !write(6,*) GetInvParaByRadius_Tan(testFaceGear%ra1, 0.1, testFaceGear%rb)
!!!    write(6,*) GetInvParaByRadius_Tan(1., 0.1, testFaceGear%ThoeryInvGear%rb)
!!!    
!!!    write(6,*) [testFaceGear%tInDf1,testFaceGear%tInDm1,testFaceGear%tInDa1]
!!!    write(6,*) IniRotFor_Tan(testFaceGear%rm1,testFaceGear%ThoeryInvGear%rb,1) 
!!!    call BuildArithmeticList_Tan(testFaceGear%FaceGearRMin,testFaceGear%FaceGearRMax,ptestHList)
!!!    call BuildArithmeticList_Tan(testFaceGear%tInDf1,testFaceGear%tInDa1,ptestTList)
!!!    call GenInvSurfPointCloud_Tan(ptestTList,ptestHList,testFaceGear%ThoeryInvGear%rb,pTestInvPoint,testFaceGear%ThoeryInvGear%InitialAngle)
!!!    call ExportUGSurfPoint(pTestInvPoint,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FInvSurf.dat')
!!!    call ExplicitFaceGearSurf_Tan(1.,testFaceGear%tInDm1,testFaceGear%ThoeryInvGear%rb,testFaceGear%beta,testFaceGear%i21,pTestInvPoint(:,1,1))
!!!    write(6,*) pTestInvPoint(:,1,1)
!!!    write(6,*) GetFydByRH_Tan(166.,-51., testFaceGear%ThoeryInvGear%rb, testFaceGear%beta, testFaceGear%i21) 
!!!    
!!!    测试面齿轮
!!    call GenTheroyFaceSurfByRH_Tan(162.,182.,21,-51.,-42.,11,testFaceGear%InvGear,testFaceGear%FaceGear)
!!!    call GenCubicSurfCoorTableAtDomain_Tan(testFaceGear%ThoeryFaceGear%Surf,pTestPoint)
!!    call ExportUGSurfPoint(testFaceGear%FaceGear%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FFaceSurf.dat')
!!!    call ExportUGSurfPoint(pTestPoint,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FFaceSurf.dat')
!!!    !write(6,*) FTheoryModifyInvRadius_Tan(1., 0., 46., 0., 0.436332, 0., 46.)
!!!    !write(6,*) FTheoryModifyInvRadiusWithObj_Tan(1.,testFaceGear)
!!!    write(6,*)  GetModifyThetaGdByInvR_Tan(51.,testFaceGear) 
!!!    call BuildArithmeticListAndCreatSpace_Tan(1.0,2.0,5,ptestTList)
!!!    !call CalInvInSgXYCoorForTheoryModifySimple_Tan(-0.238311, 4.19881, testFaceGear%CutPara%cc,  testFaceGear%CutPara%itg, testFaceGear%CutPara%aa, testFaceGear%alphan, ptestTList)
!!    !修形渐开线
!!    call testFaceGear%Worm%CutPara%init(testFaceGear%InvGear%rm1)
!!    CALL GenTheroyModifyInvSurfByRW_Tan(51.,42.,11,-10.,10.,21,testFaceGear%Worm%CutPara,testFaceGear%InvGear)
!!    call ExportUGSurfPoint(testFaceGear%InvGear%Surf,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FInvSurf.dat')
!!
!!    !蜗杆参数定义    
!!    call testFaceGear%Worm%Roller%DefinePara(160.,testFaceGear%FaceGear%sideNotation*20*degree,1.3,1.0,45.)
!!    call testFaceGear%Worm%Roller%calcPara(testFaceGear%InvGear)
!!    testFaceGear%Worm%Roller%rcm=testFaceGear%Worm%Roller%GetRcm(testFaceGear%InvGear%hf1)
!!    call testFaceGear%Worm%DefinePara(1.,250.,-1)
!!    call testFaceGear%Worm%CalcPara(testFaceGear%InvGear,testFaceGear%FaceGear%Z2)
!!    TestThetaG2=0
!!    TestH=0
!!    testFunPtr(1)=c_loc(TestThetaG2)
!!    testFunPtr(2)=c_loc(TestH)
!!    testFunPtr(3)=c_loc(testFaceGear%Worm)
!!    ptestTList(1)=-1
!!    write(6,*) AuxiliaryMeshEquForwtForthetaG1ForRoll_Tan(ptestTList(1:1),testFunPtr)  
!!!    write(6,*) GetRollerThetaG1ByThetaG2H_Tan(0., 0.,testFaceGear,0.)
!!!    !write(6,*) GetRollerThetaG1ByThetaG2H_Tan(-4d-3, -0.1,testFaceGear,0.)
!!!    
!!!    !call ExportUGSurfPoint(pTestPoint,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FWormSurf.dat')
!!    !蜗杆面
!!    call GenTheoryRollerWormSurfByThetaG2AndH_Tan(-0.46,0.3,101,-4.0,5.0,61,testFaceGear%Worm,testFaceGear%Worm)
!!!    !得到距离
!!
!!!
!!    call ExportUGSurfPoint(testFaceGear%Worm%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FWormSurf.dat')
!!!    call ExportUGSurfPoint(testFaceGear%Worm%CoorTable(1:3,:,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FWormSurf.dat')
!!!    !write(6,*) AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan(ptestTList(1:1),testFunPtr)    
!!    !call Cal2DCubicSplineVectorNormalWithExpand_Tan(0.444163,testFaceGear%InvGear%Curve,ptestTList)
!!!    !call CalCubicSplineInterpVector_Tan(0.21346,testFaceGear%ThoeryInvGear%Curve,ptestTList)
!!!    ptestTList(1)=0.0
!!!    !write(6,*) FindPointToCubicSplineMinL2DistancePower_Tan([-45.,0.],testFaceGear%ThoeryInvGear%Curve,ptestTList(1),InOptNormalPlus=-1)
!!    
!!    !蜗杆修整参数反调
!!    !初始距离
!!        call GetWormMachineOuterProfileDist_Tan(testFaceGear%InvGear,testFaceGear%Worm,21,testFaceGear%Worm%InvProfile)
!!    !反调后再计算
!!        call FitWormModifyPara_Tan(testFaceGear%InvGear%Alphan,testFaceGear%Worm%InvProfile%data(3:4,:),testFaceGear%Worm%CutPara,testFaceGear%Worm%CutPara)
!!        call GenTheoryRollerWormSurfByThetaG2AndH_Tan(-0.46,0.3,101,-4.0,5.0,61,testFaceGear%Worm,testFaceGear%Worm)
!!    
!!    call GetWormMachineOuterProfileDist_Tan(testFaceGear%InvGear,testFaceGear%Worm,21,testFaceGear%Worm%InvProfile)
!!    call ExportUGCurvePoint_Tan(testFaceGear%Worm%InvProfile%data(1:2,:),'D:\WorkSpace\HengXiang\120\Data\FWormInvLine.dat')
!!    !机床坐标偏差测试
!    write(6,*)'机床坐标偏差测试'
!    TestMachineDev%CUY=0
!    
!    !call testFaceGear%FaceGear%CalMachineT( 1., 165.,testFaceGear%InvGear,TestMachineDev,ptestTList(1),ptestTList(2) )
!    !write(6,*) GetFydByFaceRMachine_TAN(162.,-41.,testFaceGear%InvGear,testFaceGear%FaceGear,TestMachineDev)
!    !!call testFaceGear%FaceGear%CalRotAngMachine(TestMachineDev)
!    !write(6,*) FFaceGearRotAngleMachine_Tan(testFaceGear%FaceGear,TestMachineDev)
!    !call GenDevFaceSurfByRH_Tan(162.,182.,9,-51.,-42.,5,testFaceGear%FaceGear,TestMachineDev,TestOutPointTable)
!    !ptestTList(1)=172
!    !ptestTList(2)=-46.5
!    !write(6,*) FindPointToCubicSurfMinL2DirectedDistance_Tan([-174.40286166326,12.27517305730,-44.08980127225],testFaceGear%FaceGear%Surf,-1,ptestTList)
!    !allocate(Testvector2(6))    
!    !allocate(testVector3(5))
!    !allocate(testVector(9*5))
!    !Testvector2=[162.,182.,9.,-51.,-42.,5.]
!    !testVector3=0d0
!    !testFunPtr(1)=c_loc(testFaceGear%FaceGear)
!    !testFunPtr(2)=c_loc(Testvector2)
!    !testVector3(2)=1
!    !call AuxiliaryCalDevCoefToFaceSurfDist_TAN(testVector3,testVector,testFunPtr)
!    !deallocate(TestMatrix)
!    !allocate(TestMatrix(45,3))
!    !call GenSensitiveMatrixForOneSide_TAN(162.,182.,9,-51.,-42.,5,testFaceGear%FaceGear,TestMatrix)
!    !!定义第二个齿面
!    !call CalTheoryFaceToothPara_Tan(-1,-90.*Degree,25.*Degree,4.,23.,86.,20.,1.25,1.,testFaceGear2)
!    !call GenTheroyFaceSurfByRH_Tan(162.,182.,21,-51.,-42.,11,testFaceGear2%InvGear,testFaceGear2%FaceGear)
!    !call ExportUGSurfPoint(testFaceGear2%FaceGear%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MahineTool\FFaceSurf2.dat')
!    !
!    !call testFaceGear2%Worm%CutPara%init(testFaceGear2%InvGear%rm1)
!    !CALL GenTheroyModifyInvSurfByRW_Tan(51.,42.,11,-10.,10.,21,testFaceGear2%Worm%CutPara,testFaceGear2%InvGear)
!    !call ExportUGSurfPoint(testFaceGear2%InvGear%Surf,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FInvSurf2.dat')
!    
!        
!    !call CalFaceGear1PointByRHMachine_Tan(162.,-41.,testFaceGear%InvGear,testFaceGear%FaceGear,TestMachineDev,pTestPoint(:,1,1))
!    !write(6,*) testFaceGear%FaceGear%GetFydByRMachine(162.,-41.,testFaceGear%InvGear,TestMachineDev)
!!    
!!
!!points(:,1) = [0.0, 0.0]
!!points(:,2) = [0.4, 0.4]
!!points(:,3) = [1.0, 1.0]
!!points(:,4) = [0.0, 1.0]
!!points(:,5) = [0.5, 0.5]
!!call graham_scan(points,hull)
!!!call convex_hull(points, hull, hull_size)
!!print *, "Convex hull indices:"
!!do i = 1, SIZE(hull)
!!    print *, hull(i), points(:,hull(i))
!!end do
!!    deallocate(ptestHList)
!!    deallocate(ptestTList)
!!    deallocate(pTestInvPoint)
!!    deallocate(pTestPoint)

end program main