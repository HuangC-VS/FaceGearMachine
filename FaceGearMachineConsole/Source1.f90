program main
    use TAN_NumericAlgebra
    use TAN_BasicFunction
    use TAN_FaceGearPair
    use TAN_FaceGear
    use TAN_InvGear
    use TAN_CubicSurf
    use ConvexHull2D
    use convex_hull_graham
    use TAN_MachineRoller
    use TAN_MachineWormModify
    use TAN_MachineModify
    use iso_c_binding, only: c_ptr, c_f_pointer,c_loc
    implicit none
    type(FaceGearPair_Tan),target::testFaceGear,testFaceGear2
    type(FaceMachineDev_TAN)::TestMachineDev
    type(c_ptr),pointer::testFunPtr(:)
    integer::i,j
    REAL::testCoor(10)
    real,pointer::ptestHList(:),ptestTList(:),pTestInvPoint(:,:,:),pTestPoint(:,:,:)
    real,allocatable,target::testVector(:),testVector2(:),Testvector3(:)
    real,allocatable,target::TestMatrix(:,:)
    integer::testHCount=21,testTCount=15
    real,target::TestThetaG2,TestH
    real,allocatable::TestOutPointTable(:,:,:)
    integer, allocatable :: hull(:)
        real :: points(2, 5)
    
    ! 新增：演示 MachineRoller_TAN 和 MachineWormModify_TAN
    type(MachineRoller_TAN) :: testRoller, outputRoller
    type(MachineWormModify_TAN) :: testWormModify
    type(MachineModify_TAN) :: testMachineModify
    real :: testTheoryPT(4,2), testMachineCoords(5)
    
    allocate(ptestHList(testHCount))
    allocate(ptestTList(testTCount))
    allocate(pTestInvPoint(4,testTCount,testHCount))
    allocate(pTestPoint(4,41,29))
    allocate(testFunPtr(5))
    
!    
!    
!    
!    基本参数定义
    call CalTheoryFaceToothPara_Tan(-1,-90.*Degree,25.*Degree,4.,23.,86.,20.,1.25,1.,testFaceGear)
!    call DefineFaceRollerPara_Tan(160.,20*degree,1.3,1.0,45.,testFaceGear)
!    call DefineFaceWormPara_Tan(250.,-1,testFaceGear)
!    测试标准渐开线
    call InvSurf_Tan(1.,40.,2.,testCoor)
!    write(6,*) testCoor(1:4)
!    !testFaceGear%SideNotation=1
    write(6,*) GetInvParaByRadius_Tan(testFaceGear%InvGear%rm1, testFaceGear%InvGear%SideNotation*0.1, testFaceGear%InvGear%rb)
!    !write(6,*) GetInvParaByRadius_Tan(testFaceGear%ra1, 0.1, testFaceGear%rb)
!    write(6,*) GetInvParaByRadius_Tan(1., 0.1, testFaceGear%ThoeryInvGear%rb)
!    
!    write(6,*) [testFaceGear%tInDf1,testFaceGear%tInDm1,testFaceGear%tInDa1]
!    write(6,*) IniRotFor_Tan(testFaceGear%rm1,testFaceGear%ThoeryInvGear%rb,1) 
!    call BuildArithmeticList_Tan(testFaceGear%FaceGearRMin,testFaceGear%FaceGearRMax,ptestHList)
!    call BuildArithmeticList_Tan(testFaceGear%tInDf1,testFaceGear%tInDa1,ptestTList)
!    call GenInvSurfPointCloud_Tan(ptestTList,ptestHList,testFaceGear%ThoeryInvGear%rb,pTestInvPoint,testFaceGear%ThoeryInvGear%InitialAngle)
!    call ExportUGSurfPoint(pTestInvPoint,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FInvSurf.dat')
!    call ExplicitFaceGearSurf_Tan(1.,testFaceGear%tInDm1,testFaceGear%ThoeryInvGear%rb,testFaceGear%beta,testFaceGear%i21,pTestInvPoint(:,1,1))
!    write(6,*) pTestInvPoint(:,1,1)
!    write(6,*) GetFydByRH_Tan(166.,-51., testFaceGear%ThoeryInvGear%rb, testFaceGear%beta, testFaceGear%i21) 
!    
!    测试面齿轮
    call GenTheroyFaceSurfByRH_Tan(162.,182.,21,-51.,-42.,11,testFaceGear%InvGear,testFaceGear%FaceGear)
!    call GenCubicSurfCoorTableAtDomain_Tan(testFaceGear%ThoeryFaceGear%Surf,pTestPoint)
    call ExportUGSurfPoint(testFaceGear%FaceGear%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FFaceSurf.dat')
!    call ExportUGSurfPoint(pTestPoint,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FFaceSurf.dat')
!    !write(6,*) FTheoryModifyInvRadius_Tan(1., 0., 46., 0., 0.436332, 0., 46.)
!    !write(6,*) FTheoryModifyInvRadiusWithObj_Tan(1.,testFaceGear)
!    write(6,*)  GetModifyThetaGdByInvR_Tan(51.,testFaceGear) 
!    call BuildArithmeticListAndCreatSpace_Tan(1.0,2.0,5,ptestTList)
!    !call CalInvInSgXYCoorForTheoryModifySimple_Tan(-0.238311, 4.19881, testFaceGear%CutPara%cc,  testFaceGear%CutPara%itg, testFaceGear%CutPara%aa, testFaceGear%alphan, ptestTList)
    !修形渐开线
    call testFaceGear%Worm%CutPara%init(testFaceGear%InvGear%rm1)
    CALL GenTheroyModifyInvSurfByRW_Tan(51.,42.,11,-10.,10.,21,testFaceGear%Worm%CutPara,testFaceGear%InvGear)
    call ExportUGSurfPoint(testFaceGear%InvGear%Surf,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FInvSurf.dat')

    !蜗杆参数定义    
    call testFaceGear%Worm%Roller%DefinePara(160.,-20*degree,1.3,1.0,45.)
    call testFaceGear%Worm%Roller%calcPara(testFaceGear%InvGear)
    testFaceGear%Worm%Roller%rcm=testFaceGear%Worm%Roller%GetRcm(testFaceGear%InvGear%hf1)
    call testFaceGear%Worm%DefinePara(1.,250.,-1)
    call testFaceGear%Worm%CalcPara(testFaceGear%InvGear,testFaceGear%FaceGear%Z2)
    TestThetaG2=0
    TestH=0
    testFunPtr(1)=c_loc(TestThetaG2)
    testFunPtr(2)=c_loc(TestH)
    testFunPtr(3)=c_loc(testFaceGear%Worm)
    ptestTList(1)=-1
    !write(6,*) AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan(ptestTList(1:1),testFunPtr)  
!    write(6,*) GetRollerThetaG1ByThetaG2H_Tan(0., 0.,testFaceGear,0.)
!    !write(6,*) GetRollerThetaG1ByThetaG2H_Tan(-4d-3, -0.1,testFaceGear,0.)
!    
!    !call ExportUGSurfPoint(pTestPoint,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FWormSurf.dat')
    !蜗杆面
    call GenTheoryRollerWormSurfByThetaG2AndH_Tan(-0.46,0.3,101,-4.0,5.0,61,testFaceGear%Worm,testFaceGear%Worm)
!    !得到距离

!
    call ExportUGSurfPoint(testFaceGear%Worm%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FWormSurf.dat')
    
    ! ================================
    ! 演示新的 MachineRoller_TAN 功能
    ! ================================
    write(6,*) '=== 测试 MachineRoller_TAN 新的初始化函数 ==='
    
    ! 方法1：直接初始化并计算（相当于原来的 init + FGetRollerObj）
    write(6,*) '--- 方法1：直接初始化计算 ---'
    call testRoller%init(1.3d0, 160d0, 20d0*3.14159265359d0/180d0, 1d0, 1.2d0, 45d0, -247.5d0, 1d0, 4d0)
    
    write(6,*) '直接初始化后的滚轮参数:'
    write(6,*) '  外径 dg =', testRoller%dg
    write(6,*) '  压力角 alphan =', testRoller%alphan * 180d0 / 3.14159265359d0, '度'
    write(6,*) '  齿顶厚 sg =', testRoller%sg
    write(6,*) '  修整齿时直径 da =', testRoller%da
    write(6,*) '  修整齿时半径 ra =', testRoller%ra
    write(6,*) '  齿顶高 ha =', testRoller%ha
    write(6,*) '  顶高齿厚 sa =', testRoller%sa
    write(6,*) '  节点齿厚 sm =', testRoller%sm
    
    ! 测试 CutterPT 计算
    if (allocated(testRoller%CutterPT)) then
        write(6,*) '  CutterPT 位置向量:', testRoller%CutterPT(:,1)
        write(6,*) '  CutterPT 切向量:', testRoller%CutterPT(:,2)
    end if
    
    ! 方法2：基于现有 MachineRoller_TAN 创建新对象
    write(6,*) '--- 方法2：基于现有MachineRoller创建 ---'
    call outputRoller%initFromMachineRoller(testRoller, 0.5d0, 3d0)
    
    write(6,*) '基于现有对象创建的滚轮参数:'
    write(6,*) '  修整齿时直径 da =', outputRoller%da
    write(6,*) '  修整齿时半径 ra =', outputRoller%ra
    write(6,*) '  齿顶高 ha =', outputRoller%ha
    write(6,*) '  顶高齿厚 sa =', outputRoller%sa
    write(6,*) '  节点齿厚 sm =', outputRoller%sm
    
    ! 测试 FaceRoller 到 MachineRoller 的转换（如果有 FaceRoller 对象的话）
    write(6,*) '--- 方法3：基于FaceRoller创建（演示） ---'
    ! 注意：这里演示如何使用，实际使用时需要有真实的 FaceRoller 对象
    ! call outputRoller%initFromFaceRoller(someFaceRoller, 1d0, 4d0, 1d0, 1.2d0, -247.5d0)
    
    ! ================================
    ! 演示新的 MachineWormModify_TAN 功能  
    ! ================================
    write(6,*) '=== 测试 MachineWormModify_TAN ==='
    
    ! 初始化机床修整对象
    call testMachineModify%init()
    call testWormModify%init(testFaceGear%Worm, testFaceGear%Worm%CutPara, testMachineModify, outputRoller)
    
    write(6,*) '初始化完成:'
    write(6,*) '  XOffset =', testWormModify%XOffset
    write(6,*) '  SideNotation =', testWormModify%SideNotation
    write(6,*) '  EdgeZ 数组大小:', size(testWormModify%EdgeZ)
    
    ! 设置基本参数 - 对应 Mathematica 示例
    call testWormModify%SetBasicParameters(-4d0, 5d0, 51d0, 6.28d0, 74d0)
    
    write(6,*) '设置参数后:'
    write(6,*) '  hMin =', testWormModify%hMin
    write(6,*) '  hMax =', testWormModify%hMax
    write(6,*) '  HMinCut =', testWormModify%HMinCut
    write(6,*) '  HMaxCut =', testWormModify%HMaxCut
    
    ! 测试理论点计算
    if (allocated(testWormModify%TheoryTipPTForRough)) then
        write(6,*) '  理论顶端点:', testWormModify%TheoryTipPTForRough(:,1)
        write(6,*) '  理论顶端切线:', testWormModify%TheoryTipPTForRough(:,2)
    end if
    
    if (allocated(testWormModify%TheoryRootPTForRough)) then
        write(6,*) '  理论根部点:', testWormModify%TheoryRootPTForRough(:,1)
        write(6,*) '  理论根部切线:', testWormModify%TheoryRootPTForRough(:,2)
    end if
    
    ! 测试机床坐标计算 - 对应 Mathematica FGetMachineCoorByPointAtSt
    call testWormModify%FGetMachineCoorByPointAtSt( &
        0d0, 0d0, &  ! thetaG3, thetaG2
        testWormModify%TheoryTipPTForRough(:,1), testWormModify%TheoryTipPTForRough(:,2), &  ! theoryCP, theoryCT
        testMachineCoords)
    
    write(6,*) '计算的机床坐标:'
    write(6,*) '  X =', testMachineCoords(1)
    write(6,*) '  Y =', testMachineCoords(2) 
    write(6,*) '  Z =', testMachineCoords(3)
    write(6,*) '  RotA =', testMachineCoords(4)
    write(6,*) '  RotB =', testMachineCoords(5)
    
    ! 清理资源
    call testWormModify%destroy()
    call outputRoller%destroy()
    call testRoller%destroy()
    
!    call ExportUGSurfPoint(testFaceGear%Worm%CoorTable(1:3,:,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FWormSurf.dat')
!    !write(6,*) AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan(ptestTList(1:1),testFunPtr)    
    !call Cal2DCubicSplineVectorNormalWithExpand_Tan(0.444163,testFaceGear%InvGear%Curve,ptestTList)
!    !call CalCubicSplineInterpVector_Tan(0.21346,testFaceGear%ThoeryInvGear%Curve,ptestTList)
!    ptestTList(1)=0.0
!    !write(6,*) FindPointToCubicSplineMinL2DistancePower_Tan([-45.,0.],testFaceGear%ThoeryInvGear%Curve,ptestTList(1),InOptNormalPlus=-1)
    
    !!蜗杆修整参数反调
    !!初始距离
    !    call GetWormMachineOuterProfileDist_Tan(testFaceGear%InvGear,testFaceGear%Worm,21,testFaceGear%Worm%InvProfile%data,testFaceGear%Worm%InvProfile%WormInvCurve)
    !!反调后再计算
    !    call FitWormModifyPara_Tan(testFaceGear%InvGear%Alphan,testFaceGear%Worm%InvProfile%data(3:4,:),testFaceGear%Worm%CutPara,testFaceGear%Worm%CutPara)
    !    call GenTheoryRollerWormSurfByThetaG2AndH_Tan(-0.46,0.3,101,-4.0,5.0,61,testFaceGear%Worm,testFaceGear%Worm)
    !
    !call GetWormMachineOuterProfileDist_Tan(testFaceGear%InvGear,testFaceGear%Worm,21,testFaceGear%Worm%InvProfile)
    !call ExportUGCurvePoint_Tan(testFaceGear%Worm%InvProfile%data(1:2,:),'D:\WorkSpace\HengXiang\120\Data\FWormInvLine.dat')
    !!机床坐标偏差测试
    !write(6,*)'机床坐标偏差测试'
    !TestMachineDev%CUY=0
    
    !call testFaceGear%FaceGear%CalMachineT( 1., 165.,testFaceGear%InvGear,TestMachineDev,ptestTList(1),ptestTList(2) )
    !write(6,*) GetFydByFaceRMachine_TAN(162.,-41.,testFaceGear%InvGear,testFaceGear%FaceGear,TestMachineDev)
    !!call testFaceGear%FaceGear%CalRotAngMachine(TestMachineDev)
    !write(6,*) FFaceGearRotAngleMachine_Tan(testFaceGear%FaceGear,TestMachineDev)
    !call GenDevFaceSurfByRH_Tan(162.,182.,9,-51.,-42.,5,testFaceGear%FaceGear,TestMachineDev,TestOutPointTable)
    !ptestTList(1)=172
    !ptestTList(2)=-46.5
    !write(6,*) FindPointToCubicSurfMinL2DirectedDistance_Tan([-174.40286166326,12.27517305730,-44.08980127225],testFaceGear%FaceGear%Surf,-1,ptestTList)
    !allocate(Testvector2(6))    
    !allocate(testVector3(5))
    !allocate(testVector(9*5))
    !Testvector2=[162.,182.,9.,-51.,-42.,5.]
    !testVector3=0d0
    !testFunPtr(1)=c_loc(testFaceGear%FaceGear)
    !testFunPtr(2)=c_loc(Testvector2)
    !testVector3(2)=1
    !call AuxiliaryCalDevCoefToFaceSurfDist_TAN(testVector3,testVector,testFunPtr)
    allocate(TestMatrix(45,3))
    call GenSensitiveMatrixForOneSide_TAN(162.,182.,9,-51.,-42.,5,testFaceGear%FaceGear,TestMatrix)
    !定义第二个齿面
    !call CalTheoryFaceToothPara_Tan(-1,-90.*Degree,25.*Degree,4.,23.,86.,20.,1.25,1.,testFaceGear2)
    !call GenTheroyFaceSurfByRH_Tan(162.,182.,21,-51.,-42.,11,testFaceGear2%InvGear,testFaceGear2%FaceGear)
    !call ExportUGSurfPoint(testFaceGear2%FaceGear%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MahineTool\FFaceSurf2.dat')
    !
    !call testFaceGear2%Worm%CutPara%init(testFaceGear2%InvGear%rm1)
    !CALL GenTheroyModifyInvSurfByRW_Tan(51.,42.,11,-10.,10.,21,testFaceGear2%Worm%CutPara,testFaceGear2%InvGear)
    !call ExportUGSurfPoint(testFaceGear2%InvGear%Surf,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FInvSurf2.dat')
    !
        
    !call CalFaceGear1PointByRHMachine_Tan(162.,-41.,testFaceGear%InvGear,testFaceGear%FaceGear,TestMachineDev,pTestPoint(:,1,1))
    !write(6,*) testFaceGear%FaceGear%GetFydByRMachine(162.,-41.,testFaceGear%InvGear,TestMachineDev)
!    
!
!points(:,1) = [0.0, 0.0]
!points(:,2) = [0.4, 0.4]
!points(:,3) = [1.0, 1.0]
!points(:,4) = [0.0, 1.0]
!points(:,5) = [0.5, 0.5]
!call graham_scan(points,hull)
!!call convex_hull(points, hull, hull_size)
!print *, "Convex hull indices:"
!do i = 1, SIZE(hull)
!    print *, hull(i), points(:,hull(i))
!end do
!    deallocate(ptestHList)
!    deallocate(ptestTList)
!    deallocate(pTestInvPoint)
!    deallocate(pTestPoint)

end program main