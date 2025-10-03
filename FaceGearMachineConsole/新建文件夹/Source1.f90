
    !use TAN_NumericAlgebra
    !use TAN_BasicFunction
    !use TAN_TheoryFaceTooth
    !use TAN_TheoryInvGear
    !use TAN_CubicSurf
    !use ConvexHull2D
    !use convex_hull_graham
    use iso_c_binding, only: c_ptr, c_f_pointer,c_loc
    !use TAN_FaceRoller
    !use TAN_FaceWorm
    !use TAN_FaceCutPara
    !use TAN_TheoryModifyInv
    implicit none
    !type(FaceGear_Tan),target::testFaceGear
    type(c_ptr),pointer::testFunPtr(:)
    integer::i,j
    REAL::testMatrix(4,4),testCoor(10)
    real,pointer::ptestHList(:),ptestTList(:),pTestInvPoint(:,:,:),pTestPoint(:,:,:)
    integer::testHCount=21,testTCount=15
    real,target::TestThetaG2,TestH
    integer, allocatable :: hull(:)
        real :: points(2, 5)
    allocate(ptestHList(testHCount))
    allocate(ptestTList(testTCount))
    allocate(pTestInvPoint(4,testTCount,testHCount))
    allocate(pTestPoint(4,41,29))
    allocate(testFunPtr(5))
!    
!    
!    
!    call GenCoorTransMatrixByZXRotAng_Tan(1.,testMatrix,[1.,2.,3.])
!    call PrintMatrixByDeviceNum_Tan(testMatrix,6)
!    call CalTheoryFaceToothPara_Tan(1,-90.*Degree,25.*Degree,4.,23.,86.,20.,1.25,1.,1.,testFaceGear)
!    call DefineFaceRollerPara_Tan(160.,20*degree,1.3,1.0,45.,testFaceGear)
!    call DefineFaceWormPara_Tan(250.,-1,testFaceGear)
!    
!    call InvSurf_Tan(1.,40.,2.,testCoor)
!    write(6,*) testCoor(1:4)
!    !testFaceGear%SideNotation=1
!    !write(6,*) GetInvParaByRadius_Tan(testFaceGear%rm1, testFaceGear%SideNotation*0.1, testFaceGear%rb)
!    !write(6,*) GetInvParaByRadius_Tan(testFaceGear%ra1, 0.1, testFaceGear%rb)
!    write(6,*) GetInvParaByRadius_Tan(1., 0.1, testFaceGear%StandardInv%rb)
!    
!    write(6,*) [testFaceGear%tInDf1,testFaceGear%tInDm1,testFaceGear%tInDa1]
!    write(6,*) IniRotFor_Tan(testFaceGear%rm1,testFaceGear%StandardInv%rb,1) 
!    call BuildArithmeticList_Tan(testFaceGear%FaceGearRMin,testFaceGear%FaceGearRMax,ptestHList)
!    call BuildArithmeticList_Tan(testFaceGear%tInDf1,testFaceGear%tInDa1,ptestTList)
!    call GenInvSurfPointCloud_Tan(ptestTList,ptestHList,testFaceGear%StandardInv%rb,pTestInvPoint,testFaceGear%StandardInv%InitialAngle)
!    call ExportUGSurfPoint(pTestInvPoint,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FInvSurf.dat')
!    call ExplicitFaceGearSurf_Tan(1.,testFaceGear%tInDm1,testFaceGear%StandardInv%rb,testFaceGear%beta,testFaceGear%i21,pTestInvPoint(:,1,1))
!    write(6,*) pTestInvPoint(:,1,1)
!    write(6,*) GetFydByRH_Tan(166.,-51., testFaceGear%StandardInv%rb, testFaceGear%beta, testFaceGear%i21) 
!    
!    
!    call GenTheroyFaceSurfByRH_Tan(162.,182.,21,-51.,-42.,11,testFaceGear,testFaceGear%ThoeryFaceGear)
!    call GenCubicSurfCoorTableAtDomain_Tan(testFaceGear%ThoeryFaceGear%Surf,pTestPoint)
!    !call ExportUGSurfPoint(testFaceGear%ThoeryFaceSurf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FFaceSurf.dat')
!    call ExportUGSurfPoint(pTestPoint,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FFaceSurf.dat')
!    write(6,*) FTheoryModifyInvRadius_Tan(1., 0., 46., 0., 0.436332, 0., 46.)
!    write(6,*) FTheoryModifyInvRadiusWithObj_Tan(1.,testFaceGear)
!    write(6,*)  GetModifyThetaGdByInvR_Tan(51.,testFaceGear) 
!    call BuildArithmeticListAndCreatSpace_Tan(1.0,2.0,5,ptestTList)
!    !call CalInvInSgXYCoorForTheoryModifySimple_Tan(-0.238311, 4.19881, testFaceGear%CutPara%cc,  testFaceGear%CutPara%itg, testFaceGear%CutPara%aa, testFaceGear%alphan, ptestTList)
!    CALL GenTheroyModifyInvSurfByRW_Tan(51.,42.,11,-10.,10.,21,testFaceGear,testFaceGear%ThoeryModifyInvGear)
!    !call PrintMatrixByDeviceNum_Tan(testFaceGear%ThoeryModifyInvGear%Surf(1:3,:,2),6,1)
!    call ExportUGSurfPoint(testFaceGear%ThoeryModifyInvGear%Surf,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FInvSurf.dat')
!    call CalInvInSgXYForTheoryModifySimpleByObj_Tan(0.21346, testFaceGear,ptestTList) 
!    !call DefineFaceRollerPara_Tan(160.,20*degree,1.3,1.0,45.,testFaceGear)
!    TestThetaG2=-4d-3   
!    TestH=-0.1
!    testFunPtr(1)=c_loc(TestThetaG2)
!    testFunPtr(2)=c_loc(TestH)
!    testFunPtr(3)=c_loc(testFaceGear)
!    ptestTList(1)=0.
!    write(6,*) AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan(ptestTList(1:1),testFunPtr)  
!    write(6,*) GetRollerThetaG1ByThetaG2H_Tan(0., 0.,testFaceGear,0.)
!    !write(6,*) GetRollerThetaG1ByThetaG2H_Tan(-4d-3, -0.1,testFaceGear,0.)
!    
!    !call ExportUGSurfPoint(pTestPoint,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FWormSurf.dat')
!    call GenTheoryRollerWormSurfByThetaG2AndH_Tan(-0.46,0.3,101,-4.0,5.0,61,testFaceGear,testFaceGear%Worm)
!    call GenCubicSurfCoorTableAtDomain_Tan(testFaceGear%Worm%Surf,pTestPoint)
!    !do i=1,SIZE(testFaceGear%Worm%CoorTable,2) 
!    !    do j=1,SIZE(testFaceGear%Worm%CoorTable,3)
!    !        call testFaceGear%M1SwForMachinePlusCoor(0.,testFaceGear%Worm%CoorTable(:,I,j),testFaceGear%Worm%CoorTable(:,I,j))
!    !    end do
!    !end do
!    !�õ�����
!    call GetWormMachineOuterProfileDist_Tan(testFaceGear,21,testFaceGear%Worm%InvProfile)
!
!    !call ExportUGSurfPoint(testFaceGear%Worm%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FWormSurf.dat')
!    call ExportUGSurfPoint(testFaceGear%Worm%CoorTable(1:3,:,:),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FWormSurf.dat')
!    !write(6,*) AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan(ptestTList(1:1),testFunPtr)    
!    call Cal2DCubicSplineVectorNormalWithExpand_Tan(0.444163,testFaceGear%ThoeryModifyInvGear%Curve,ptestTList)
!    !call CalCubicSplineInterpVector_Tan(0.21346,testFaceGear%ThoeryModifyInvGear%Curve,ptestTList)
!    ptestTList(1)=0.0
!    !write(6,*) FindPointToCubicSplineMinL2DistancePower_Tan([-45.,0.],testFaceGear%ThoeryModifyInvGear%Curve,ptestTList(1),InOptNormalPlus=-1)
!    !�������ټ���
!        call FitWormModifyPara_Tan(testFaceGear%Alphan,testFaceGear%Worm%InvProfile%data(3:4,:),testFaceGear%CutPara,testFaceGear%CutPara)
!        call GenTheoryRollerWormSurfByThetaG2AndH_Tan(-0.46,0.3,101,-4.0,5.0,61,testFaceGear,testFaceGear%Worm)
!    call GetWormMachineOuterProfileDist_Tan(testFaceGear,21,testFaceGear%Worm%InvProfile)
!    call ExportUGCurvePoint_Tan(testFaceGear%Worm%InvProfile%data(1:2,:),'D:\WorkSpace\HengXiang\120\Data\FWormInvLine.dat')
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

    end