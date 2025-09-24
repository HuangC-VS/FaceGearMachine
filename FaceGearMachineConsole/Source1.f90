
    use TAN_NumericAlgebra
    use TAN_BasicFunction
    use TAN_TheoryFaceTooth
    use TAN_TheoryInvGear
    implicit none
    type(FaceGear_Tan)::testFaceGear
    REAL::testMatrix(4,4),testCoor(10)
    real,pointer::ptestHList(:),ptestTList(:),pTestInvPoint(:,:,:)
    integer::testHCount=21,testTCount=15
    allocate(ptestHList(testHCount))
    allocate(ptestTList(testTCount))
    allocate(pTestInvPoint(4,testTCount,testHCount))
    
    
    call GenCoorTransMatrixByZXRotAng_Tan(1.,testMatrix,[1.,2.,3.])
    call PrintMatrixByDeviceNum_Tan(testMatrix,6)
    call CalTheoryFaceToothPara_Tan(1,-90.*Degree,25.*Degree,4.,23.,86.,20.,1.25,1.,1.,testFaceGear)
    call InvSurf_Tan(1.,40.,2.,testCoor)
    write(6,*) testCoor(1:4)
    !testFaceGear%SideNotation=1
    !write(6,*) GetInvParaByRadius_Tan(testFaceGear%rm1, testFaceGear%SideNotation*0.1, testFaceGear%rb)
    !write(6,*) GetInvParaByRadius_Tan(testFaceGear%ra1, 0.1, testFaceGear%rb)
    write(6,*) GetInvParaByRadius_Tan(1., 0.1, testFaceGear%rb)
    
    write(6,*) [testFaceGear%tInDf1,testFaceGear%tInDm1,testFaceGear%tInDa1]
    write(6,*) IniRotFor_Tan(testFaceGear%rm1,testFaceGear%rb,1) 
    call BuildArithmeticList_Tan(testFaceGear%FaceGearRMin,testFaceGear%FaceGearRMax,ptestHList)
    call BuildArithmeticList_Tan(testFaceGear%tInDf1,testFaceGear%tInDa1,ptestTList)
    call GenInvSurfPointCloud_Tan(ptestTList,ptestHList,testFaceGear%rb,pTestInvPoint,testFaceGear%InvRotAngle)
    call ExportUGSurfPoint(pTestInvPoint,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FInvSurf.dat')
    call ExplicitFaceGearSurf_Tan(1.,testFaceGear%tInDm1,testFaceGear%rb,testFaceGear%beta,testFaceGear%i21,pTestInvPoint(:,1,1))
    write(6,*) pTestInvPoint(:,1,1)
    deallocate(ptestHList)
    deallocate(ptestTList)
    deallocate(pTestInvPoint)

    end