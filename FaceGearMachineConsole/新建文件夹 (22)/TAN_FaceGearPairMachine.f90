
    module TAN_FaceGearPairMachine
    use TAN_FaceGearPair
    use TAN_FaceGear
    implicit none
    type::FaceGearPairMachine_Tan
        type(FaceGearPair_TAN)::GearSideP!Z轴正面齿轮
        type(FaceGearPair_TAN)::GearSideN!Z轴负面齿轮
        type(FaceMachineDev_TAN)::MachineDev!机床坐标系误差
    end type FaceGearPairMachine_Tan
    contains
    !通过两齿轮面求机床坐标系原点偏差
    subroutine CalOriginDevByTwoSide_Tan(InRCount,InHCount,InDevVector,InObj,OutDevObj)
    use TAN_BasicFunction
    use TAN_NumericAlgebra
    implicit none
    type(FaceGearPairMachine_Tan)::InObj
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
    call PrintMatrixByDeviceNum_Tan(pTmpMatrix((Count1Side+1):(2*Count1Side),:),6)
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
    end module TAN_FaceGearPairMachine