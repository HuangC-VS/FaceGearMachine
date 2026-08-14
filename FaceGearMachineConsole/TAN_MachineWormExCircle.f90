module TAN_MachineWormExCircle
    use TAN_BasicCoef
    use TAN_MachineModify
    use TAN_FaceRoller
    use TAN_MachineWorm
    use vector_array_module
    implicit none
    
    ! Empty type - all functions are static
    type :: MachineWormExCircle_TAN
        real::FeedRate=1000d0!加工进给速度，单位mm/min
    contains
        ! No member variables, no methods
    end type MachineWormExCircle_TAN

contains

    !-----------------------------------------------------------------------
    ! Function: WormEXModifyCircleInSw0_TAN
    ! Purpose: External circle worm point equation coordinates
    ! Corresponds to Mathematica: WormEXModifyCircleInSw0
    !-----------------------------------------------------------------------
    function WormEXModifyCircleInSw0_TAN(Theta, Ra, WormXOffset) result(vec)
        implicit none
        real, intent(in) :: Theta, Ra, WormXOffset
        real :: vec(4)
        
        vec(1) = Ra * cos(Theta) + WormXOffset
        vec(2) = 0d0
        vec(3) = Ra * sin(Theta)
        vec(4) = 1d0
    end function WormEXModifyCircleInSw0_TAN

    !-----------------------------------------------------------------------
    ! Function: GetWormEXCirclethetaByHeightRaInSw0_TAN
    ! Purpose: Get theta by height coordinate
    ! Corresponds to Mathematica: GetWormEXCirclethetaByHeightRaInSw0
    !-----------------------------------------------------------------------
    function GetWormEXCirclethetaByHeightRaInSw0_TAN(InInvHeight, Ra) result(theta)
        implicit none
        real, intent(in) :: InInvHeight, Ra
        real :: theta
        
        theta = acos(InInvHeight / Ra)
    end function GetWormEXCirclethetaByHeightRaInSw0_TAN

    !-----------------------------------------------------------------------
    ! Function: GetWormEXCircleCoorByWidthRaInSw0_TAN
    ! Purpose: Get coordinates by width
    ! Corresponds to Mathematica: GetWormEXCircleCoorByWidthRaInSw0
    !-----------------------------------------------------------------------
    function GetWormEXCircleCoorByWidthRaInSw0_TAN(InInvWidth, Ra, WormXOffset) result(vec)
        implicit none
        real, intent(in) :: InInvWidth, Ra, WormXOffset
        real :: vec(4)
        
        vec(1) = sqrt(1d0 - InInvWidth**2 / Ra**2) * Ra + WormXOffset
        vec(2) = 0d0
        vec(3) = InInvWidth
        vec(4) = 1d0
    end function GetWormEXCircleCoorByWidthRaInSw0_TAN

    !-----------------------------------------------------------------------
    ! Subroutine: FGenInvXYListByWidthLimAndDelta_TAN
    ! Purpose: Generate double-sided tool path points based on height coordinate
    ! Corresponds to Mathematica: FGenInvXYListByWidthLimAndDelta，已验证
    !-----------------------------------------------------------------------
    subroutine FGenInvXYListByWidthLimAndDelta_TAN(InWidthLim, InHeightMax, InRa, &
                                                     InWormXOffset, InDeltaTheta, &
                                                     tmpPointTableP, tmpPointTableN)
        use TAN_BasicFunction
        implicit none
        real, intent(in) :: InWidthLim, InHeightMax, InRa, InWormXOffset, InDeltaTheta
        type(vector_array_real), intent(inout) :: tmpPointTableP, tmpPointTableN
        
        real :: tmpXMax, tmpXMin, tmpthetaMax, tmpthetaMin
        integer :: tmpPointCount, i
        real, allocatable :: tmpThetaList(:)
        real :: vec(4)
        
        ! Determine tmpXMax
        if (InHeightMax > InRa) then
            tmpXMax = InRa
        else
            tmpXMax = InHeightMax
        end if
        
        ! Get tmpXMin
        vec = GetWormEXCircleCoorByWidthRaInSw0_TAN(InWidthLim, InRa, InWormXOffset)
        tmpXMin = vec(1) - InWormXOffset
        
        ! Get theta range
        tmpthetaMax = GetWormEXCirclethetaByHeightRaInSw0_TAN(tmpXMin, InRa)
        tmpthetaMin = GetWormEXCirclethetaByHeightRaInSw0_TAN(tmpXMax, InRa)
        
        ! Calculate point count
        tmpPointCount = ceiling(abs(tmpthetaMax - tmpthetaMin) / InDeltaTheta) + 1
        if (tmpPointCount < 2) tmpPointCount = 2
        
        ! Allocate theta list
        allocate(tmpThetaList(tmpPointCount))
        
        ! Initialize point tables
        call tmpPointTableP%init(4, tmpPointCount)
        call tmpPointTableN%init(4, tmpPointCount)
        
        ! Generate left side points (negative theta)
        call BuildArithmeticList_Tan(-tmpthetaMax, -tmpthetaMin, tmpThetaList)
        do i = 1, tmpPointCount
            vec = WormEXModifyCircleInSw0_TAN(tmpThetaList(i), InRa, InWormXOffset)
            call tmpPointTableP%push_back(vec)
        end do
        
        ! Generate right side points (positive theta)
        call BuildArithmeticList_Tan(tmpthetaMax, tmpthetaMin, tmpThetaList)
        do i = 1, tmpPointCount
            vec = WormEXModifyCircleInSw0_TAN(tmpThetaList(i), InRa, InWormXOffset)
            call tmpPointTableN%push_back(vec)
        end do
        
        deallocate(tmpThetaList)
    end subroutine FGenInvXYListByWidthLimAndDelta_TAN

    !-----------------------------------------------------------------------
    ! Subroutine: FGenExCircleModifyCoorInSw0_TAN
    ! Purpose: Generate external cylinder coordinate points
    ! Corresponds to Mathematica: FGenExCircleModifyCoorInSw0
    !-----------------------------------------------------------------------
    subroutine FGenExCircleModifyCoorInSw0_TAN(InRa0, InRa, InDepthIncre, InTwP, InTwN, &
                                                TmpPointCoorList)
        use TAN_BasicFunction
        implicit none
        real, intent(in) :: InRa0, InRa, InDepthIncre, InTwP, InTwN
        type(vector_array_real), intent(inout) :: TmpPointCoorList
        
        integer :: TmpPointCount, i
        real :: TmpIncr
        real, allocatable :: TmpDepthList(:)
        type(vector_array_real), allocatable :: TmpPointCoorTable(:)
        real :: vec(4)
        
        TmpPointCount = ceiling((InRa0 - InRa) / InDepthIncre)
        TmpIncr = (InRa0 - InRa) / (TmpPointCount + 1)
        
        ! Allocate depth list
        allocate(TmpDepthList(TmpPointCount))
        call BuildArithmeticList_Tan(InRa0 - TmpIncr, InRa, TmpDepthList)
        
        ! Create table with 2 columns per layer
        allocate(TmpPointCoorTable(TmpPointCount))
        do i = 1, TmpPointCount
            call TmpPointCoorTable(i)%init(4, 2)
            
            vec = [TmpDepthList(i), 0d0, InTwP, 1d0]
            call TmpPointCoorTable(i)%push_back(vec)
            
            vec = [TmpDepthList(i), 0d0, InTwN, 1d0]
            call TmpPointCoorTable(i)%push_back(vec)
        end do
        
        ! Convert to double way list
        call FConvertOneWayPointToDoubleWayList_TAN(TmpPointCoorTable, TmpPointCoorList)
        
        ! Add return to starting position
        vec = TmpPointCoorList%get(1)
        call TmpPointCoorList%push_back(vec)
        
        ! Cleanup
        do i = 1, TmpPointCount
            call TmpPointCoorTable(i)%destroy()
        end do
        deallocate(TmpPointCoorTable)
        deallocate(TmpDepthList)
    end subroutine FGenExCircleModifyCoorInSw0_TAN

    !-----------------------------------------------------------------------
    ! Subroutine: FGenMachineCoorPointBySw0PointList_TAN
    ! Purpose: Generate machine coordinates from Sw0 point list
    ! Corresponds to Mathematica: FGenMachineCoorPointBySw0PointList
    !-----------------------------------------------------------------------
    subroutine FGenMachineCoorPointBySw0PointList_TAN(InSw0PointList, InRollerObj, &
                                                        InMachineModifyObj, InBZRatio, &
                                                        InSideNotation, ResultCoorList)
        implicit none
        type(vector_array_real), intent(in) :: InSw0PointList
        type(FaceRoller_TAN), intent(in) :: InRollerObj
        type(MachineModify_TAN), intent(in) :: InMachineModifyObj
        real, intent(in) :: InBZRatio
        integer, intent(in) :: InSideNotation
        type(vector_array_real), intent(inout) :: ResultCoorList
        
        real :: TmpRollerZ
        real :: TmpVector(5), machineCoordinates(4)
        integer :: i
        
        if (InSideNotation == 1) then
            TmpRollerZ = InRollerObj%Sa / 2d0
        else
            TmpRollerZ = -InRollerObj%Sa / 2d0
        end if
        
        call ResultCoorList%init(5, InSw0PointList%size)
        !!测试代码，需要删除
        !call InMachineModifyObj%FGetMachineCoorExternal( &
        !    175.08, &
        !    0d0, &
        !    -InRollerObj%Da / 2d0, &
        !    -TmpRollerZ, &
        !    0d0, &
        !    machineCoordinates)
        do i = 1, InSw0PointList%size
            call InMachineModifyObj%FGetMachineCoorExternal( &
                InSw0PointList%data(1, i), &
                InSw0PointList%data(3, i), &
                -InRollerObj%Da / 2d0, &
                TmpRollerZ, &
                0d0, &
                machineCoordinates)
            
            TmpVector(1:3) = machineCoordinates(1:3)
            TmpVector(4) = 0d0
            TmpVector(5) = InBZRatio * InSw0PointList%data(3, i)
            
            call ResultCoorList%push_back(TmpVector)
        end do
    end subroutine FGenMachineCoorPointBySw0PointList_TAN

    !-----------------------------------------------------------------------
    ! Subroutine: FGenExCircleModifyCoor_TAN
    ! Purpose: Generate external circle modification coordinates (Static function)
    ! Corresponds to Mathematica: FGenExCircleModifyCoor
    !-----------------------------------------------------------------------
    subroutine FGenExCircleModifyCoor_TAN(InDeltaTheta, InRollerObj, InWormObj, &
                                           InMachineModifyObj, ResultCoorList)
        use TAN_BasicFunction
        implicit none
        real, intent(in) :: InDeltaTheta
        type(FaceRoller_TAN), intent(in) :: InRollerObj
        type(MachineWorm_TAN), intent(in) :: InWormObj
        type(MachineModify_TAN), intent(in) :: InMachineModifyObj
        type(vector_array_real), intent(inout) :: ResultCoorList
        
        real :: TmpRaMax, TmpRaMin, TmpRaModifyIncre
        integer :: TmpRaModifyLineCount, i
        real, allocatable :: TmpRaList(:)
        type(vector_array_real), allocatable :: TmpInvXYLineListInSw0P(:)
        type(vector_array_real), allocatable :: TmpInvXYLineListInSw0N(:)
        type(vector_array_real) :: TmpInvXYLineListInSw0POneWay
        type(vector_array_real) :: TmpInvXYLineListInSw0NOneWay
        type(vector_array_real) :: TmpExCircleListInSw0
        type(vector_array_real), allocatable :: TmpExCircleMachineCoorTable(:)
        real :: TmpRotBZRatio
        real :: TmpVector(5)
        
        ! Calculate layer count
        ! Mathematica: TmpRaMax=Sqrt[(InMachineModifyObj["Ra"])^2+(InWormObj["Tw"]/2)^2]
        TmpRaMax = sqrt((InMachineModifyObj%Ra)**2 + (InWormObj%tw / 2d0)**2)
        TmpRaMin = InMachineModifyObj%Ra
        TmpRaModifyLineCount = ceiling((TmpRaMax - TmpRaMin) / InWormObj%deltaDepthForCylinda)
        TmpRaModifyIncre = (TmpRaMax - TmpRaMin) / (TmpRaModifyLineCount + 1)
        
        ! Allocate Ra list
        allocate(TmpRaList(TmpRaModifyLineCount))
        call BuildArithmeticList_Tan(TmpRaMax - TmpRaModifyIncre, TmpRaMin, TmpRaList)
        
        ! Allocate arrays
        allocate(TmpInvXYLineListInSw0P(TmpRaModifyLineCount))
        allocate(TmpInvXYLineListInSw0N(TmpRaModifyLineCount))
        
        ! Generate virtual coordinate point lists
        ! Mathematica: FGenInvXYListByWidthLimAndDelta[InWormObj["Tw"]/2+InWormObj["OverCutLengthForCylinda"],
        !              InMachineModifyObj["Ra"]+InWormObj["OverCutLengthForCylinda"]/8,
        !              TmpRaList[[i]], InWormObj["XOffset"], InDeltaTheta]
        do i = 1, TmpRaModifyLineCount
            call FGenInvXYListByWidthLimAndDelta_TAN( &
                InWormObj%tw / 2d0 + InWormObj%overCutLengthForCylinda, &
                InMachineModifyObj%Ra + InWormObj%overCutLengthForCylinda / 8d0, &
                TmpRaList(i), &
                InWormObj%XOffset, &
                InDeltaTheta, &
                TmpInvXYLineListInSw0P(i), &
                TmpInvXYLineListInSw0N(i))
        end do
        !write(6.*) TmpInvXYLineListInSw0P(1)%data
        ! Convert to one-way lists
        call FConvertOneWayPointToDoubleWayList_TAN(TmpInvXYLineListInSw0P, TmpInvXYLineListInSw0POneWay)
        call FConvertOneWayPointToDoubleWayList_TAN(TmpInvXYLineListInSw0N, TmpInvXYLineListInSw0NOneWay)
        
        ! External cylinder coordinates
        ! Mathematica: FGenExCircleModifyCoorInSw0[InWormObj["Dwa0"]/2, InWormObj["Dwa"]/2, 
        !              InWormObj["DeltaDepthForCylinda"], -InWormObj["Tw"]/2-InWormObj["OverCutLengthForCylinda"],
        !              InWormObj["Tw"]/2+InWormObj["OverCutLengthForCylinda"]+InRollerObj["Sa"]]
        call FGenExCircleModifyCoorInSw0_TAN( &
            InWormObj%dwa0 / 2d0, &
            InWormObj%dwa / 2d0, &
            InWormObj%deltaDepthForCylinda, &
            -InWormObj%tw / 2d0 - InWormObj%overCutLengthForCylinda, &
            InWormObj%tw / 2d0 + InWormObj%overCutLengthForCylinda + InRollerObj%Sa, &
            TmpExCircleListInSw0)
        
        ! Allocate machine coordinate table (6 segments)
        allocate(TmpExCircleMachineCoorTable(6))
        
        ! Calculate B/Z ratio
        TmpRotBZRatio = (2d0 * PI) / (2d0 / 3d0 * InRollerObj%Sa)
        
        ! Segment 1: Starting position
        call TmpExCircleMachineCoorTable(1)%init(5, 2)
        call TmpExCircleMachineCoorTable(1)%push_back(InMachineModifyObj%RetractCoor)
        call TmpExCircleMachineCoorTable(1)%push_back(InMachineModifyObj%RetractCoor)
        TmpExCircleMachineCoorTable(1)%data(1:3,2)=[AAxisClampSign,AAxisClampSign,AAxisClampSign]
        ! Segment 2: External cylinder points
        call FGenMachineCoorPointBySw0PointList_TAN(TmpExCircleListInSw0, InRollerObj, &
                                                     InMachineModifyObj, TmpRotBZRatio, 1, &
                                                     TmpExCircleMachineCoorTable(2))
        
        ! Segment 3: Positive side points
        call FGenMachineCoorPointBySw0PointList_TAN(TmpInvXYLineListInSw0POneWay, InRollerObj, &
                                                     InMachineModifyObj, TmpRotBZRatio, 1, &
                                                     TmpExCircleMachineCoorTable(3))
        ! Segment 5: Negative side points
        call FGenMachineCoorPointBySw0PointList_TAN(TmpInvXYLineListInSw0NOneWay, InRollerObj, &
                                                     InMachineModifyObj, TmpRotBZRatio, -1, &
                                                     TmpExCircleMachineCoorTable(5))
        
        ! Segment 4: Safe path from positive to negative side
        call TmpExCircleMachineCoorTable(4)%init(5, 2)
        TmpVector = TmpExCircleMachineCoorTable(3)%get(TmpExCircleMachineCoorTable(3)%size)
        TmpVector(3) = TmpExCircleMachineCoorTable(2)%data(3, 1)
        call TmpExCircleMachineCoorTable(4)%push_back(TmpVector)
        
        TmpVector(2) = TmpExCircleMachineCoorTable(5)%data(2, 1)
        TmpVector(5) = TmpExCircleMachineCoorTable(5)%data(5, 1)
        call TmpExCircleMachineCoorTable(4)%push_back(TmpVector)
        

        
        ! Segment 6: Safe path after negative side
        call TmpExCircleMachineCoorTable(6)%init(5, 3)
        TmpVector = TmpExCircleMachineCoorTable(5)%get(TmpExCircleMachineCoorTable(5)%size)
        TmpVector(3) = TmpExCircleMachineCoorTable(2)%data(3, 1)
        call TmpExCircleMachineCoorTable(6)%push_back(TmpVector)
        call TmpExCircleMachineCoorTable(6)%push_back(TmpVector)
        TmpExCircleMachineCoorTable(6)%data(1:3,TmpExCircleMachineCoorTable(6)%size)=[AAxisRelaxSign,AAxisRelaxSign,AAxisRelaxSign]
        call TmpExCircleMachineCoorTable(6)%push_back(InMachineModifyObj%RetractCoor)      
        ! Convert to one-way list
        call FConvertOneWayPointToOneWayList_TAN(TmpExCircleMachineCoorTable, ResultCoorList)
        
        ! Cleanup
        do i = 1, TmpRaModifyLineCount
            call TmpInvXYLineListInSw0P(i)%destroy()
            call TmpInvXYLineListInSw0N(i)%destroy()
        end do
        deallocate(TmpInvXYLineListInSw0P)
        deallocate(TmpInvXYLineListInSw0N)
        
        call TmpInvXYLineListInSw0POneWay%destroy()
        call TmpInvXYLineListInSw0NOneWay%destroy()
        call TmpExCircleListInSw0%destroy()
        
        do i = 1, 6
            call TmpExCircleMachineCoorTable(i)%destroy()
        end do
        deallocate(TmpExCircleMachineCoorTable)
        deallocate(TmpRaList)
    end subroutine FGenExCircleModifyCoor_TAN
       !计算进给速度
    real function GetExCircleModifyFeedSpeed_TAN(InWormRotSpeed,InZDistLengthRPM) result(ans)
        implicit none
        real, intent(in) :: InWormRotSpeed,InZDistLengthRPM
        real::tmpInvRotSpeed
        ans=abs(InWormRotSpeed*InZDistLengthRPM)
        return
    end function GetExCircleModifyFeedSpeed_TAN
    
    
    !生成外圆修整代码到文件
    subroutine GenWormExCircleNCCodeToFile_TAN(InExCircleThetaIncr,InWormRotSpeeed,InRollerObj, InWormObj, InMachineModifyObj,OutFilePath)    
    use TAN_BasicFunction, only: num_to_str
    implicit none
    real, intent(in) :: InExCircleThetaIncr
    real, intent(in) :: InWormRotSpeeed
    type(FaceRoller_TAN), intent(in) :: InRollerObj
    type(MachineWorm_TAN), intent(in) :: InWormObj
    type(MachineModify_TAN), intent(in) :: InMachineModifyObj
    character(len=*), intent(in) :: OutFilePath
    real::tmpFeedRate
    type(vector_array_real) :: tmpNCOutPointList
    call FGenExCircleModifyCoor_TAN(InExCircleThetaIncr, InRollerObj, InWormObj, InMachineModifyObj, tmpNCOutPointList)
    !进给速度
    tmpFeedRate=GetExCircleModifyFeedSpeed_TAN(InWormRotSpeeed,InRollerObj%Sa*2d0/3d0)
    open(unit=600, file=OutFilePath)
    write(600,*) "G94 F"//num_to_str(int(tmpFeedRate)) !进给速度
    close(600)
    call ExportNCCode6AxisToFile_TAN(tmpNCOutPointList,[1,1,1,1,1,0],OutFilePath,1)
    return
    end subroutine GenWormExCircleNCCodeToFile_TAN



end module TAN_MachineWormExCircle
