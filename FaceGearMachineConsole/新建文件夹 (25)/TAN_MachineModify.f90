module TAN_MachineModify
    implicit none    
    ! 机床基本参数结构体 (原MachineBase_TAN)
    type :: MachineBase_TAN
        real :: ypw = -247.5d0           ! 滚轮基准位置
        real :: ycw = -196.165d0         ! 砂轮基准位置
        real :: zbd = 1068.443d0         ! 轴向基准位置
        real :: transsp = 0d0            ! 传动参数
        real :: xbc = 0.068d0            ! X轴偏置
        real :: t = 60d0                 ! 厚度参数T
        real :: tf = 57d0                ! 厚度参数Tf
        real :: deltaac = 0.48d0         ! AC方向偏差
        real :: deltaab = -0.5d0         ! AB方向偏差
    contains
        procedure :: init => machineBaseInitialize
    end type MachineBase_TAN
    
    ! 外圆修整参数结构体
    type :: MachineModify_TAN
        ! 滚轮坐标系到绝对坐标系偏置量
        real :: uYFix = 0d0
        real :: uZFix = 0d0        
        ! 蜗轮坐标系基本偏置量
        real :: wormXOffset = 0d0
        real :: wormYOffset = 0d0        
        ! 虚拟齿轮与滚轮相切的基本偏量
        real :: raHeightOffset = 0d0
        real :: ra = 51d0                    ! 虚拟齿轮有效的x坐标最大值        
        ! 安全坐标
        real :: safeUX = 0d0
        real :: safeUYNegative = 0d0
        real :: safeUYPositive = 0d0
        real :: safeUZ = 0d0        
        ! 固定偏置量
        real :: wormXFixOffset = 0d0
        real :: wormZFixOffset = 0d0
        real :: wormOAUZ = 0d0
        
    contains
        procedure :: init => machineModifyInitialize
        procedure :: FWormExternalOffset => FWormExternalOffset_TAN
        procedure :: WormExternalModifyRollCoorOffsetAtZNegative => WormExternalModifyRollCoorOffsetAtZNegative_TAN
        procedure :: FGetWormMachineCoor => FGetWormMachineCoor_TAN
        procedure :: FConvertOneWayPointToDoubleWayList => FConvertOneWayPointToDoubleWayList_TAN
        procedure :: FGenNCCodeByPointList => FGenNCCodeByPointList_TAN
    end type MachineModify_TAN

contains
    
    ! 初始化机床基本参数
    subroutine machineBaseInitialize(this, inYpw, inYcw, inZbd, inTranssp, inXbc, inT, inTf, inDeltaac, inDeltaab)
        implicit none
        class(MachineBase_TAN), intent(inout) :: this
        real, intent(in) :: inYpw, inYcw, inZbd, inTranssp, inXbc
        real, intent(in) :: inT, inTf, inDeltaac, inDeltaab
        
        this%ypw = inYpw
        this%ycw = inYcw
        this%zbd = inZbd
        this%transsp = inTranssp
        this%xbc = inXbc
        this%t = inT
        this%tf = inTf
        this%deltaac = inDeltaac
        this%deltaab = inDeltaab
    end subroutine machineBaseInitialize
    
    ! 初始化外圆修整参数
    subroutine machineModifyInitialize(this, inRa, inUYFix, inUZFix)
        implicit none
        class(MachineModify_TAN), intent(inout) :: this
        real, intent(in) :: inRa, inUYFix, inUZFix
        
        this%ra = inRa
        this%uYFix = inUYFix
        this%uZFix = inUZFix
    end subroutine machineModifyInitialize
    
    ! FWormExternalOffset函数 - 对应Mathematica中的FWormExternalOffset
    subroutine FWormExternalOffset_TAN(this, xw, zw, xr, zr, toothHeightAxisOffset, wormOffset)
        implicit none
        class(MachineModify_TAN), intent(in) :: this
        real, intent(in) :: xw, zw     ! 砂轮坐标点
        real, intent(in) :: xr, zr     ! 滚轮坐标点
        real, intent(in) :: toothHeightAxisOffset
        real, intent(out) :: wormOffset(2)
        
        ! 对应Mathematica: {ToothHeightAxisOffset+xr-xw,zr-zw}
        wormOffset(1) = toothHeightAxisOffset + xr - xw
        wormOffset(2) = zr - zw
    end subroutine FWormExternalOffset_TAN
    
    ! WormExternalModifyRollCoorOffsetAtZNegative函数 - 对应Mathematica中的同名函数
    subroutine WormExternalModifyRollCoorOffsetAtZNegative_TAN(this, pointInSg, rollerRa, rollerSa, rollOffset)
        implicit none
        class(MachineModify_TAN), intent(in) :: this
        real, intent(in) :: pointInSg(2)  ! InPointInSg_ 砂轮坐标点
        real, intent(in) :: rollerRa, rollerSa  ! InRollerObj参数
        real, intent(out) :: rollOffset(2)
        
        if (pointInSg(2) < 0d0) then
            ! 说明在修整区域在滚轮坐标系Z轴负向，要用正Sa点即右侧尖点修整
            ! Return[FRollOffset[InPointInSg[[1]],InPointInSg[[2]],-InRollerObj["Ra"],InRollerObj["Sa"]/2]]
            rollOffset(1) = pointInSg(1) - (-rollerRa)
            rollOffset(2) = pointInSg(2) - (rollerSa/2d0)
        else
            ! 否则用负Sa点即左侧尖点修整
            ! Return[FRollOffset[InPointInSg[[1]],InPointInSg[[2]],-InRollerObj["Ra"],-InRollerObj["Sa"]/2]]
            rollOffset(1) = pointInSg(1) - (-rollerRa)
            rollOffset(2) = pointInSg(2) - (-rollerSa/2d0)
        end if
    end subroutine WormExternalModifyRollCoorOffsetAtZNegative_TAN
    
    ! FGetWormMachineCoor函数 - 对应Mathematica中的FGetWormMachineCoor
    subroutine FGetWormMachineCoor_TAN(this, inDa, inSwZ, wormTMeanToW, rollerDa, machineCoordinates)
        use TAN_MachineWorm
        implicit none
        class(MachineModify_TAN), intent(in) :: this
        real, intent(in) :: inDa, inSwZ, wormTMeanToW, rollerDa
        real, intent(out) :: machineCoordinates(4)
        
        real, allocatable :: tmpWormOffset(:)
        real, allocatable :: transformMatrix(:,:), point(:)
        
        allocate(tmpWormOffset(2))
        allocate(transformMatrix(4,4), point(4))
        
        ! tmpWormOffset=FWormExternalOffset[InDa/2,InSwZ-InWormObj["TMeanToW"],-InRollerObj["Da"]/2,0,InMachineModifyExternalObj["RaHeightOffset"]]
        call this%FWormExternalOffset(inDa/2d0, inSwZ - wormTMeanToW, -rollerDa/2d0, 0d0, this%raHeightOffset, tmpWormOffset)
        
        ! mmSrForExternal[0,InMachineModifyExternalObj["UYFix"],InMachineModifyExternalObj["UZFix"]].mrSwExternal[...].{0,0,0,1}
        transformMatrix = 0d0
        transformMatrix(1,2) = 1d0
        transformMatrix(2,3) = 1d0
        transformMatrix(3,1) = 1d0
        transformMatrix(4,4) = 1d0
        
        ! 设置平移量
        transformMatrix(1,4) = 0d0
        transformMatrix(2,4) = this%uYFix
        transformMatrix(3,4) = this%uZFix
        
        ! 输入点
        point = [0d0, 0d0, 0d0, 1d0]
        
        ! 进行坐标变换
        machineCoordinates(1) = 0d0
        machineCoordinates(2) = tmpWormOffset(2) + this%uYFix
        machineCoordinates(3) = 0d0 + this%uZFix
        machineCoordinates(4) = 1d0
        
        deallocate(tmpWormOffset, transformMatrix, point)
        
    end subroutine FGetWormMachineCoor_TAN
    
    ! FConvertOneWayPointToDoubleWayList函数 - 对应Mathematica中的同名函数
    subroutine FConvertOneWayPointToDoubleWayList_TAN(this, inPointTable, numRows, numCols, outPointList, outTotalPoints)
        implicit none
        class(MachineModify_TAN), intent(in) :: this
        integer, intent(in) :: numRows, numCols
        real, intent(in) :: inPointTable(:,:,:)  ! InPointTable_
        integer, intent(out) :: outTotalPoints
        real, allocatable, intent(out) :: outPointList(:,:)
        
        integer :: tmpTotalPointCount, tmpIndexStart, tmpIndexEnd, i, j
        
        ! 计算总点数
        tmpTotalPointCount = 0
        do i = 1, numRows
            tmpTotalPointCount = tmpTotalPointCount + numCols
        end do
        
        allocate(outPointList(4, tmpTotalPointCount))
        outTotalPoints = tmpTotalPointCount
        
        tmpIndexStart = 0
        tmpIndexEnd = 0
        
        do i = 1, numRows
            if (mod(i, 2) == 1) then
                ! 奇数行：正序
                tmpIndexStart = tmpIndexEnd + 1
                tmpIndexEnd = tmpIndexStart + numCols - 1
                do j = 1, numCols
                    outPointList(:, tmpIndexStart + j - 1) = inPointTable(:, i, j)
                end do
            else
                ! 偶数行：倒序
                tmpIndexStart = tmpIndexEnd + 1
                tmpIndexEnd = tmpIndexStart + numCols - 1
                do j = 1, numCols
                    outPointList(:, tmpIndexStart + j - 1) = inPointTable(:, i, numCols - j + 1)
                end do
            end if
        end do
        
    end subroutine FConvertOneWayPointToDoubleWayList_TAN
    
    ! FGenNCCodeByPointList函数 - 对应Mathematica中的同名函数
    subroutine FGenNCCodeByPointList_TAN(this, inPointList, numPoints, inMoveAxisList, outNCCodeList)
        implicit none
        class(MachineModify_TAN), intent(in) :: this
        integer, intent(in) :: numPoints
        real, intent(in) :: inPointList(4, numPoints)  ! InPointList_
        integer, intent(in) :: inMoveAxisList(3)       ! InMoveAxisList_ 运动轴
        character(len=100), intent(out) :: outNCCodeList(numPoints)
        
        integer :: i
        character(len=20) :: xStr, yStr, zStr
        
        do i = 1, numPoints
            outNCCodeList(i) = "G01"
            
            ! If[InMoveAxisList[[1]]==1," X"<>ToString[InPointList[[i,1]]],""]
            if (inMoveAxisList(1) == 1) then
                write(xStr, '(F10.3)') inPointList(1, i)
                outNCCodeList(i) = trim(outNCCodeList(i)) // " X" // trim(adjustl(xStr))
            end if
            
            ! If[InMoveAxisList[[2]]==1," Y"<>ToString[InPointList[[i,2]]],""]
            if (inMoveAxisList(2) == 1) then
                write(yStr, '(F10.3)') inPointList(2, i)
                outNCCodeList(i) = trim(outNCCodeList(i)) // " Y" // trim(adjustl(yStr))
            end if
            
            ! If[InMoveAxisList[[3]]==1," Z"<>ToString[InPointList[[i,3]]],""]
            if (inMoveAxisList(3) == 1) then
                write(zStr, '(F10.3)') inPointList(3, i)
                outNCCodeList(i) = trim(outNCCodeList(i)) // " Z" // trim(adjustl(zStr))
            end if
        end do
        
    end subroutine FGenNCCodeByPointList_TAN

end module TAN_MachineModify