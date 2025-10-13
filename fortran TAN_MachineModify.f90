module TAN_MachineModify
    implicit none
    
    ! 机床基本参数结构体 (原TAN_MachineBase)
    type :: TAN_MachineBase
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
        procedure :: initialize => machineBaseInitialize
    end type TAN_MachineBase
    
    ! 外圆修整参数结构体
    type :: TAN_MachineModify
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
        procedure :: initialize => machineModifyInitialize
        procedure :: calculateOffsets => machineModifyCalculateOffsets
        procedure :: setSafePositions => machineModifySetSafePositions
        procedure :: getWormMachineCoordinates => machineModifyGetWormMachineCoordinates
        procedure :: generateExternalTrajectory => machineModifyGenerateExternalTrajectory
        procedure :: wormExternalModifyRollCoorOffsetAtZNegative => machineModifyWormExternalModifyRollCoorOffsetAtZNegative
        procedure :: fWormExternalOffset => machineModifyFWormExternalOffset
    end type TAN_MachineModify

contains
    
    ! 初始化机床基本参数
    subroutine machineBaseInitialize(this, inYpw, inYcw, inZbd, inTranssp, &
                                     inXbc, inT, inTf, inDeltaac, inDeltaab)
        implicit none
        class(TAN_MachineBase), intent(inout) :: this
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
        class(TAN_MachineModify), intent(inout) :: this
        real, intent(in) :: inRa, inUYFix, inUZFix
        
        this%ra = inRa
        this%uYFix = inUYFix
        this%uZFix = inUZFix
    end subroutine machineModifyInitialize
    
    ! 计算偏置量 (对应Mathematica中的FWormExternalOffset函数)
    subroutine machineModifyCalculateOffsets(this, wormDia, wormTMean, rollerDia, raHeightOffset)
        implicit none
        class(TAN_MachineModify), intent(inout) :: this
        real, intent(in) :: wormDia, wormTMean, rollerDia, raHeightOffset
        
        this%raHeightOffset = raHeightOffset
        ! 根据Mathematica中的FWormExternalOffset函数计算偏置量
        this%wormXOffset = raHeightOffset - rollerDia/2d0 - wormDia/2d0
        this%wormYOffset = -wormTMean
    end subroutine machineModifyCalculateOffsets
    
    ! 设置安全位置
    subroutine machineModifySetSafePositions(this, safePositions)
        implicit none
        class(TAN_MachineModify), intent(inout) :: this
        real, intent(in) :: safePositions(4)  ! [UX, UY_Negative, UY_Positive, UZ]
        
        this%safeUX = safePositions(1)
        this%safeUYNegative = safePositions(2)
        this%safeUYPositive = safePositions(3)
        this%safeUZ = safePositions(4)
    end subroutine machineModifySetSafePositions
    
    ! 滚轮坐标偏置计算 (对应Mathematica中的WormExternalModifyRollCoorOffsetAtZNegative函数)
    subroutine machineModifyWormExternalModifyRollCoorOffsetAtZNegative(this, pointInSg, rollerRa, rollerSa, rollOffset)
        use TAN_MachineRoller
        implicit none
        class(TAN_MachineModify), intent(in) :: this
        real, intent(in) :: pointInSg(2)  ! 砂轮坐标点
        real, intent(in) :: rollerRa, rollerSa
        real, intent(out) :: rollOffset(2)
        
        if (pointInSg(2) < 0d0) then
            ! 说明在修整区域在滚轮坐标系Z轴负向，要用正Sa点即右侧尖点修整
            rollOffset(1) = pointInSg(1) - (-rollerRa)
            rollOffset(2) = pointInSg(2) - (rollerSa/2d0)
        else
            ! 否则用负Sa点即左侧尖点修整
            rollOffset(1) = pointInSg(1) - (-rollerRa)
            rollOffset(2) = pointInSg(2) - (-rollerSa/2d0)
        end if
    end subroutine machineModifyWormExternalModifyRollCoorOffsetAtZNegative
    
    ! 蜗杆外圆偏置计算 (对应Mathematica中的FWormExternalOffset函数)
    subroutine machineModifyFWormExternalOffset(this, xw, zw, xr, zr, toothHeightAxisOffset, wormOffset)
        implicit none
        class(TAN_MachineModify), intent(in) :: this
        real, intent(in) :: xw, zw     ! 砂轮坐标点
        real, intent(in) :: xr, zr     ! 滚轮坐标点
        real, intent(in) :: toothHeightAxisOffset
        real, intent(out) :: wormOffset(2)
        
        wormOffset(1) = toothHeightAxisOffset + xr - xw
        wormOffset(2) = zr - zw
    end subroutine machineModifyFWormExternalOffset
    
    ! 获取蜗杆在机床坐标系中的位置 (对应Mathematica中的FGetWormMachineCoor函数)
    subroutine machineModifyGetWormMachineCoordinates(this, inDa, inSwZ, wormTMeanToW, &
                                                      rollerDa, machineCoordinates)
        implicit none
        class(TAN_MachineModify), intent(in) :: this
        real, intent(in) :: inDa, inSwZ, wormTMeanToW, rollerDa
        real, intent(out) :: machineCoordinates(4)
        
        real, allocatable :: tmpWormOffset(:)
        real, allocatable :: transformMatrix(:,:), point(:)
        
        allocate(tmpWormOffset(2))
        allocate(transformMatrix(4,4), point(4))
        
        ! 计算蜗杆偏置量
        call this%fWormExternalOffset(inDa/2d0, inSwZ - wormTMeanToW, &
                                      -rollerDa/2d0, 0d0, this%raHeightOffset, tmpWormOffset)
        
        ! 构建变换矩阵 (对应Mathematica中的mmSrForExternal)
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
        
    end subroutine machineModifyGetWormMachineCoordinates
    
    ! 生成外圆加工轨迹 (对应Mathematica中的轨迹生成部分)
    subroutine machineModifyGenerateExternalTrajectory(this, machineWorm, machineRoller, &
                                                       trajectoryPoints, numPoints)
        use TAN_MachineWorm
        use TAN_MachineRoller
        implicit none
        class(TAN_MachineModify), intent(in) :: this
        type(TAN_MachineWorm), intent(in) :: machineWorm
        type(TAN_MachineRoller), intent(in) :: machineRoller
        integer, intent(in) :: numPoints
        real, intent(out) :: trajectoryPoints(4, numPoints)
        
        integer :: i, cutNumber
        real, allocatable :: daList(:), cutSwZEdgeLim(:)
        real, allocatable :: machineCoords(:)
        
        allocate(daList(numPoints), cutSwZEdgeLim(2))
        allocate(machineCoords(4))
        
        ! 计算切削次数和进刀坐标
        cutNumber = int((machineWorm%dwa0 - 2*machineWorm%deltaDepthForCylinda - &
                        machineWorm%dwa)/2/machineWorm%deltaDepthForCylinda) + 1
        
        ! 设置切削边界
        cutSwZEdgeLim(1) = -machineWorm%tw/2d0 - machineWorm%overCutLengthForCylinda - &
                           machineRoller%sg/2d0
        cutSwZEdgeLim(2) = machineWorm%tw/2d0 + machineWorm%overCutLengthForCylinda + &
                           machineRoller%sg/2d0
        
        ! 生成进刀直径列表
        do i = 1, min(cutNumber, numPoints)
            daList(i) = machineWorm%dwa0 - 2*machineWorm%deltaDepthForCylinda - &
                        (i-1) * (machineWorm%dwa0 - machineWorm%dwa) / (cutNumber - 1)
        end do
        
        ! 生成轨迹点
        do i = 1, min(numPoints, cutNumber)
            call this%getWormMachineCoordinates(daList(i), cutSwZEdgeLim(1), &
                                                machineWorm%tMeanToW, machineRoller%da, &
                                                machineCoords)
            trajectoryPoints(:, i) = machineCoords
        end do
        
        deallocate(daList, cutSwZEdgeLim, machineCoords)
        
    end subroutine machineModifyGenerateExternalTrajectory

end module TAN_MachineModify