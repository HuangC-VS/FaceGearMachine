module TAN_MachineModifyExCircle
    implicit none
    
    ! 外圆修整计算类
    type :: MachineModifyExCircle_TAN
        ! 蜗轮坐标系基本偏置量
        real :: wormXOffset = 0d0
        real :: wormYOffset = 0d0
        
        ! 虚拟齿轮与滚轮相切的基本偏量
        real :: raHeightOffset = 0d0
        
        ! 滚轮坐标系到绝对坐标系偏置量
        real :: uYFix = 0d0
        real :: uZFix = 0d0
        
    contains
        procedure :: init => machineModifyExCircleInitialize
        procedure :: FWormExternalOffset => FWormExternalOffset_TAN
        procedure :: WormExternalModifyRollCoorOffsetAtZNegative => WormExternalModifyRollCoorOffsetAtZNegative_TAN
        procedure :: FGetWormMachineCoor => FGetWormMachineCoor_TAN
    end type MachineModifyExCircle_TAN

contains
    
    ! 初始化外圆修整计算参数
    subroutine machineModifyExCircleInitialize(this, inWormXOffset, inWormYOffset, inRaHeightOffset, inUYFix, inUZFix)
        implicit none
        class(MachineModifyExCircle_TAN), intent(inout) :: this
        real, intent(in) :: inWormXOffset, inWormYOffset, inRaHeightOffset
        real, intent(in) :: inUYFix, inUZFix        
        this%wormXOffset = inWormXOffset
        this%wormYOffset = inWormYOffset
        this%raHeightOffset = inRaHeightOffset
        this%uYFix = inUYFix
        this%uZFix = inUZFix
    end subroutine machineModifyExCircleInitialize
    
    ! FWormExternalOffset函数 - 对应Mathematica中的FWormExternalOffset
    subroutine FWormExternalOffset_TAN(this, xw, zw, xr, zr, toothHeightAxisOffset, wormOffset)
        implicit none
        class(MachineModifyExCircle_TAN), intent(in) :: this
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
        class(MachineModifyExCircle_TAN), intent(in) :: this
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
        implicit none
        class(MachineModifyExCircle_TAN), intent(in) :: this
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

end module TAN_MachineModifyExCircle