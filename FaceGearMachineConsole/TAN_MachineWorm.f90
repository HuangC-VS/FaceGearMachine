module TAN_MachineWorm
    implicit none
    
    type :: MachineWorm_TAN
        real :: dwa0 = 250.16d0                      ! 蜗杆初始外径
        real :: dwa = 250d0                          ! 蜗杆目标外径
        real :: tw = 42d0                            ! 蜗杆毛坯厚度
        real :: s = 41d0                             ! 蜗杆刃宽
        real :: tMeanToW = 0d0                       ! 到蜗杆中心的距离
        real :: deltaDepthForCylinda = 0.02d0        ! 外圆修整吃刀量
        real :: overCutLengthForCylinda = 2d0        ! 两端超切量
        real :: invExternalOffsetBaseX = 0d0         ! 蜗杆外圆加工时基本偏置量X
        real :: invExternalOffsetBaseY = 0d0         ! 蜗杆外圆加工时基本偏置量Y
        real :: XOffset = 0d0                      ! 蜗杆X方向加工时候的偏置量
        
    contains
        procedure :: init => machineWormInitialize
        procedure :: calculateTMeanToW => machineWormCalculateTMeanToW
        procedure :: setExternalOffset => machineWormSetExternalOffset
    end type MachineWorm_TAN

contains
    
    ! 初始化蜗杆参数
    subroutine machineWormInitialize(this, inDwa0, inDwa, inTw, inS,inDeltaDepth, inOverCutLength,InModifyXOffset)
        implicit none
        class(MachineWorm_TAN), intent(inout) :: this
        real, intent(in) :: inDwa0, inDwa, inTw, inS
        real, intent(in) :: inDeltaDepth, inOverCutLength 
        real, intent(in) :: InModifyXOffset
        this%dwa0 = inDwa0
        this%dwa = inDwa
        this%tw = inTw
        this%s = inS
        this%deltaDepthForCylinda = inDeltaDepth
        this%overCutLengthForCylinda = inOverCutLength
        this%XOffset = InModifyXOffset
    end subroutine machineWormInitialize
    
    ! 计算到蜗杆中心的距离
    subroutine machineWormCalculateTMeanToW(this, inTf, inT)
        implicit none
        class(MachineWorm_TAN), intent(inout) :: this
        real, intent(in) :: inTf, inT
        
        this%tMeanToW = inTf + inT + this%tw / 2d0
    end subroutine machineWormCalculateTMeanToW
    
    ! 设置外圆加工基本偏置量
    subroutine machineWormSetExternalOffset(this, offsetX, offsetY)
        implicit none
        class(MachineWorm_TAN), intent(inout) :: this
        real, intent(in) :: offsetX, offsetY        
        this%invExternalOffsetBaseX = offsetX
        this%invExternalOffsetBaseY = offsetY
    end subroutine machineWormSetExternalOffset

end module TAN_MachineWorm