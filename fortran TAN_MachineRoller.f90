module TAN_MachineRoller
    use TAN_BasicCoef, only: PI
    implicit none
    
    type :: TAN_MachineRoller
        real :: sg = 1.3d0                    ! 齿顶厚
        real :: dg = 160d0                    ! 外径
        real :: alphan = 0.349065844d0        ! 压力角(弧度制，20度)
        real :: hgForWormTooth = 1d0          ! 齿形修整时滚轮高度偏移量
        real :: hgForRootClear = 1.2d0        ! 清根修整时滚轮高度偏移量
        real :: tg = 45d0                     ! 滚轮厚度
        real :: ypw = -247.5d0                ! 滚轮基准与砂轮基准W重合
        real :: zbd = 1068.443d0              ! 滚轮轴与砂轮轴B重合，对应UZFix
        
        ! 计算得到的参数
        real :: da = 0d0                      ! 修整齿时滚轮直径
        real :: ra = 0d0                      ! 修整齿时滚轮半径
        real :: ha = 0d0                      ! 修整齿时齿顶高
        real :: sa = 0d0                      ! 顶高齿厚
        real :: sm = 0d0                      ! 节点齿厚
        real :: dm = 0d0                      ! 节点半径
        real :: rm = 0d0                      ! 节点半径
        
    contains
        procedure :: initializeGeometry => machineRollerInitializeGeometry
        procedure :: calculateParameters => machineRollerCalculateParameters
        procedure :: createRollerForWorm => machineRollerCreateRollerForWorm
        procedure :: createRollerForExternal => machineRollerCreateRollerForExternal
    end type TAN_MachineRoller

contains
    
    ! 初始化几何参数
    subroutine machineRollerInitializeGeometry(this, inSg, inDg, inAlphan, &
                                               inHgForWormTooth, inHgForRootClear, &
                                               inTg, inYpw, inZbd)
        implicit none
        class(TAN_MachineRoller), intent(inout) :: this
        real, intent(in) :: inSg, inDg, inAlphan
        real, intent(in) :: inHgForWormTooth, inHgForRootClear
        real, intent(in) :: inTg, inYpw, inZbd
        
        this%sg = inSg
        this%dg = inDg
        this%alphan = inAlphan  ! 输入已为弧度制
        this%hgForWormTooth = inHgForWormTooth
        this%hgForRootClear = inHgForRootClear
        this%tg = inTg
        this%ypw = inYpw
        this%zbd = inZbd
    end subroutine machineRollerInitializeGeometry
    
    ! 根据基础滚轮参数计算实际加工参数 (对应Mathematica中的FGetRollerObj函数)
    subroutine machineRollerCalculateParameters(this, inHg, inHa)
        implicit none
        class(TAN_MachineRoller), intent(inout) :: this
        real, intent(in) :: inHg, inHa
        
        this%da = this%dg - 2d0 * inHg
        this%ra = this%da / 2d0
        this%ha = inHa
        this%sa = this%sg + 2d0 * inHg * tan(this%alphan)
        this%sm = this%sa + 2d0 * this%ha * tan(this%alphan)
        this%dm = this%da - 2d0 * this%ha
        this%rm = this%dm / 2d0
    end subroutine machineRollerCalculateParameters
    
    ! 创建用于蜗杆加工的滚轮对象
    subroutine machineRollerCreateRollerForWorm(this, inHf1Mmn, outRoller)
        implicit none
        class(TAN_MachineRoller), intent(in) :: this
        real, intent(in) :: inHf1Mmn
        type(TAN_MachineRoller), intent(out) :: outRoller
        
        outRoller = this
        call outRoller%calculateParameters(this%hgForWormTooth, inHf1Mmn)
    end subroutine machineRollerCreateRollerForWorm
    
    ! 创建用于外圆加工的滚轮对象
    subroutine machineRollerCreateRollerForExternal(this, inHf1Mmn, outRoller)
        implicit none
        class(TAN_MachineRoller), intent(in) :: this
        real, intent(in) :: inHf1Mmn
        type(TAN_MachineRoller), intent(out) :: outRoller
        
        outRoller = this
        call outRoller%calculateParameters(0d0, inHf1Mmn)
    end subroutine machineRollerCreateRollerForExternal

end module TAN_MachineRoller