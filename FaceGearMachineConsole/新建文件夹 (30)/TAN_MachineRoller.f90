module TAN_MachineRoller
    use TAN_BasicCoef, only: PI
    implicit none
    
    type :: MachineRoller_TAN
        real :: sg = 1.3d0                    ! 齿顶厚
        real :: dg = 160d0                    ! 外径
        real :: alphan = 0.349065844d0        ! 压力角(弧度制，20度)
        real :: hgForWormTooth = 1d0          ! 齿形修整时滚轮高度偏移量
        real :: hgForRootClear = 1.2d0        ! 清根修整时滚轮高度偏移量
        real :: tg = 45d0                     ! 滚轮厚度
        real :: ypw = -247.5d0                ! 滚轮基准与砂轮基准W重合
        ! real :: zbd = 1068.443d0              ! 滚轮轴与砂轮轴B重合，对应UZFix (注释掉，使用MachineBase_TAN中的zbd)
        
        ! 计算得到的参数
        real :: da = 0d0                      ! 修整齿时滚轮直径
        real :: ra = 0d0                      ! 修整齿时滚轮半径
        real :: ha = 0d0                      ! 修整齿时齿顶高
        real :: sa = 0d0                      ! 顶高齿厚
        real :: sm = 0d0                      ! 节点齿厚
        real :: dm = 0d0                      ! 节点半径
        real :: rm = 0d0                      ! 节点半径
        
        ! 新增成员：CutterPT - 对应 Mathematica RollerTipPT 和 RollerCutterPT
        real, allocatable :: CutterPT(:,:)    ! (4,2) 数组：第1列存储位置向量，第2列存储切向量
        
    contains
        procedure :: init => machineRollerInitializeGeometry
        procedure :: FGetRollerObj => FGetRollerObj_TAN
        procedure :: calcCutterPT => calcCutterPT_TAN
        procedure :: destroy => machineRollerDestroy
        final :: machineRollerAutoDestroy
    end type MachineRoller_TAN

contains
    
    ! 初始化几何参数 (移除inZbd参数，因为zbd现在由MachineBase_TAN管理)
    subroutine machineRollerInitializeGeometry(this, inSg, inDg, inAlphan, inHgForWormTooth, inHgForRootClear, inTg, inYpw)
        implicit none
        class(MachineRoller_TAN), intent(inout) :: this
        real, intent(in) :: inSg, inDg, inAlphan
        real, intent(in) :: inHgForWormTooth, inHgForRootClear
        real, intent(in) :: inTg, inYpw
        
        this%sg = inSg
        this%dg = inDg
        this%alphan = inAlphan  ! 输入已为弧度制
        this%hgForWormTooth = inHgForWormTooth
        this%hgForRootClear = inHgForRootClear
        this%tg = inTg
        this%ypw = inYpw
        ! this%zbd = inZbd  ! 注释掉，因为zbd现在由MachineBase_TAN管理
        
        ! 分配 CutterPT 内存
        if (.not. allocated(this%CutterPT)) then
            allocate(this%CutterPT(4,2))
            this%CutterPT = 0d0
        end if
    end subroutine machineRollerInitializeGeometry
    
    ! FGetRollerObj函数 - 对应Mathematica中的FGetRollerObj[InBaseRollerGeometryObj_,InHg_,InHa_]
    subroutine FGetRollerObj_TAN(this, inHg, inHa, outRoller)
        implicit none
        class(MachineRoller_TAN), intent(in) :: this
        real, intent(in) :: inHg, inHa  ! InHg_, InHa_
        type(MachineRoller_TAN), intent(out) :: outRoller        
        ! 复制基础参数
        outRoller = this        
        outRoller%da = this%dg - 2d0 * inHg
        outRoller%ra = outRoller%da / 2d0
        outRoller%ha = inHa
        outRoller%sa = this%sg + 2d0 * inHg * tan(this%alphan)
        outRoller%sm = outRoller%sa + 2d0 * outRoller%ha * tan(this%alphan)
        outRoller%dm = outRoller%da - 2d0 * outRoller%ha
        outRoller%rm = outRoller%dm / 2d0
        
        ! 分配输出对象的 CutterPT 内存
        if (.not. allocated(outRoller%CutterPT)) then
            allocate(outRoller%CutterPT(4,2))
            outRoller%CutterPT = 0d0
        end if
        
        ! 计算 CutterPT
        call outRoller%calcCutterPT()
        
    end subroutine FGetRollerObj_TAN

    ! 计算 CutterPT - 基于 Mathematica FGetMachineRollerObj 逻辑
    subroutine calcCutterPT_TAN(this)
        implicit none
        class(MachineRoller_TAN), intent(inout) :: this
        real :: normalizedTangent(4), tangentMagnitude
        
        if (.not. allocated(this%CutterPT)) then
            allocate(this%CutterPT(4,2))
        end if
        
        ! 根据 Mathematica 逻辑计算位置向量和切向量
        ! 位置向量：{-Da/2, 0, Sa/2, 1} 或 {-Da/2, 0, -Sa/2, 1}（取决于压力角符号）
        this%CutterPT(1,1) = -this%da / 2d0
        this%CutterPT(2,1) = 0d0
        if (this%alphan >= 0d0) then
            this%CutterPT(3,1) = this%sa / 2d0
        else
            this%CutterPT(3,1) = -this%sa / 2d0
        end if
        this%CutterPT(4,1) = 1d0
        
        ! 切向量：基于压力角计算并归一化
        ! 对应 Mathematica 中的 Normalize[(D[SToothLineInStModify[h],h]/.Rollalphan->alphan)]
        normalizedTangent(1) = cos(this%alphan)
        normalizedTangent(2) = 0d0
        normalizedTangent(3) = sin(this%alphan)
        normalizedTangent(4) = 0d0
        
        ! 归一化切向量
        tangentMagnitude = sqrt(normalizedTangent(1)**2 + normalizedTangent(3)**2)
        if (tangentMagnitude > 1e-12) then
            this%CutterPT(:,2) = normalizedTangent / tangentMagnitude
        else
            this%CutterPT(:,2) = [1d0, 0d0, 0d0, 0d0]
        end if
        
    end subroutine calcCutterPT_TAN

    ! 析构函数
    subroutine machineRollerDestroy(this)
        implicit none
        class(MachineRoller_TAN), intent(inout) :: this
        
        if (allocated(this%CutterPT)) then
            deallocate(this%CutterPT)
        end if
    end subroutine machineRollerDestroy

    ! 自动析构函数
    subroutine machineRollerAutoDestroy(this)
        implicit none
        type(MachineRoller_TAN), intent(inout) :: this
        call this%destroy()
    end subroutine machineRollerAutoDestroy

end module TAN_MachineRoller