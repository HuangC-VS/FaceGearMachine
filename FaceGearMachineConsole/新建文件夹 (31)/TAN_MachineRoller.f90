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
        
        ! 计算得到的参数 - 对应 FGetRollerObj 的输出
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
        ! 统一的初始化函数 - 支持三种初始化方式
        procedure :: init => machineRollerInit
        ! 保留原有函数以保持兼容性
        procedure :: FGetRollerObj => FGetRollerObj_TAN
        procedure :: calcCutterPT => calcCutterPT_TAN
        procedure :: destroy => machineRollerDestroy
        final :: machineRollerAutoDestroy
    end type MachineRoller_TAN

contains
    
    ! 统一的初始化函数 - 支持三种初始化方式
    ! 方式1：直接初始化计算 - 提供所有基础参数
    ! 方式2：基于现有MachineRoller - 提供baseMachineRoller
    ! 方式3：基于FaceRoller - 提供faceRoller
    subroutine machineRollerInit(this, inSg, inDg, inAlphan, inHgForWormTooth, inHgForRootClear, &
                                 inTg, inYpw, inHg, inHa, baseMachineRoller, faceRoller)
        use TAN_FaceRoller
        implicit none
        class(MachineRoller_TAN), intent(inout) :: this
        
        ! 基础参数（方式1使用）
        real, intent(in), optional :: inSg, inDg, inAlphan
        real, intent(in), optional :: inHgForWormTooth, inHgForRootClear
        real, intent(in), optional :: inTg, inYpw
        
        ! FGetRollerObj 参数（所有方式都需要）
        real, intent(in) :: inHg, inHa
        
        ! 基于现有对象的参数（方式2使用）
        type(MachineRoller_TAN), intent(in), optional :: baseMachineRoller
        
        ! 基于FaceRoller的参数（方式3使用）
        type(FaceRoller_Tan), intent(in), optional :: faceRoller
        
        ! 内部变量用于存储基础参数
        real :: work_sg, work_dg, work_alphan
        real :: work_hgForWormTooth, work_hgForRootClear
        real :: work_tg, work_ypw
        
        ! 判断初始化方式并设置基础参数
        if (present(faceRoller)) then
            ! 方式3：基于 FaceRoller_Tan 初始化
            work_sg = faceRoller%Sg
            work_dg = faceRoller%Dg
            work_alphan = faceRoller%alphan
            work_tg = faceRoller%Tg
            ! 对于FaceRoller，这些参数需要外部提供默认值或者通过其他可选参数
            work_hgForWormTooth = merge(inHgForWormTooth, 1d0, present(inHgForWormTooth))
            work_hgForRootClear = merge(inHgForRootClear, 1.2d0, present(inHgForRootClear))
            work_ypw = merge(inYpw, -247.5d0, present(inYpw))
            
        else if (present(baseMachineRoller)) then
            ! 方式2：基于现有 MachineRoller_TAN 初始化
            work_sg = baseMachineRoller%sg
            work_dg = baseMachineRoller%dg
            work_alphan = baseMachineRoller%alphan
            work_hgForWormTooth = baseMachineRoller%hgForWormTooth
            work_hgForRootClear = baseMachineRoller%hgForRootClear
            work_tg = baseMachineRoller%tg
            work_ypw = baseMachineRoller%ypw
            
        else
            ! 方式1：直接初始化计算（需要所有基础参数）
            if (.not. (present(inSg) .and. present(inDg) .and. present(inAlphan) .and. &
                      present(inHgForWormTooth) .and. present(inHgForRootClear) .and. &
                      present(inTg) .and. present(inYpw))) then
                write(*,*) 'ERROR: 直接初始化需要提供所有基础参数 (inSg, inDg, inAlphan, inHgForWormTooth, inHgForRootClear, inTg, inYpw)'
                stop
            end if
            
            work_sg = inSg
            work_dg = inDg
            work_alphan = inAlphan
            work_hgForWormTooth = inHgForWormTooth
            work_hgForRootClear = inHgForRootClear
            work_tg = inTg
            work_ypw = inYpw
        end if
        
        ! 设置基础参数
        this%sg = work_sg
        this%dg = work_dg
        this%alphan = work_alphan
        this%hgForWormTooth = work_hgForWormTooth
        this%hgForRootClear = work_hgForRootClear
        this%tg = work_tg
        this%ypw = work_ypw
        
        ! 计算 FGetRollerObj 的结果 - 基于 Mathematica 逻辑
        this%da = this%dg - 2d0 * inHg
        this%ra = this%da / 2d0
        this%ha = inHa
        this%sa = this%sg + 2d0 * inHg * tan(this%alphan)
        this%sm = this%sa + 2d0 * this%ha * tan(this%alphan)
        this%dm = this%da - 2d0 * this%ha
        this%rm = this%dm / 2d0
        
        ! 分配并计算 CutterPT
        if (.not. allocated(this%CutterPT)) then
            allocate(this%CutterPT(4,2))
        end if
        call this%calcCutterPT()
        
    end subroutine machineRollerInit
    
    ! FGetRollerObj函数 - 保留以保持兼容性，现在调用统一的init函数
    subroutine FGetRollerObj_TAN(this, inHg, inHa, outRoller)
        implicit none
        class(MachineRoller_TAN), intent(in) :: this
        real, intent(in) :: inHg, inHa  ! InHg_, InHa_
        type(MachineRoller_TAN), intent(out) :: outRoller        
        
        ! 使用统一的初始化函数，传递当前对象作为baseMachineRoller
        call outRoller%init(baseMachineRoller=this, inHg=inHg, inHa=inHa)
        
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