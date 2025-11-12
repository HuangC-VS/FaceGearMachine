module TAN_MachineRoller
    use TAN_BasicCoef, only: PI
    implicit none
    
    type :: MachineRoller_TAN
        real :: sg = 1.3d0                    ! 齿顶厚
        real :: dg = 160d0                    ! 外径
        real :: alphan = 0.349065844d0        ! 压力角(弧度制，20度)
        real :: Hg = 1d0                      ! 滚轮高度偏移量（合并原来的hgForWormTooth和hgForRootClear）
        real :: tg = 45d0                     ! 滚轮厚度
        real :: ypw = -247.5d0                ! 滚轮基准与砂轮基准W重合
        real :: CorrectAngle = 0d0            ! 修正角，与FaceRoller_Tan一致
        ! real :: zbd = 1068.443d0              ! 滚轮轴与砂轮轴B重合，对应UZFix (注释掉，使用MachineBase_TAN中的zbd)
        
        ! 计算得到的参数 - 对应 FGetRollerObj 的输出
        real :: da = 0d0                      ! 修整齿时滚轮直径
        real :: ra = 0d0                      ! 修整齿时滚轮半径
        real :: ha = 0d0                      ! 修整齿时齿顶高
        real :: sa = 0d0                      ! 顶高齿厚
        real :: sm = 0d0                      ! 节点齿厚
        real :: dm = 0d0                      ! 节点半径
        real :: rm = 0d0                      ! 节点半径
        real :: rca = 0d0                     ! 修整齿时滚轮半径 (对应FaceRoller_Tan%Rca)
        real :: rcm = 0d0                     ! 实际修磨轮半径 (对应FaceRoller_Tan%Rcm)
        
        ! 新增成员：CutterPT - 对应 Mathematica RollerTipPT 和 RollerCutterPT
        real, allocatable :: CutterPT(:,:)    ! (4,2) 数组：第1列存储位置向量，第2列存储切向量，加工时滚轮参考点和方向
        
    contains
        ! 泛型初始化接口 - 通过 INTERFACE 定义统一的 init 函数
        generic :: init => &
            machineRollerInitComplete, &      ! 完整参数初始化
            machineRollerInitFromMachineRoller, &  ! 基于现有MachineRoller初始化
            machineRollerInitFromFaceRoller        ! 基于FaceRoller初始化
        
        ! 具体实现的过程
        procedure, private :: machineRollerInitComplete
        procedure, private :: machineRollerInitFromMachineRoller  
        procedure, private :: machineRollerInitFromFaceRoller
        
        ! 其他公共方法
        procedure :: FGetRollerObj => FGetRollerObj_TAN
        procedure :: calcCutterPT => calcCutterPT_TAN
        procedure :: CalcCorrectAngle => machineRollerCalcCorrectAngle_TAN  ! 新增：计算修正角
        procedure :: CalcPara => machineRollerCalcPara_TAN                   ! 新增：计算滚轮参数
        procedure :: GetRcm => machineRollerGetRcm_TAN                       ! 新增：获取实际修磨轮半径
        procedure :: FGetHaAfterAngleCorrect => machineRollerFGetHaAfterAngleCorrect_TAN  ! 新增：角度修正后的高度计算
        procedure :: destroy => machineRollerDestroy
        final :: machineRollerAutoDestroy
    end type MachineRoller_TAN

contains
    
    ! 完整参数初始化 - 直接完成 FGetRollerObj 的所有计算
    ! 对应 Mathematica: FGetRollerObj[InBaseRollerGeometryObj_, InHg_, InHa_]
    ! 调用方式：call roller%init(inSg, inDg, inAlphan, inHg, inTg, inYpw, inHa)
    subroutine machineRollerInitComplete(this, inSg, inDg, inAlphan, inHg, inTg, inYpw, inHa)
        implicit none
        class(MachineRoller_TAN), intent(inout) :: this
        real, intent(in) :: inSg, inDg, inAlphan
        real, intent(in) :: inHg  ! 合并后的单一Hg参数
        real, intent(in) :: inTg, inYpw
        real, intent(in) :: inHa  ! FGetRollerObj 的参数
        
        ! 设置基础参数
        this%sg = inSg
        this%dg = inDg
        this%alphan = inAlphan  ! 输入已为弧度制
        this%Hg = inHg         ! 设置合并后的Hg
        this%tg = inTg
        this%ypw = inYpw
        
        ! 直接计算 FGetRollerObj 的结果 - 基于 Mathematica 逻辑
        this%da = this%dg - 2d0 * inHg
        this%ra = this%da / 2d0
        this%ha = inHa
        this%sa = this%sg + 2d0 * inHg * tan(this%alphan)
        this%sm = this%sa + 2d0 * this%ha * tan(this%alphan)
        this%dm = this%da - 2d0 * this%ha
        this%rm = this%dm / 2d0
        
        ! 计算rca（对应FaceRoller_Tan的计算方式）
        this%rca = this%dg / 2d0 - this%Hg
        
        ! 分配并计算 CutterPT
        if (.not. allocated(this%CutterPT)) then
            allocate(this%CutterPT(4,2))
        end if
        call this%calcCutterPT()
        
    end subroutine machineRollerInitComplete
    
    ! 基于现有 MachineRoller_TAN 对象初始化
    ! 调用方式：call newRoller%init(baseMachineRoller, inHg)
    subroutine machineRollerInitFromMachineRoller(this, baseMachineRoller, inHg)
        implicit none
        class(MachineRoller_TAN), intent(inout) :: this
        type(MachineRoller_TAN), intent(in) :: baseMachineRoller
        real, intent(in) :: inHg
        
        ! 复制基础参数
        this%sg = baseMachineRoller%sg
        this%dg = baseMachineRoller%dg
        this%alphan = baseMachineRoller%alphan
        this%Hg = inHg  ! 使用传入的Hg参数
        this%tg = baseMachineRoller%tg
        this%ypw = baseMachineRoller%ypw
        this%CorrectAngle = baseMachineRoller%CorrectAngle  ! 复制修正角
        
        ! 直接从baseMachineRoller获取ha
        this%ha = baseMachineRoller%ha
        
        ! 计算 FGetRollerObj 的结果
        this%da = this%dg - 2d0 * inHg
        this%ra = this%da / 2d0
        this%sa = this%sg + 2d0 * inHg * tan(this%alphan)
        this%sm = this%sa + 2d0 * this%ha * tan(this%alphan)
        this%dm = this%da - 2d0 * this%ha
        this%rm = this%dm / 2d0
        
        ! 计算rca
        this%rca = this%dg / 2d0 - this%Hg
        
        ! 复制rcm（如果基础滚轮已计算）
        this%rcm = baseMachineRoller%rcm
        
        ! 分配并计算 CutterPT
        if (.not. allocated(this%CutterPT)) then
            allocate(this%CutterPT(4,2))
        end if
        call this%calcCutterPT()
        
    end subroutine machineRollerInitFromMachineRoller
    
    ! 基于 FaceRoller_Tan 对象初始化 MachineRoller_TAN
    ! 调用方式：call machineRoller%init(faceRoller, inYpw)
    subroutine machineRollerInitFromFaceRoller(this, faceRoller, inYpw)
        use TAN_FaceRoller
        implicit none
        class(MachineRoller_TAN), intent(inout) :: this
        type(FaceRoller_Tan), intent(in) :: faceRoller
        real, intent(in) :: inYpw
        
        ! 从 FaceRoller_Tan 映射基础参数
        this%sg = faceRoller%Sg                      ! 齿顶厚
        this%dg = faceRoller%Dg                      ! 外径
        this%alphan = faceRoller%alphan              ! 压力角
        this%tg = faceRoller%Tg                      ! 滚轮厚度
        this%Hg = faceRoller%Hg                      ! 从FaceRoller_Tan获取Hg
        this%ypw = inYpw                             ! Y方向位置
        this%CorrectAngle = faceRoller%CorrectAngle  ! 复制修正角
        
        ! ha可以从FaceRoller_Tan的ha直接获取（FaceRoller_Tan的ha就是修正后的高度值）
        this%ha = faceRoller%ha
        
        ! 计算 FGetRollerObj 的结果
        this%da = this%dg - 2d0 * this%Hg
        this%ra = this%da / 2d0
        this%sa = this%sg + 2d0 * this%Hg * tan(this%alphan)
        this%sm = this%sa + 2d0 * this%ha * tan(this%alphan)
        this%dm = this%da - 2d0 * this%ha
        this%rm = this%dm / 2d0
        
        ! 从FaceRoller_Tan复制相关参数
        this%rca = faceRoller%Rca
        this%rcm = faceRoller%Rcm
        
        ! 分配并计算 CutterPT
        if (.not. allocated(this%CutterPT)) then
            allocate(this%CutterPT(4,2))
        end if
        call this%calcCutterPT()
        
    end subroutine machineRollerInitFromFaceRoller
    
    ! 新增：计算修正角 - 与FaceRoller_Tan的CalcCorrectAngle逻辑一致
    subroutine machineRollerCalcCorrectAngle_TAN(this, invGearAlphan, sideNotation)
        implicit none
        class(MachineRoller_TAN), intent(inout) :: this
        real, intent(in) :: invGearAlphan    ! InvGear的压力角
        integer, intent(in) :: sideNotation  ! InvGear的边标识
        
        ! 与FaceRoller_Tan完全一致的计算方式
        this%CorrectAngle = sideNotation * (abs(invGearAlphan) - abs(this%alphan))
    end subroutine machineRollerCalcCorrectAngle_TAN
    
    ! 新增：计算滚轮参数 - 对应FaceRoller_Tan的CalcPara方法
    subroutine machineRollerCalcPara_TAN(this, invGear)
        use TAN_InvGear
        implicit none
        class(MachineRoller_TAN), intent(inout) :: this
        type(InvGear_Tan), intent(in) :: invGear
        
        ! 计算修正角
        call this%CalcCorrectAngle(invGear%alphan, invGear%SideNotation)
        
        ! 计算rca
        this%rca = this%dg / 2d0 - this%Hg
        
        ! 使用新的封装函数计算ha和rcm - 与FaceRoller_Tan保持一致
        ! 这里的ha是角度修正后的高度值，对应FaceRoller_Tan的ha
        this%ha = this%FGetHaAfterAngleCorrect(invGear%hf1)
        this%rcm = this%rca - this%ha
    
    end subroutine machineRollerCalcPara_TAN
    
    ! 新增：获取实际修磨轮半径 - 对应FaceRoller_Tan的GetRcm方法
    real function machineRollerGetRcm_TAN(this, theoryH) result(val)
        implicit none
        class(MachineRoller_TAN), intent(inout) :: this
        real, intent(in) :: theoryH
        
        ! 使用新的封装函数计算并更新ha - 与FaceRoller_Tan保持一致
        ! 这里的ha是角度修正后的高度值，对应FaceRoller_Tan的ha
        this%ha = this%FGetHaAfterAngleCorrect(theoryH)
        
        ! 使用更新后的ha计算rcm
        this%rcm = this%rca - this%ha
        val = this%rcm
    end function machineRollerGetRcm_TAN
    
    ! 新增：角度修正后的高度计算函数 - 与FaceRoller_Tan的FGetHaAfterAngleCorrect保持一致
    ! 计算公式：hca = TheoryH * cos(Rollalphan) / cos(CorrectAngle + Rollalphan)
    ! 该函数计算结果与TAN_MachineWormModify中FGetHByThoeryLineHightInSt计算结果一致
    real function machineRollerFGetHaAfterAngleCorrect_TAN(this, TheoryH) result(val)
    implicit none
    class(MachineRoller_TAN), intent(in) :: this
    real, intent(in) :: TheoryH
    real :: denominator
    
    ! 检查分母是否为零
    denominator = cos(this%CorrectAngle + this%alphan)
    if (abs(denominator) > 1e-12) then
        val = TheoryH * cos(this%alphan) / denominator
    else
        val = TheoryH  ! 如果分母接近零，返回原始高度
    end if
    
    end function machineRollerFGetHaAfterAngleCorrect_TAN

    ! FGetRcm_Tan函数 - 从FaceRoller模块复制过来，保持一致性
    function FGetRcm_Tan(RollerRa, TheoryH, Rollalphan, CorrectAngle) result(val)
        implicit none
        real, intent(in) :: RollerRa, TheoryH, Rollalphan, CorrectAngle
        real :: val
        real :: denominator  
        ! 计算分母
        denominator = cos(CorrectAngle + Rollalphan)  
        ! 计算表达式
        val = RollerRa - TheoryH * cos(Rollalphan) / denominator
    end function FGetRcm_Tan
    
    ! FGetRollerObj函数 - 保留以保持兼容性，现在使用泛型init接口
    subroutine FGetRollerObj_TAN(this, inHg, inHa, outRoller)
        implicit none
        class(MachineRoller_TAN), intent(in) :: this
        real, intent(in) :: inHg, inHa  ! InHg_, InHa_
        type(MachineRoller_TAN), intent(out) :: outRoller        
        
        ! 首先使用基于MachineRoller的版本初始化，但需要先设置ha值
        call outRoller%init(this, inHg)
        
        ! 然后设置ha值
        outRoller%ha = inHa
        
        ! 重新计算依赖于ha的参数
        outRoller%sm = outRoller%sa + 2d0 * outRoller%ha * tan(outRoller%alphan)
        outRoller%dm = outRoller%da - 2d0 * outRoller%ha
        outRoller%rm = outRoller%dm / 2d0
        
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