module TAN_FaceRoller
    use TAN_BasicCoef, only: PI
    implicit none
    
    type :: FaceRoller_Tan
        ! Original FaceRoller_Tan members
        real :: Dg = 0d0, alphan = 0d0, CorrectAngle = 0d0, Sg = 0d0, Hg = 0d0, Tg = 0d0
        real :: Rm = 75d0                    ! 鼓轮节半径（合并了原来的rmObj）
        real :: Rca, Rcm = 0d0               ! 修磨轮半径
        real :: ha = 0d0                     ! 修正：修磨轮高度修正量，原名hca
        
        ! Additional members from MachineRoller_TAN
        real :: ypw = 0d0                    ! 滚轮基准与砂轮基准W重合，默认值为0
        
        ! 计算得到的参数 - 对应 FGetRollerObj 的输出
        real :: da = 0d0                     ! 修整齿时滚轮直径
        real :: ra = 0d0                     ! 修整齿时滚轮半径
        real :: sa = 0d0                     ! 顶高齿厚
        real :: sm = 0d0                     ! 节点齿厚
        real :: dm = 0d0                     ! 节点半径
        ! Rm已存在，不需要rmObj
        
        ! 新增成员：CutterPT - 对应 Mathematica RollerTipPT 和 RollerCutterPT
        real, allocatable :: CutterPT(:,:)   ! (4,2) 数组：第1列存储位置向量，第2列存储切向量，加工时滚轮参考点和方向
        
    contains
        ! 泛型初始化接口 - 合并后只需要两个方法
        generic :: init => &
            faceRollerInitComplete, &         ! 完整参数初始化（合并了基础初始化）
            faceRollerInitFromFaceRoller      ! 基于现有FaceRoller初始化
        
        ! 具体实现的过程
        procedure, private :: faceRollerInitComplete
        procedure, private :: faceRollerInitFromFaceRoller  
        
        ! 原有方法
        procedure :: CalcPara => FaceRoller_CalcPara_Tan
        procedure :: GetRcm => FGetRcmClass_Tan
        procedure :: FGetHaAfterAngleCorrect => FaceRoller_FGetHaAfterAngleCorrect_Tan
        
        ! 新增方法（来自MachineRoller_TAN）
        procedure :: FGetRollerObj => FGetRollerObj_TAN
        procedure :: calcCutterPT => calcCutterPT_TAN
        procedure :: CalcCorrectAngle => faceRollerCalcCorrectAngle_TAN
        procedure :: destroy => faceRollerDestroy
        final :: faceRollerAutoDestroy
    end type FaceRoller_Tan

contains
    
    ! 完整参数初始化 - 合并了原来的 faceRollerInitComplete 和 faceRollerInitBasic
    ! 参数顺序基于原faceRollerInitComplete: inSg, inDg, inAlphan, inHg, inTg, inHa, inYpw
    ! inHa和inYpw都是可选参数，默认值分别为0
    ! 调用方式：
    !   完整参数：call roller%init(inSg, inDg, inAlphan, inHg, inTg, inHa, inYpw)
    !   基础参数：call roller%init(inSg, inDg, inAlphan, inHg, inTg)  ! inHa=0, inYpw=0
    !   部分参数：call roller%init(inSg, inDg, inAlphan, inHg, inTg, inHa)  ! inYpw=0
    subroutine faceRollerInitComplete(this, inSg, inDg, inAlphan, inHg, inTg, inHa, inYpw)
        implicit none
        class(FaceRoller_Tan), intent(inout) :: this
        real, intent(in) :: inSg, inDg, inAlphan
        real, intent(in) :: inHg  ! 合并后的单一Hg参数
        real, intent(in) :: inTg
        real, intent(in), optional :: inHa   ! 可选参数，默认值为0
        real, intent(in), optional :: inYpw  ! 可选参数，默认值为0
        
        ! 设置基础参数
        this%Sg = inSg
        this%Dg = inDg
        this%alphan = inAlphan  ! 输入已为弧度制
        this%Hg = inHg         ! 设置合并后的Hg
        this%Tg = inTg
        
        ! 设置可选参数，如果未提供则使用默认值
        if (present(inHa)) then
            this%ha = inHa
        else
            this%ha = 0d0
        end if
        
        if (present(inYpw)) then
            this%ypw = inYpw
        else
            this%ypw = 0d0
        end if
        
        ! 计算基本几何参数
        this%da = this%Dg - 2d0 * inHg
        this%ra = this%da / 2d0
        this%sa = this%Sg + 2d0 * inHg * tan(this%alphan)
        
        ! 计算依赖于ha的参数（只有在ha>0时才有意义）
        if (this%ha > 0d0) then
            this%sm = this%sa + 2d0 * this%ha * tan(this%alphan)
            this%dm = this%da - 2d0 * this%ha
            this%Rm = this%dm / 2d0
        else
            ! 如果ha=0，设置基础值
            this%sm = this%sa
            this%dm = this%da
            this%Rm = this%ra
        end if
        
        ! 计算rca（对应原FaceRoller_Tan的计算方式）
        this%Rca = this%Dg / 2d0 - this%Hg
        
        ! 分配并计算 CutterPT
        if (.not. allocated(this%CutterPT)) then
            allocate(this%CutterPT(4,2))
        end if
        call this%calcCutterPT()
        
    end subroutine faceRollerInitComplete
    
    ! 基于现有 FaceRoller_Tan 对象初始化，ypw为可选参数，默认值为0
    ! 调用方式：call newRoller%init(baseFaceRoller, inHg, inYpw) 或
    !         call newRoller%init(baseFaceRoller, inHg) ! ypw使用默认值0
    subroutine faceRollerInitFromFaceRoller(this, baseFaceRoller, inHg, inYpw)
        implicit none
        class(FaceRoller_Tan), intent(inout) :: this
        type(FaceRoller_Tan), intent(in) :: baseFaceRoller
        real, intent(in), optional :: inHg
        real, intent(in), optional :: inYpw  ! 可选参数，默认值为0
        
        ! 复制基础参数
        this%Sg = baseFaceRoller%Sg
        this%Dg = baseFaceRoller%Dg
        this%alphan = baseFaceRoller%alphan
        this%Tg = baseFaceRoller%Tg
        this%CorrectAngle = baseFaceRoller%CorrectAngle  ! 复制修正角
        this%Rm = baseFaceRoller%Rm
        ! 设置ypw参数，如果未提供则使用baseFaceRoller值
        if (present(inHg)) then
            this%Hg = inHg
        else
            this%Hg = baseFaceRoller%Hg
        end if
        
        ! 设置ypw参数，如果未提供则使用baseFaceRoller值
        if (present(inYpw)) then
            this%ypw = inYpw
        else
            this%ypw = baseFaceRoller%ypw
        end if
        
        ! 直接从baseFaceRoller获取ha
        this%ha = baseFaceRoller%ha
        
        ! 计算 FGetRollerObj 的结果
        this%da = this%Dg - 2d0 * this%Hg
        this%ra = this%da / 2d0
        this%sa = this%Sg + 2d0 * this%Hg * tan(this%alphan)
        this%sm = this%sa + 2d0 * this%ha * tan(this%alphan)
        this%dm = this%da - 2d0 * this%ha
        this%Rm = this%dm / 2d0  ! 使用Rm而不是rmObj
        
        ! 计算rca
        this%Rca = this%Dg / 2d0 - this%Hg
        
        ! 复制rcm（如果基础滚轮已计算）
        this%Rcm = baseFaceRoller%Rcm
        
        ! 分配并计算 CutterPT
        if (.not. allocated(this%CutterPT)) then
            allocate(this%CutterPT(4,2))
        end if
        call this%calcCutterPT()
        
    end subroutine faceRollerInitFromFaceRoller

    ! 计算修磨鼓轮参数
    subroutine FaceRoller_CalcPara_Tan(this, InvGear)
        use TAN_InvGear
        implicit none
        class(FaceRoller_Tan) :: this
        type(InvGear_Tan) :: InvGear
        
        this%CorrectAngle = InvGear%SideNotation * (abs(InvGear%alphan) - abs(this%alphan))
        this%Rca = this%Dg / 2 - this%Hg
        
        ! 使用新的封装函数计算ha和rcm
        this%ha = this%FGetHaAfterAngleCorrect(InvGear%hf1)
        this%Rcm = this%Rca - this%ha
        
    end subroutine FaceRoller_CalcPara_Tan

    ! 计算得实际修磨轮半径
    function FGetRcm_Tan(RollerRa, TheoryH, Rollalphan, CorrectAngle) result(val)
        implicit none
        real :: RollerRa, TheoryH, Rollalphan, CorrectAngle
        real :: val
        real :: denominator  
        ! 计算分母
        denominator = cos(CorrectAngle + Rollalphan)  
        ! 计算表达式
        val = RollerRa - TheoryH * cos(Rollalphan) / denominator
    end function FGetRcm_Tan    
    
    function FGetRcmClass_Tan(this, TheoryH) result(val)
        implicit none
        class(FaceRoller_Tan) :: this
        real :: TheoryH
        real :: val
        
        ! 使用新的封装函数计算并更新ha
        this%ha = this%FGetHaAfterAngleCorrect(TheoryH)
        
        ! 使用更新后的ha计算rcm
        this%Rcm = this%Rca - this%ha
        val = this%Rcm
        
    end function FGetRcmClass_Tan

    ! 角度修正后的高度计算函数
    ! 计算公式：ha = TheoryH * cos(Rollalphan) / cos(CorrectAngle + Rollalphan)
    ! 该函数计算结果与TAN_MachineWormModify中FGetHByThoeryLineHightInSt计算结果一致
    real function FaceRoller_FGetHaAfterAngleCorrect_Tan(this, TheoryH) result(val)
        implicit none
        class(FaceRoller_Tan), intent(in) :: this
        real, intent(in) :: TheoryH
        real :: denominator
        
        ! 检查分母是否为零
        denominator = cos(this%CorrectAngle + this%alphan)
        if (abs(denominator) > 1e-12) then
            val = TheoryH * cos(this%alphan) / denominator
        else
            val = TheoryH  ! 如果分母接近零，返回原始高度
        end if
        
    end function FaceRoller_FGetHaAfterAngleCorrect_Tan

    ! 新增：计算修正角 - 与原MachineRoller_TAN的CalcCorrectAngle逻辑一致
    subroutine faceRollerCalcCorrectAngle_TAN(this, invGearAlphan, sideNotation)
        implicit none
        class(FaceRoller_Tan), intent(inout) :: this
        real, intent(in) :: invGearAlphan    ! InvGear的压力角
        integer, intent(in) :: sideNotation  ! InvGear的边标识
        
        ! 与原FaceRoller_Tan完全一致的计算方式
        this%CorrectAngle = sideNotation * (abs(invGearAlphan) - abs(this%alphan))
    end subroutine faceRollerCalcCorrectAngle_TAN

    ! FGetRollerObj函数 - 来自MachineRoller_TAN，保持兼容性
    subroutine FGetRollerObj_TAN(this, inHg, inHa, outRoller)
        implicit none
        class(FaceRoller_Tan), intent(in) :: this
        real, intent(in) :: inHg, inHa  ! InHg_, InHa_
        type(FaceRoller_Tan), intent(out) :: outRoller        
        
        ! 首先使用基于FaceRoller的版本初始化，但需要先设置ha值
        call outRoller%init(this, inHg)
        
        ! 然后设置ha值
        outRoller%ha = inHa
        
        ! 重新计算依赖于ha的参数
        outRoller%sm = outRoller%sa + 2d0 * outRoller%ha * tan(outRoller%alphan)
        outRoller%dm = outRoller%da - 2d0 * outRoller%ha
        outRoller%Rm = outRoller%dm / 2d0  ! 使用Rm而不是rmObj
        
    end subroutine FGetRollerObj_TAN

    ! 计算 CutterPT - 基于 Mathematica FGetMachineRollerObj 逻辑
    subroutine calcCutterPT_TAN(this)
        implicit none
        class(FaceRoller_Tan), intent(inout) :: this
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
    subroutine faceRollerDestroy(this)
        implicit none
        class(FaceRoller_Tan), intent(inout) :: this
        
        if (allocated(this%CutterPT)) then
            deallocate(this%CutterPT)
        end if
    end subroutine faceRollerDestroy

    ! 自动析构函数
    subroutine faceRollerAutoDestroy(this)
        implicit none
        type(FaceRoller_Tan), intent(inout) :: this
        call this%destroy()
    end subroutine faceRollerAutoDestroy

end module TAN_FaceRoller