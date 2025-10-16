! =============================================================================
! TAN_MachineWormModify.f90
! 
! 基于 Mathematica 文档实现的 MachineWormModify_TAN 类
! "数控代码-3-开槽-17-添加了压力角不等时的程序-X-1.txt"
!
! 主要对应关系:
! - XOffset 对应 FaceWorm_Tan%XOffset 和 Mathematica WormXOffset
! - SideNotation 对应 FaceWorm_Tan%InvGearPtr%SideNotation 和 Mathematica SideNotation  
! - FiToothUzByThetaG 函数对应 FaceCutPara_Tan%GetUz
! - 变换矩阵 mw0StpAFix 和 mw0StAFix 在 mw0StAFix/mtSw0AFix 中实现
! - 机床坐标计算遵循 Mathematica FGetMachineCoorByPointAtSt 逻辑
! 
! 该类封装了蜗杆加工修整参数，用于数控代码生成，包括坐标变换、理论点计算
! 和机床坐标系转换。
! =============================================================================

module TAN_MachineWormModify
    use TAN_FaceWorm
    use TAN_FaceCutPara
    use TAN_MachineModify
    use TAN_MachineRoller
    use TAN_FaceRoller
    implicit none
    
    ! MachineWormModify_TAN 类 - 对应 Mathematica 蜗杆加工修整参数
    type :: MachineWormModify_TAN
        ! Mathematica 文档中的基本蜗杆加工参数（去掉 'Worm' 前缀）
        real :: XOffset = 0d0            ! 对应 FaceWorm_Tan%XOffset (Mathematica WormXOffset)
        
        ! 机床修整参数
        real :: hMin = 0d0               ! 最小高度参数
        real :: hMax = 0d0               ! 最大高度参数
        real :: Ra = 0d0                 ! 切削完成对应的外圆半径
        real :: ThetaG2AddAngle = 0d0    ! 齿廓两边的thetaG2转动角度
        real :: WormAddAngle = 0d0       ! 蜗杆附加角度（原AddAngle）
        real :: GearSm = 0d0             ! 齿轮齿厚
        real :: GearAxisOffset = 0d0     ! 齿轮轴偏置
        real :: HMinCut = 0d0            ! 加工时对应齿廓范围的最小高度
        real :: HMaxCut = 0d0            ! 加工时对应齿廓范围的最大高度
        real :: RollerHg = 0d0           ! 滚轮几何参数，对应创建RollerObj时使用的hg值
        
        ! 加工控制参数
        real, allocatable :: EdgeZ(:)    ! 蜗杆边缘Z坐标数组（修改为可分配数组）
        real :: ZInterpDist = 1d0        ! Z向插补距离
        real :: ZFeedRate = 0.1d0        ! Z进给速度（无用）
        real :: DepthFeed = 1d0          ! 每轮循环深度进给量
        real :: ThetaG2Interp = 0d0      ! 刀具转角增量
        integer :: ThetaG3Count = 41     ! 单面螺旋线数
        real :: SideTolerance = 0.02d0   ! 侧边余量
        real :: ThetaG2MeshRange = 0d0   ! ThetaG2展成加工范围
        real :: ThetaG2ModifyRange = 0d0 ! ThetaG2展成加工范围
        real :: ThetaG3ModifyRange = 0d0 ! ThetaG3修整加工范围
        integer :: SideNotation = 0      ! 边标识，对应 FaceWorm_Tan%InvGearPtr%SideNotation
        
        ! 新增的可分配数组成员
        real, allocatable :: TheoryTipPTForRough(:,:)   ! (4,2) 理论顶端点和切线
        real, allocatable :: TheoryRootPTForRough(:,:)  ! (4,2) 理论根部点和切线
        
        ! 合并后的单一滚轮对象
        type(MachineRoller_TAN) :: RollerObj    ! 合并后的单一滚轮对象
        
        ! 引用对象
        type(FaceWorm_TAN), pointer :: WormObj => null()
        type(FaceCutPara_TAN), pointer :: CutPara => null()
        type(MachineModify_TAN), pointer :: MachineModifyObj => null()
        
    contains
        procedure :: init => MachineWormModify_Init_TAN
        procedure :: destroy => MachineWormModify_Destroy_TAN
        procedure :: SetBasicParameters => MachineWormModify_SetBasicParameters_TAN
        procedure :: SetRollerObj => MachineWormModify_SetRollerObj_TAN  ! 修改：设置单一滚轮对象
        procedure :: InitRollerFromFaceRoller => MachineWormModify_InitRollerFromFaceRoller_TAN  ! 修改：从FaceRoller初始化
        !procedure :: FGetMachineRollerObj => MachineWormModify_FGetMachineRollerObj_TAN
        procedure :: FGetTheoryPTForOneRough => MachineWormModify_FGetTheoryPTForOneRough_TAN
        ! 与 Mathematica 文本匹配的函数名（为编译缩短）
        procedure :: mw0StAFix => MachineWormModify_mw0StAFix_TAN          ! Mathematica mw0StAFix
        procedure :: mtSw0AFix => MachineWormModify_mtSw0AFix_TAN          ! Mathematica mtSw0AFix
        procedure :: STheoryRollLineInSt => MachineWormModify_STheoryRollLineInSt_TAN  ! Mathematica STheoryRollLineInSt
        procedure :: STheoryRollLineInStDh => MachineWormModify_STheoryRollLineInStDh_TAN  ! Mathematica STheoryRollLineInStDh
        procedure :: STheoryRollLineInStpDh => MachineWormModify_STheoryRollLineInStpDh_TAN  ! Mathematica STheoryRollLineInStpDh
        procedure :: FGetHByThoeryLineHightInSt => MachineWormModify_FGetHByThoeryLineHightInSt_TAN  ! Mathematica FGetHByThoeryLineHightInSt
        procedure :: FGetTheoryPointByRollerInSw0 => MachineWormModify_FGetTheoryPointByRollerInSw0_TAN  ! Mathematica FGetTheoryPointByRollerInSw0
        procedure :: FGetRotAByVectorModify => MachineWormModify_FGetRotAByVectorModify_TAN  ! Mathematica FGetRotAByVectorModify
        procedure :: FGetMachineCoorByPointAtSt => MachineWormModify_FGetMachineCoorByPointAtSt_TAN  ! Mathematica FGetMachineCoorByPointAtSt
        procedure :: FGetMachineCoorWithRotA => MachineWormModify_FGetMachineCoorWithRotA_TAN  ! FGetMachineCoorByPointAtStWithRotA（缩短）
        ! 添加WormAddAngle计算函数
        procedure :: CalcWormAddAngle => MachineWormModify_CalcWormAddAngle_TAN  ! 计算WormAddAngle
        procedure :: CalcWormAddAngleInternal => MachineWormModify_CalcWormAddAngleInternal_TAN  ! 内部计算函数
        final :: MachineWormModify_AutoDestroy_TAN
    end type MachineWormModify_TAN

contains

    ! 初始化 MachineWormModify_TAN
    subroutine MachineWormModify_Init_TAN(this, wormObj, cutPara, machineModifyObj, rollerObj)
        implicit none
        class(MachineWormModify_TAN), intent(inout) :: this
        type(FaceWorm_TAN), target, intent(in) :: wormObj
        type(FaceCutPara_TAN), target, intent(in) :: cutPara
        type(MachineModify_TAN), target, intent(in) :: machineModifyObj
        type(MachineRoller_TAN), intent(in) :: rollerObj
        
        ! 设置对象引用
        this%WormObj => wormObj
        this%CutPara => cutPara
        this%MachineModifyObj => machineModifyObj
        
        ! 复制滚轮对象
        this%RollerObj = rollerObj
        this%RollerHg = rollerObj%Hg  ! 设置RollerHg为rollerObj的Hg值
        
        ! 从 FaceWorm_TAN 复制参数（对应 Mathematica 映射）
        this%XOffset = wormObj%XOffset
        
        ! SideNotation 现在对应 FaceWorm_Tan%InvGearPtr%SideNotation
        ! 如果 InvGearPtr 未关联，则设置 SideNotation = 1
        if (associated(wormObj%InvGearPtr)) then
            this%SideNotation = wormObj%InvGearPtr%SideNotation
            ! 从InvGearPtr获取ThetaG2AddAngle并计算WormAddAngle
            this%ThetaG2AddAngle = wormObj%InvGearPtr%ThetaG2AddAngle
            call this%CalcWormAddAngleInternal()
        else
            this%SideNotation = 1  ! InvGearPtr 不可用时的默认值
            this%ThetaG2AddAngle = 0d0
            this%WormAddAngle = 0d0
        end if
        
        ! 设置 ThetaG2Interp 从度转换为弧度（0.2度 = 0.00349066弧度）
        this%ThetaG2Interp = 0.2d0 * 3.14159265359d0 / 180d0
        
        ! 分配可分配数组内存
        if (.not. allocated(this%EdgeZ)) then
            allocate(this%EdgeZ(2))
            this%EdgeZ = 0d0
        end if
        
        if (.not. allocated(this%TheoryTipPTForRough)) then
            allocate(this%TheoryTipPTForRough(4,2))
            this%TheoryTipPTForRough = 0d0
        end if
        
        if (.not. allocated(this%TheoryRootPTForRough)) then
            allocate(this%TheoryRootPTForRough(4,2))
            this%TheoryRootPTForRough = 0d0
        end if
        call this%SetBasicParameters()  ! 初始化基本加工参数
    end subroutine MachineWormModify_Init_TAN

    ! 销毁 MachineWormModify_TAN
    subroutine MachineWormModify_Destroy_TAN(this)
        implicit none
        class(MachineWormModify_TAN), intent(inout) :: this
        
        ! 释放可分配数组
        if (allocated(this%EdgeZ)) then
            deallocate(this%EdgeZ)
        end if
        
        if (allocated(this%TheoryTipPTForRough)) then
            deallocate(this%TheoryTipPTForRough)
        end if
        
        if (allocated(this%TheoryRootPTForRough)) then
            deallocate(this%TheoryRootPTForRough)
        end if
        
        ! 销毁MachineRoller对象
        call this%RollerObj%destroy()
        
        ! 置空指针
        this%WormObj => null()
        this%CutPara => null()
        this%MachineModifyObj => null()
    end subroutine MachineWormModify_Destroy_TAN

    ! 自动析构函数
    subroutine MachineWormModify_AutoDestroy_TAN(this)
        implicit none
        type(MachineWormModify_TAN), intent(inout) :: this
        call this%destroy()
    end subroutine MachineWormModify_AutoDestroy_TAN

    ! 修改：设置单一滚轮对象
    subroutine MachineWormModify_SetRollerObj_TAN(this, sg, dg, alphan, hg, tg, ypw, ha, invGear)
        use TAN_InvGear
        implicit none
        class(MachineWormModify_TAN), intent(inout) :: this
        real, intent(in) :: sg, dg, alphan, hg, tg, ypw, ha
        type(InvGear_Tan), intent(in), optional :: invGear  ! 可选的InvGear参数，用于计算CorrectAngle
        
        ! 初始化RollerObj
        call this%RollerObj%init(sg, dg, alphan, hg, tg, ypw, ha)
        
        ! 设置RollerHg
        this%RollerHg = hg
        
        ! 如果提供了InvGear，则计算CorrectAngle
        if (present(invGear)) then
            call this%RollerObj%CalcPara(invGear)
        end if
    end subroutine MachineWormModify_SetRollerObj_TAN

    ! 修改：从FaceRoller_Tan初始化滚轮对象
    subroutine MachineWormModify_InitRollerFromFaceRoller_TAN(this, faceRoller, ypw)
        implicit none
        class(MachineWormModify_TAN), intent(inout) :: this
        type(FaceRoller_Tan), intent(in) :: faceRoller
        real, intent(in) :: ypw
        
        ! 从FaceRoller_Tan初始化MachineRoller_TAN对象
        call this%RollerObj%init(faceRoller, ypw)
        
        ! 设置RollerHg
        this%RollerHg = faceRoller%Hg
    end subroutine MachineWormModify_InitRollerFromFaceRoller_TAN

    ! 设置基本加工参数 - 简化版本，不需要输入参数，内部从WormObj获取
    subroutine MachineWormModify_SetBasicParameters_TAN(this)
        implicit none
        class(MachineWormModify_TAN), intent(inout) :: this
        
        ! 内部设置参数，基于 WormObj 的属性
        if (associated(this%WormObj) .and. associated(this%WormObj%InvGearPtr)) then
            this%hMin = -this%WormObj%InvGearPtr%hf1
            this%hMax = this%WormObj%InvGearPtr%ha1
            this%gearSm = this%WormObj%InvGearPtr%gearSm
            this%GearAxisOffset = -this%WormObj%XOffset
        else
            ! 如果WormObj或InvGearPtr不可用，设置默认值
            this%hMin = 0d0
            this%hMax = 0d0
            this%gearSm = 0d0
            this%GearAxisOffset = 0d0
        end if
        this%Ra = this%WormObj%InvGearPtr%ra1+0.02!0.02的半径超切量        
        ! 计算派生参数
        this%HMinCut = this%FGetHByThoeryLineHightInSt(this%hMin)
        this%HMaxCut = this%FGetHByThoeryLineHightInSt(this%hMax)
        
        ! 根据 FGetTheoryPointAndTangentInStForOneSideRough 逻辑初始化理论点
        call this%FGetTheoryPTForOneRough(this%HMinCut, this%TheoryTipPTForRough)
        call this%FGetTheoryPTForOneRough(this%HMaxCut, this%TheoryRootPTForRough)
    end subroutine MachineWormModify_SetBasicParameters_TAN

    !! FGetMachineRollerObj - 基于 Mathematica FGetMachineRollerObj 函数
    !subroutine MachineWormModify_FGetMachineRollerObj_TAN(this, inRollerObj)
    !    implicit none
    !    class(MachineWormModify_TAN), intent(inout) :: this
    !    type(MachineRoller_TAN), intent(in) :: inRollerObj
    !    integer :: tmpSideNotation
    !    
    !    ! 设置滚轮对象
    !    this%RollerObj = inRollerObj
    !    this%RollerHg = inRollerObj%Hg
    !    
    !    ! 根据压力角符号确定侧面标识
    !    tmpSideNotation = sign(1, int(this%RollerObj%alphan * 180d0 / 3.14159265359d0))
    !    
    !    ! 根据 Mathematica 逻辑，如果是负面，需要调整压力角
    !    if (tmpSideNotation < 0) then
    !        ! 对于负面，压力角取负值（在 Mathematica 中实现）
    !        ! 这里保持原有逻辑，实际计算在使用时处理
    !    end if
    !    
    !    ! 计算理论点和切线（对应 Mathematica 中的 TheoryTipPT 和 TheoryRootPT）
    !    call this%FGetTheoryPTForOneRough(this%HMinCut, this%TheoryTipPTForRough)
    !    call this%FGetTheoryPTForOneRough(this%HMaxCut, this%TheoryRootPTForRough)
    !    
    !end subroutine MachineWormModify_FGetMachineRollerObj_TAN

    ! FGetTheoryPTForOneRough - FGetTheoryPointAndTangentInStForOneSideRough（缩短名称）
    subroutine MachineWormModify_FGetTheoryPTForOneRough_TAN(this, inH, theoryPointAndTangent)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: inH
        real, intent(out) :: theoryPointAndTangent(4,2)  ! [4个分量, 2列：点和切线]
        
        ! 直接调用函数获取理论点和切线，调整存储位置
        ! 第1列存储理论点，第2列存储理论切线
        call this%STheoryRollLineInSt(inH, theoryPointAndTangent(:,1))
        call this%STheoryRollLineInStpDh(theoryPointAndTangent(:,2))
    end subroutine MachineWormModify_FGetTheoryPTForOneRough_TAN

    ! mw0StAFix - 计算变换矩阵（对应 Mathematica mw0StAFix）,已验证
    subroutine MachineWormModify_mw0StAFix_TAN(this, thetaG3, thetaG2, transformMatrix)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: thetaG3, thetaG2
        real, intent(out) :: transformMatrix(4,4)
        real :: cosTheta, sinTheta, fiToothUz, toothHeightAxisOffset
        
        ! 使用 CutPara%GetUz 获取 FiToothUzByThetaG（对应 Mathematica FiToothUzByThetaG）
        if (associated(this%CutPara)) then
            fiToothUz = this%CutPara%GetUz(thetaG2 + thetaG3)
            toothHeightAxisOffset = this%CutPara%ToothHeightAxisOffset
        else
            fiToothUz = 0d0
            toothHeightAxisOffset = 0d0
        end if
        
        cosTheta = cos(thetaG3)
        sinTheta = sin(thetaG3)
        !write(6,*) this%CutPara%itgCoef
        ! 构建变换矩阵（Mathematica mw0StAFix）
        ! 原始公式包含 ToothHeightAxisOffset 和 ToothAngleAxisOffset
        ! 只有 ToothAngleAxisOffset = 0，但 ToothHeightAxisOffset != 0
        transformMatrix = 0d0
        transformMatrix(1,1) = cosTheta
        transformMatrix(1,3) = sinTheta
        transformMatrix(1,4) = -this%XOffset + toothHeightAxisOffset * cosTheta + fiToothUz * sinTheta
        transformMatrix(2,2) = 1d0
        transformMatrix(3,1) = -sinTheta
        transformMatrix(3,3) = cosTheta
        transformMatrix(3,4) = cosTheta * fiToothUz - toothHeightAxisOffset * sinTheta
        transformMatrix(4,4) = 1d0
    end subroutine MachineWormModify_mw0StAFix_TAN

    ! mtSw0AFix - 计算逆变换矩阵（对应 Mathematica mtSw0AFix）,已验证
    subroutine MachineWormModify_mtSw0AFix_TAN(this, thetaG3, thetaG2, inverseTransformMatrix)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: thetaG3, thetaG2
        real, intent(out) :: inverseTransformMatrix(4,4)
        real :: cosTheta, sinTheta, fiToothUz, toothHeightAxisOffset
        
        ! 使用 CutPara%GetUz 获取 FiToothUzByThetaG（对应 Mathematica FiToothUzByThetaG）
        if (associated(this%CutPara)) then
            fiToothUz = this%CutPara%GetUz(thetaG2 + thetaG3)
            toothHeightAxisOffset = this%CutPara%ToothHeightAxisOffset
        else
            fiToothUz = 0d0
            toothHeightAxisOffset = 0d0
        end if        
        cosTheta = cos(thetaG3)
        sinTheta = sin(thetaG3)        
        ! 直接构建逆变换矩阵（Mathematica mtSw0AFix）
        inverseTransformMatrix = 0d0
        inverseTransformMatrix(1,1) = cosTheta
        inverseTransformMatrix(1,3) = -sinTheta
        inverseTransformMatrix(1,4) = -toothHeightAxisOffset + this%XOffset * cosTheta
        inverseTransformMatrix(2,2) = 1d0
        inverseTransformMatrix(3,1) = sinTheta
        inverseTransformMatrix(3,3) = cosTheta
        inverseTransformMatrix(3,4) = -fiToothUz + this%XOffset * sinTheta
        inverseTransformMatrix(4,4) = 1d0
    end subroutine MachineWormModify_mtSw0AFix_TAN

    ! STheoryRollLineInSt - 根据高度获取理论点坐标（对应 Mathematica STheoryRollLineInSt）,已验证
    subroutine MachineWormModify_STheoryRollLineInSt_TAN(this, h, theoryPoint)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: h
        real, intent(out) :: theoryPoint(4)
        real :: rollAlphan, correctAngle
        
        ! 从RollerObj获取参数
        rollAlphan = this%RollerObj%alphan
        correctAngle = this%RollerObj%CorrectAngle
        
        ! 计算理论线点（Mathematica STheoryRollLineInSt）
        if (abs(cos(rollAlphan)) > 1e-12) then
            theoryPoint(1) = h * cos(correctAngle + rollAlphan) / cos(rollAlphan)
            theoryPoint(2) = 0d0
            theoryPoint(3) = h * sin(correctAngle + rollAlphan) / cos(rollAlphan)
            theoryPoint(4) = 1d0
        else
            theoryPoint = [h, 0d0, 0d0, 1d0]
        end if
    end subroutine MachineWormModify_STheoryRollLineInSt_TAN

    ! STheoryRollLineInStDh - 带修正角的理论线切线（对应 Mathematica STheoryRollLineInStDh），对应齿形压力角，已验证
    subroutine MachineWormModify_STheoryRollLineInStDh_TAN(this, theoryTangent)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(out) :: theoryTangent(4)
        real :: rollAlphan, correctAngle
        
        ! 从RollerObj获取参数
        rollAlphan = this%RollerObj%alphan
        correctAngle = this%RollerObj%CorrectAngle
        
        ! 计算理论切线（Mathematica STheoryRollLineInStDh）
        ! STheoryRollLineInStDh[Rollalphan_, CorrectAngle_] = {Cos[CorrectAngle + Rollalphan], 0, Sin[CorrectAngle + Rollalphan], 0}
        theoryTangent(1) = cos(correctAngle + rollAlphan)
        theoryTangent(2) = 0d0
        theoryTangent(3) = sin(correctAngle + rollAlphan)
        theoryTangent(4) = 0d0
    end subroutine MachineWormModify_STheoryRollLineInStDh_TAN

    ! STheoryRollLineInStpDh - 不带修正角的理论线切线（对应 Mathematica STheoryRollLineInStpDh），对应刀具压力角，已验证
    subroutine MachineWormModify_STheoryRollLineInStpDh_TAN(this, theoryTangent)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(out) :: theoryTangent(4)
        real :: rollAlphan
        
        ! 从RollerObj获取参数
        rollAlphan = this%RollerObj%alphan
        
        ! 计算理论切线（Mathematica STheoryRollLineInStpDh）
        ! STheoryRollLineInStpDh[Rollalphan_] = {Cos[Rollalphan], 0, Sin[Rollalphan], 0}
        theoryTangent(1) = cos(rollAlphan)
        theoryTangent(2) = 0d0
        theoryTangent(3) = sin(rollAlphan)
        theoryTangent(4) = 0d0
    end subroutine MachineWormModify_STheoryRollLineInStpDh_TAN

    ! FGetHByThoeryLineHightInSt - 根据理论线获取高度（对应 Mathematica FGetHByThoeryLineHightInSt），已验证
    ! 现在直接调用RollerObj的FGetHaAfterAngleCorrect函数，因为计算逻辑完全一致
    real function MachineWormModify_FGetHByThoeryLineHightInSt_TAN(this, inH) result(h)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: inH
        
        ! 直接调用RollerObj的FGetHaAfterAngleCorrect函数
        ! 该函数计算结果与原来的计算逻辑完全一致：
        ! h = inH * cos(rollAlphan) / cos(correctAngle + rollAlphan)
        h = this%RollerObj%FGetHaAfterAngleCorrect(inH)
        
    end function MachineWormModify_FGetHByThoeryLineHightInSt_TAN

    ! FGetTheoryPointByRollerInSw0 - 对应 Mathematica FGetTheoryPointByRollerInSw0，已验证
    subroutine MachineWormModify_FGetTheoryPointByRollerInSw0_TAN(this, thetaG3, thetaG2, theoryCP, theoryCT, transformedResults)
    use TAN_BasicFunction
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: thetaG3, thetaG2
        real, intent(in) :: theoryCP(4), theoryCT(4)
        real, intent(out) :: transformedResults(4,2)  ! [4个分量, 2列：变换后的点和切线]
        real, allocatable :: transformMatrix(:,:)  ! 使用可分配数组        
        ! 分配变换矩阵
        allocate(transformMatrix(4,4))        
        ! 计算变换矩阵
        call this%mw0StAFix(thetaG3, thetaG2, transformMatrix)
        ! 将理论点和切线变换到蜗杆坐标系，调整存储位置
        ! 第1列存储变换后的点，第2列存储变换后的切线
        transformedResults(:,1) = matmul(transformMatrix, theoryCP)
        transformedResults(:,2) = matmul(transformMatrix, theoryCT)        
        ! 释放数组
        deallocate(transformMatrix)
    end subroutine MachineWormModify_FGetTheoryPointByRollerInSw0_TAN

    ! FGetRotAByVectorModify - 对应 Mathematica FGetRotAByVectorModify，已验证
    real function MachineWormModify_FGetRotAByVectorModify_TAN(this, wt, rt) result(rotA)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: wt(4), rt(4)
        ! 旋转角A的简化计算（对应 Mathematica FGetRotAByVectorModify）
        rotA = FGetRotA(wt(1), wt(3), rt(1), rt(3))
    end function MachineWormModify_FGetRotAByVectorModify_TAN

    ! FGetMachineCoorByPointAtSt - 对应 Mathematica FGetMachineCoorByPointAtSt，修正滚轮坐标，已验证
    subroutine MachineWormModify_FGetMachineCoorByPointAtSt_TAN(this, thetaG3, thetaG2, theoryCP, theoryCT, machineCoords)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: thetaG3, thetaG2
        real, intent(in) :: theoryCP(4), theoryCT(4)
        real, intent(out) :: machineCoords(5)  ! [X, Y, Z, RotA, RotB]
        real, allocatable :: transformedResults(:,:)  ! 使用可分配数组
        real :: rotA, rotB
        real :: rx, rz  ! 滚轮坐标        
        ! 分配数组，调整维度以匹配新的存储布局
        allocate(transformedResults(4,2))        
        ! 获取变换后的点和切线
        call this%FGetTheoryPointByRollerInSw0(thetaG3, thetaG2, theoryCP, theoryCT, transformedResults)        
        ! 计算旋转角A，使用滚轮的CutterPT切向量
        if (allocated(this%RollerObj%CutterPT)) then
            rotA = this%FGetRotAByVectorModify(transformedResults(:,2), this%RollerObj%CutterPT(:,2))
        else
            rotA = this%FGetRotAByVectorModify(transformedResults(:,2), [1d0, 0d0, 0d0, 0d0])
        end if        
        ! 修正：从RollerObj的CutterPT获取滚轮坐标
        if (allocated(this%RollerObj%CutterPT)) then
            rx = this%RollerObj%CutterPT(1,1)  ! CutterPT第1列第1行：滚轮X坐标
            rz = this%RollerObj%CutterPT(3,1)  ! CutterPT第1列第3行：滚轮Z坐标
        else
            rx = 0d0
            rz = 0d0
        end if        
        ! 使用 MachineModifyObj 计算机床坐标，使用正确的滚轮坐标
        if (associated(this%MachineModifyObj)) then
            call this%MachineModifyObj%FGetMachineCoorExternal( &
                transformedResults(1,1), transformedResults(3,1), &  ! wx, wz (第1列的x和z分量)
                rx, rz, &                                            ! rx, rz (滚轮坐标从CutterPT获取)
                rotA, &                                              ! rotA
                machineCoords(1:4))                                  ! 机床坐标
        else
            machineCoords(1:4) = [0d0, 0d0, 0d0, 1d0]
        end if
        
        ! 计算旋转角B
        if (associated(this%WormObj)) then
            rotB = this%WormAddAngle + (this%WormObj%iwg2 * thetaG2)
        else
            rotB = this%WormAddAngle
        end if      
        machineCoords(4) = rotA  ! 设置计算得到的rotA
        
        machineCoords(5) = rotB
        
        ! 释放数组
        deallocate(transformedResults)
    end subroutine MachineWormModify_FGetMachineCoorByPointAtSt_TAN

    ! FGetMachineCoorWithRotA - FGetMachineCoorByPointAtStWithRotA（缩短名称），修正滚轮坐标
    subroutine MachineWormModify_FGetMachineCoorWithRotA_TAN(this, thetaG3, thetaG2, rotA, theoryCP, machineCoords)
        implicit none
        class(MachineWormModify_TAN), intent(inout) :: this
        real, intent(in) :: thetaG3, thetaG2, rotA
        real, intent(in) :: theoryCP(4)
        real, intent(out) :: machineCoords(5)  ! [X, Y, Z, RotA, RotB]
        real, allocatable :: transformMatrix(:,:)  ! 使用可分配数组
        real, allocatable :: transformedPoint(:)   ! 使用可分配数组
        real :: rotB
        real :: rx, rz  ! 滚轮坐标        
        ! 分配数组
        allocate(transformMatrix(4,4))
        allocate(transformedPoint(4))        
        ! 计算变换矩阵
        call this%mw0StAFix(thetaG3, thetaG2, transformMatrix)
        
        ! 将理论点变换到蜗杆坐标系
        transformedPoint = matmul(transformMatrix, theoryCP)
        
        ! 修正：从RollerObj的CutterPT获取滚轮坐标
        if (allocated(this%RollerObj%CutterPT)) then
            rx = this%RollerObj%CutterPT(1,1)  ! CutterPT第1列第1行：滚轮X坐标
            rz = this%RollerObj%CutterPT(3,1)  ! CutterPT第1列第3行：滚轮Z坐标
        else
            rx = 0d0
            rz = 0d0
        end if
        
        ! 使用 MachineModifyObj 计算机床坐标，使用正确的滚轮坐标
        if (associated(this%MachineModifyObj)) then
            call this%MachineModifyObj%FGetMachineCoorExternal( &
                transformedPoint(1), transformedPoint(3), &      ! wx, wz
                rx, rz, &                                        ! rx, rz (滚轮坐标从CutterPT获取)
                rotA, &                                          ! rotA
                machineCoords(1:4))                              ! 机床坐标
        else
            machineCoords(1:4) = [0d0, 0d0, 0d0, 1d0]
        end if
        
        ! 计算旋转角B
        if (associated(this%WormObj)) then
            rotB = this%WormAddAngle + (this%WormObj%iwg2 * thetaG2)
        else
            rotB = this%WormAddAngle
        end if
        
        machineCoords(4) = rotA  ! 设置提供的rotA
        machineCoords(5) = rotB
        
        ! 释放数组
        deallocate(transformMatrix)
        deallocate(transformedPoint)
    end subroutine MachineWormModify_FGetMachineCoorWithRotA_TAN

    ! CalcWormAddAngleInternal - 内部计算WormAddAngle函数
    subroutine MachineWormModify_CalcWormAddAngleInternal_TAN(this)
        implicit none
        class(MachineWormModify_TAN), intent(inout) :: this
        real :: iwg2
        
        ! 从WormObj获取iwg2参数
        if (associated(this%WormObj)) then
            iwg2 = this%WormObj%iwg2
        else
            iwg2 = 1.0d0  ! 默认值
        end if
        
        ! 根据SideNotation选择计算公式
        if (this%SideNotation == 1) then
            ! 对应MachineRoughModifyObjPositive: iwg2*ThetaG2AddAngle
            this%WormAddAngle = iwg2 * this%ThetaG2AddAngle
        else
            ! 对应MachineRoughModifyObjNegative: iwg2*ThetaG2AddAngle-2*Pi
            this%WormAddAngle = iwg2 * this%ThetaG2AddAngle - 2d0 * Pi
        end if
    end subroutine MachineWormModify_CalcWormAddAngleInternal_TAN

    ! CalcWormAddAngle - 计算WormAddAngle，根据SideNotation选择计算公式
    ! 对应Mathematica代码：
    ! MachineRoughModifyObjPositive (SideNotation==1): iwg2*ThetaG2AddAngle  
    ! MachineRoughModifyObjNegative (SideNotation!=1): iwg2*ThetaG2AddAngle-2*Pi
    subroutine MachineWormModify_CalcWormAddAngle_TAN(this, thetaG2AddAngle)
        implicit none
        class(MachineWormModify_TAN), intent(inout) :: this
        real, intent(in) :: thetaG2AddAngle
        
        ! 设置ThetaG2AddAngle
        this%ThetaG2AddAngle = thetaG2AddAngle
        
        ! 调用内部计算函数
        call this%CalcWormAddAngleInternal()        
    end subroutine MachineWormModify_CalcWormAddAngle_TAN
    !对应FGetthetaG2Range
    !基于MeshEquForwtForthetaG2ForRollGeneral_Tan方程函数
    real function AuxiliaryGetthetaG2RangeForOneSide_Tan(InVar,InFuncObjPrtList) result(val)
    implicit none
    real::InVar(:)!ThetaG1
    type(c_ptr),optional::InFuncObjPrtList(:)  
    real,pointer::thetaG3,h
    type(FaceWorm_Tan),pointer::tmpWorm
    !解包
    call c_f_pointer(InFuncObjPrtList(1), ThetaG3)  
    call c_f_pointer(InFuncObjPrtList(2), h)  
    call c_f_pointer(InFuncObjPrtList(3), tmpWorm)  
    val=MeshEquForwtForthetaG2ForRollGeneral_Tan(ThetaG3+InVar(1),InVar(1),h,tmpWorm)
    return
    end function AuxiliaryGetthetaG2RangeForOneSide_Tan
    !FGetthetaG2ByThetaG3AndH
    real function GetRollerThetaG2ByThetaG3H_Tan(InThetaG3,InHH,InWormObj,InOptThetaG2) result(ans)
    use TAN_NumericSolveEqu
    implicit none
    real,target::InThetaG3,InHH
    type(FaceWorm_Tan),target::InWormObj
    real,optional::InOptThetaG2
    real,pointer::pTmpVar(:)
    type(c_ptr),pointer::pTempFuncObjPrtList(:)
    real::TmpIncr=1d-2
    allocate(pTmpVar(2))!第一个是解,其它是辅助函数
    allocate(pTempFuncObjPrtList(3))        
    if(PRESENT(InOptThetaG2)) then
        pTmpVar(1)=InOptThetaG2
    else
        pTmpVar(1)=0d0
    end if
    !封包    
    pTempFuncObjPrtList(1)=c_Loc(InThetaG3)
    pTempFuncObjPrtList(2)=c_Loc(InHH)
    pTempFuncObjPrtList(3)=c_Loc(InWormObj)
    pTmpVar(2)=pTmpVar(1)+1.0
    pTmpVar(1)=pTmpVar(1)-1.0
    pTmpVar(1)=FindScalarEquRootByBisection_Tan(AuxiliaryGetthetaG2RangeForOneSide_Tan,pTmpVar,pTempFuncObjPrtList)
    call FindScalarEquRootByNewton_Tan(AuxiliaryGetthetaG2RangeForOneSide_Tan,pTmpVar(1:1),pTempFuncObjPrtList)
    ans=pTmpVar(1)    
    deallocate(pTmpVar)    
    deallocate(pTempFuncObjPrtList)
    return
    end function GetRollerThetaG2ByThetaG3H_Tan
    !由thetaG3和H范围确定thetaG2范围,不考虑齿厚对应转角 FGetthetaG2Range
    subroutine FGetthetaG2RangeOneSide_TAN(InThetaG3,InMachineWormObj,OutThetaG2Range)
    implicit none
    real::InThetaG3,InHMin,InHMax
    type(MachineWormModify_TAN)::InMachineWormObj
    real::OutThetaG2Range(2)
    OutThetaG2Range(1)=GetRollerThetaG2ByThetaG3H_Tan(InThetaG3,InMachineWormObj%HMinCut,InMachineWormObj%WormObj)
    OutThetaG2Range(2)=GetRollerThetaG2ByThetaG3H_Tan(InThetaG3,InMachineWormObj%HMaxCut,InMachineWormObj%WormObj)  
    return
    end subroutine FGetthetaG2RangeOneSide_TAN
    !FGetThetaG2TheoryRange,计算thetaG2范围
    subroutine FGetThetaG2TheoryRange_TAN(InTheta3,InMachineObjPositive, InMachineObjNegative,OutThetaG2RangeTable)
    implicit none
    real::InTheta3
    type(MachineWormModify_TAN)::InMachineObjPositive, InMachineObjNegative
    real,allocatable::pTmpThetaG2Range(:,:)
    real::OutThetaG2RangeTable(2,2)
    real::TmpThicknessAngle
    allocate(pTmpThetaG2Range(2,2))!第一列正面，第二列负面
    ! 计算理论范围
    call FGetthetaG2RangeOneSide_TAN(InTheta3, InMachineObjPositive, pTmpThetaG2Range(:,1))
    call FGetthetaG2RangeOneSide_TAN(InTheta3, InMachineObjNegative, pTmpThetaG2Range(:,2))
    TmpThicknessAngle=InMachineObjPositive%WormObj%InvGearPtr%ThetaG2AddAngle-InMachineObjNegative%WormObj%InvGearPtr%ThetaG2AddAngle
    pTmpThetaG2Range(:,2)=pTmpThetaG2Range(:,2)+TmpThicknessAngle
    OutThetaG2RangeTable(:,1)=[minval(pTmpThetaG2Range),maxval(pTmpThetaG2Range)]
    pTmpThetaG2Range(:,:)=pTmpThetaG2Range(:,:)-TmpThicknessAngle
    OutThetaG2RangeTable(:,2)=[minval(pTmpThetaG2Range),maxval(pTmpThetaG2Range)]
    
    
    deallocate(pTmpThetaG2Range)
    return
    end subroutine FGetThetaG2TheoryRange_TAN

end module TAN_MachineWormModify