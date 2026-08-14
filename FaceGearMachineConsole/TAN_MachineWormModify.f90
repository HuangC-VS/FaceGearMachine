module TAN_MachineWormModify
    use TAN_FaceGearPair  ! 使用 FaceGearPair 模块
    use TAN_FaceGear      ! 添加 FaceGear 模块，用于 GetTheoryThetaG2RangeByTAndR_TAN 函数
    use TAN_MachineModify
    use TAN_MachineWorm
    use TAN_FaceRoller  ! 更新：使用合并后的TAN_FaceRoller模块
    use iso_c_binding, only: c_ptr, c_f_pointer, c_loc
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
        ! 加工控制参数
        real, allocatable :: EdgeZ(:)    ! 蜗杆边缘Z坐标数组（修改为可分配数组）
        real :: ZInterpDist = 1d0        ! Z向插补距离，在粗修时同一高度上相邻两点的Z向距离，考虑可以设置为滚轮宽度
        real :: ZFeedRate = 0.1d0        ! Z进给速度（无用）
        !real :: DepthFeed = 1d0          ! 每轮循环深度进给量
        real :: DepthFeedRough = 1d0   ! 粗加工每轮循环深度进给量
        real :: DepthFeedFine = 1d0     ! 精加工每轮循环深度进给量
        real :: ThetaG2Interp = 0d0      ! 刀具转角增量
        real :: CutStartHeight = 2d0      ! 起刀
        real :: CutRealDepth = 0d0      ! 实际切削深度        
        integer :: ThetaG3Count = 41     ! 单面螺旋线数
        real:: WormRoughModifySpeed=0d0 ! 蜗杆粗修转速
        real:: WormFindModifySpeed=0d0 ! 蜗杆精修转速
        real::  WormRoughFeedRate=0d0 ! 蜗杆粗修进给速度
        real::  WormFineFeedRate=0d0 ! 蜗杆精修进给速度
        real :: SideTolerance = 0.02d0   ! 侧边余量
        real, allocatable :: ThetaG2MeshRange(:)     ! ThetaG2展成加工范围（修改为可分配数组）
        real, allocatable :: ThetaG2ModifyRange(:)   ! ThetaG2展成加工范围（修改为可分配数组）
        real, allocatable :: ThetaG3ModifyRange(:)   ! ThetaG3修整加工范围（修改为可分配数组）        
        integer :: SideNotation = 0      ! 边标识，对应 FaceWorm_Tan%InvGearPtr%SideNotation
        ! 新增的可分配数组成员
        real, allocatable :: TheoryTipPTForRough(:,:)   ! (4,2) 理论顶端点和切线
        real, allocatable :: TheoryRootPTForRough(:,:)  ! (4,2) 理论根部点和切线
        
        ! 合并后的单一滚轮对象
        type(FaceRoller_Tan),pointer :: RollerActive    ! 激活的滚轮（当前使用的滚轮）
        type(FaceRoller_Tan) :: RollerRough    ! 粗加工滚轮
        type(FaceRoller_Tan) :: RollerFine     ! 精加工滚轮
        type(MachineWorm_TAN),pointer:: MachineWormObj => null() 
        ! 重构后的引用对象：用一个 FaceGearPair_Tan 成员替代原来的三个成员
        type(FaceGearPair_Tan), pointer :: GearPair => null()  ! 替代 WormObj、CutPara、FaceGearObj
        type(MachineModify_TAN), pointer :: MachineModifyObj => null()
    contains
        procedure :: init => MachineWormModify_Init_TAN
        procedure :: destroy => MachineWormModify_Destroy_TAN
        procedure :: SetBasicParameters => MachineWormModify_SetBasicParameters_TAN
        procedure :: SetRollerActive => MachineWormModify_SetRollerActive_TAN  ! 修改：设置单一滚轮对象
        procedure :: InitRollerFromFaceRoller => MachineWormModify_InitRollerFromFaceRoller_TAN  ! 修改：从FaceRoller初始化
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
        procedure :: FGetWormCutEdge => MachineWormModify_FGetWormCutEdge_TAN  ! 获取蜗杆切削边缘
        procedure :: FGetZMeshEndInSw0ForSingleSideRough => MachineWormModify_FGetZMeshEndInSw0ForSingleSideRough_TAN  ! 获取Z向加工结束位置
        ! 新增的数控代码生成函数
        procedure :: FGetToothTipInStForSingleSideRough => FGetToothTipInStForSingleSideRough_TAN
        procedure :: FGetMachineCoorByPointAtSw0WithRotA => FGetMachineCoorByPointAtSw0WithRotA_TAN
        procedure :: FGetMachineCoorByPointAtSw0 => FGetMachineCoorByPointAtSw0_TAN
        procedure :: FGetTheoryCutterPointInSw0 => FGetTheoryCutterPointInSw0_TAN
        final :: MachineWormModify_AutoDestroy_TAN
    end type MachineWormModify_TAN

contains

    ! 初始化 MachineWormModify_TAN
    subroutine MachineWormModify_Init_TAN(this, gearPair, machineModifyObj, FineRollerObj,MachineWormObj,InDeepFeedRought,InDeepFeedFine,InSideTolerence,InThetaG2Interp,InZInterpDist,InWormSpeed)
        implicit none
        class(MachineWormModify_TAN),target, intent(inout) :: this
        type(FaceGearPair_Tan), target, intent(in) :: gearPair
        type(MachineModify_TAN), target, intent(in) :: machineModifyObj
        type(FaceRoller_Tan), intent(in) :: FineRollerObj  ! 更新：使用合并后的FaceRoller_Tan类型
        type(MachineWorm_TAN), target, intent(in) :: MachineWormObj
        real, intent(in), optional :: InDeepFeedRought  ! 粗加工深度进给量
        real, intent(in), optional :: InDeepFeedFine    ! 精加工深度进给量
        real, intent(in), optional :: InSideTolerence     ! 侧边余量
        real,intent(in), optional :: InThetaG2Interp       ! 刀具转角增量
        real, intent(in), optional :: InZInterpDist         ! Z向插补距离
        real, intent(in), optional :: InWormSpeed         ! 蜗杆修整转速
        ! 设置对象引用
        this%GearPair => gearPair
        this%MachineModifyObj => machineModifyObj
        this%MachineWormObj => MachineWormObj
        this%RollerActive=>this%RollerRough  ! 默认激活粗加工滚轮
        ! 复制滚轮对象 - 使用从FaceRoller初始化的接口
        call this%RollerRough%init(FineRollerObj, 0.0)  ! 使用faceRollerInitFromFaceRoller接口，Hg=0
        call this%RollerFine%init(FineRollerObj)
        ! 从 GearPair%Worm 复制参数（对应 Mathematica 映射）
        this%XOffset = gearPair%Worm%XOffset        
        ! SideNotation 现在对应 GearPair%Worm%InvGearPtr%SideNotation
        ! 如果 InvGearPtr 未关联，则设置 SideNotation = 1
        if (associated(gearPair%Worm%InvGearPtr)) then
            this%SideNotation = gearPair%Worm%InvGearPtr%SideNotation
            ! 从InvGearPtr获取ThetaG2AddAngle并计算WormAddAngle
            this%ThetaG2AddAngle = gearPair%Worm%InvGearPtr%ThetaG2AddAngle
            call this%CalcWormAddAngleInternal()
        else
            this%SideNotation = 1  ! InvGearPtr 不可用时的默认值
            this%ThetaG2AddAngle = 0d0
            this%WormAddAngle = 0d0
        end if        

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
        
        ! 分配新的加工范围数组内存
        if (.not. allocated(this%ThetaG2MeshRange)) then
            allocate(this%ThetaG2MeshRange(2))
            this%ThetaG2MeshRange = 0d0
        end if
        
        if (.not. allocated(this%ThetaG2ModifyRange)) then
            allocate(this%ThetaG2ModifyRange(2))
            this%ThetaG2ModifyRange = 0d0
        end if
        
        if (.not. allocated(this%ThetaG3ModifyRange)) then
            allocate(this%ThetaG3ModifyRange(2))
            this%ThetaG3ModifyRange = 0d0
        end if        
        if (present(InDeepFeedRought)) then
            this%DepthFeedRough = InDeepFeedRought
        else
            this%DepthFeedRough = 0.02d0
        end if
        if (present(InDeepFeedFine)) then
            this%DepthFeedFine = InDeepFeedFine
        else
            this%DepthFeedFine = 0.02d0
        end if
        if (present(InSideTolerence)) then
            this%SideTolerance = InSideTolerence
        else
            this%SideTolerance = 0.08d0
        end if
        if (present(InThetaG2Interp)) then
            this%ThetaG2Interp = InThetaG2Interp
        else
            this%ThetaG2Interp = 0.2d0 * Degree ! 设置 ThetaG2Interp 从度转换为弧度（0.2度 = 0.00349066弧度）
        end if
        if (present(InZInterpDist)) then
            this%ZInterpDist = InZInterpDist
        else
            this%ZInterpDist  = this%RollerRough%sa
        end if
        if (present(InWormSpeed)) then
            this%WormRoughModifySpeed = InWormSpeed
            this%WormFindModifySpeed = InWormSpeed
            this%WormRoughFeedRate =real(ceiling(GetWormModifyFeedSpeed_TAN(this%WormRoughModifySpeed,this%GearPair%Worm%iwg2,this%GearPair%InvGear%rm1)))
            this%WormFineFeedRate = this%WormRoughFeedRate
        else
            this%WormRoughModifySpeed = 0d0
            this%WormFindModifySpeed = 0d0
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
        ! 释放新的加工范围数组
        if (allocated(this%ThetaG2MeshRange)) then
            deallocate(this%ThetaG2MeshRange)
        end if
        
        if (allocated(this%ThetaG2ModifyRange)) then
            deallocate(this%ThetaG2ModifyRange)
        end if        
        if (allocated(this%ThetaG3ModifyRange)) then
            deallocate(this%ThetaG3ModifyRange)
        end if        
        ! 销毁FaceRoller对象
        this%RollerActive => null()  
        ! 置空指针
        this%GearPair => null()
        this%MachineModifyObj => null()
        this%MachineWormObj => null()
    end subroutine MachineWormModify_Destroy_TAN

    ! 自动析构函数
    subroutine MachineWormModify_AutoDestroy_TAN(this)
        implicit none
        type(MachineWormModify_TAN), intent(inout) :: this
        call this%destroy()
    end subroutine MachineWormModify_AutoDestroy_TAN

    ! 修改：设置单一滚轮对象
    subroutine MachineWormModify_SetRollerActive_TAN(this, sg, dg, alphan, hg, tg, ha, invGear, ypw)
        use TAN_InvGear
        implicit none
        class(MachineWormModify_TAN), intent(inout) :: this
        real, intent(in) :: sg, dg, alphan, hg, tg, ha
        type(InvGear_Tan), intent(in), optional :: invGear  ! 可选的InvGear参数，用于计算CorrectAngle
        real, intent(in), optional :: ypw  ! 更新：ypw为可选参数，默认值为0
        
        ! 初始化RollerActive（ypw为可选参数，默认值为0）
        call this%RollerFine%init(sg, dg, alphan, hg, tg, ha, ypw)        
        ! 如果提供了InvGear，则计算CorrectAngle
        if (present(invGear)) then
            call this%RollerFine%CalcPara(invGear)
        end if
        call this%RollerActive%init(this%RollerFine,inHg=0.0)
    end subroutine MachineWormModify_SetRollerActive_TAN

    ! 修改：从FaceRoller_Tan初始化滚轮对象
    subroutine MachineWormModify_InitRollerFromFaceRoller_TAN(this, faceRoller, ypw)
        implicit none
        class(MachineWormModify_TAN), intent(inout) :: this
        type(FaceRoller_Tan), intent(in) :: faceRoller
        real, intent(in), optional :: ypw  ! 更新：ypw为可选参数，默认值为0
        
        ! 从FaceRoller_Tan初始化FaceRoller_Tan对象（ypw为可选参数，默认值为0）
        call this%RollerActive%init(faceRoller, faceRoller%Hg, ypw)
    end subroutine MachineWormModify_InitRollerFromFaceRoller_TAN

    ! 设置基本加工参数 - 简化版本，不需要输入参数，内部从GearPair获取
    subroutine MachineWormModify_SetBasicParameters_TAN(this)
        implicit none
        class(MachineWormModify_TAN), intent(inout) :: this
        real :: tmpThetaG2Range(2)  ! 临时存储理论ThetaG2范围        
        ! 内部设置参数，基于 GearPair 的属性
        if (associated(this%GearPair) .and. associated(this%GearPair%Worm%InvGearPtr)) then
            this%hMin = -this%GearPair%Worm%InvGearPtr%hf1
            this%hMax = this%GearPair%Worm%InvGearPtr%ha1
            this%gearSm = this%GearPair%Worm%InvGearPtr%gearSm
            this%GearAxisOffset = -this%GearPair%Worm%XOffset
        else
            ! 如果GearPair或InvGearPtr不可用，设置默认值
            this%hMin = 0d0
            this%hMax = 0d0
            this%gearSm = 0d0
            this%GearAxisOffset = 0d0
        end if
        this%Ra = this%GearPair%Worm%InvGearPtr%ra1+0.02!0.02的半径超切量        
        ! 计算派生参数
        this%HMinCut = this%FGetHByThoeryLineHightInSt(this%hMin)
        this%HMaxCut = this%FGetHByThoeryLineHightInSt(this%hMax)
        
        ! 根据 FGetTheoryPointAndTangentInStForOneSideRough 逻辑初始化理论点
        call this%FGetTheoryPTForOneRough(this%HMinCut, this%TheoryTipPTForRough)
        call this%FGetTheoryPTForOneRough(this%HMaxCut, this%TheoryRootPTForRough)
        
        ! 计算ThetaG2MeshRange和ThetaG2ModifyRange
        if (associated(this%GearPair)) then
            ! 调用GetTheoryThetaG2RangeByTAndR_TAN获取理论ThetaG2范围
            call GetTheoryThetaG2RangeByTAndR_TAN(this%GearPair%FaceGear, tmpThetaG2Range)
            
            ! 根据Mathematica代码：ThetaG2MeshRange = ThetaG2Range + [-0.02, +0.02]
            this%ThetaG2MeshRange(1) = tmpThetaG2Range(1) - 0.02d0
            this%ThetaG2MeshRange(2) = tmpThetaG2Range(2) + 0.02d0
            
            ! 根据Mathematica代码：ThetaG2ModifyRange = Reverse[-ThetaG2MeshRange]
            ! Reverse表示颠倒顺序，负号表示取负值
            this%ThetaG2ModifyRange(1) = -this%ThetaG2MeshRange(2)  ! 取第二个元素的负值作为第一个
            this%ThetaG2ModifyRange(2) = -this%ThetaG2MeshRange(1)  ! 取第一个元素的负值作为第二个
        else
            ! 默认值
            this%ThetaG2MeshRange = 0d0
            this%ThetaG2ModifyRange = 0d0
        end if       
        this%EdgeZ(1) = -this%MachineWormObj%Tw/2-0.1
        this%EdgeZ(2) = this%MachineWormObj%Tw/2+0.1        
        call FGetThetaG3RangeForOneSide_TAN(this,this%ThetaG3ModifyRange)

    end subroutine MachineWormModify_SetBasicParameters_TAN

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
    use TAN_BasicFunction
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: thetaG3, thetaG2
        real, intent(out) :: transformMatrix(4,4)
        real :: cosTheta, sinTheta, fiToothUz, toothHeightAxisOffset
        
        ! 使用 GearPair%Worm%CutPara%GetUz 获取 FiToothUzByThetaG（对应 Mathematica FiToothUzByThetaG）
        if (associated(this%GearPair)) then
            fiToothUz = this%GearPair%Worm%CutPara%GetUz(thetaG2 + thetaG3)
            toothHeightAxisOffset = this%GearPair%Worm%CutPara%ToothHeightAxisOffset
        else
            fiToothUz = 0d0
            toothHeightAxisOffset = 0d0
        end if
        
        cosTheta = cos(thetaG3)
        sinTheta = sin(thetaG3)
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
        !call printMatrixByDeviceNum_TAN(transformMatrix,6)
    end subroutine MachineWormModify_mw0StAFix_TAN

    ! mtSw0AFix - 计算逆变换矩阵（对应 Mathematica mtSw0AFix）,已验证
    subroutine MachineWormModify_mtSw0AFix_TAN(this, thetaG3, thetaG2, inverseTransformMatrix)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: thetaG3, thetaG2
        real, intent(out) :: inverseTransformMatrix(4,4)
        real :: cosTheta, sinTheta, fiToothUz, toothHeightAxisOffset
        
        ! 使用 GearPair%Worm%CutPara%GetUz 获取 FiToothUzByThetaG（对应 Mathematica FiToothUzByThetaG）
        if (associated(this%GearPair)) then
            fiToothUz = this%GearPair%Worm%CutPara%GetUz(thetaG2 + thetaG3)
            toothHeightAxisOffset = this%GearPair%Worm%CutPara%ToothHeightAxisOffset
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
        
        ! 从RollerActive获取参数
        rollAlphan = this%RollerActive%alphan
        correctAngle = this%RollerActive%CorrectAngle
        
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
        
        ! 从RollerActive获取参数
        rollAlphan = this%RollerActive%alphan
        correctAngle = this%RollerActive%CorrectAngle
        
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
        
        ! 从RollerActive获取参数
        rollAlphan = this%RollerActive%alphan
        
        ! 计算理论切线（Mathematica STheoryRollLineInStpDh）
        ! STheoryRollLineInStpDh[Rollalphan_] = {Cos[Rollalphan], 0, Sin[Rollalphan], 0}
        theoryTangent(1) = cos(rollAlphan)
        theoryTangent(2) = 0d0
        theoryTangent(3) = sin(rollAlphan)
        theoryTangent(4) = 0d0
    end subroutine MachineWormModify_STheoryRollLineInStpDh_TAN

    ! FGetHByThoeryLineHightInSt - 根据理论线获取高度（对应 Mathematica FGetHByThoeryLineHightInSt），已验证
    ! 现在直接调用RollerActive的FGetHaAfterAngleCorrect函数，因为计算逻辑完全一致
    real function MachineWormModify_FGetHByThoeryLineHightInSt_TAN(this, inH) result(h)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: inH
        
        ! 直接调用RollerActive的FGetHaAfterAngleCorrect函数
        ! 该函数计算结果与原来的计算逻辑完全一致：
        ! h = inH * cos(rollAlphan) / cos(correctAngle + rollAlphan)
        h = this%RollerActive%FGetHaAfterAngleCorrect(inH)
        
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
        real, allocatable :: transformedResults(:,:)  ! 用户可分配数组
        real :: rotA, rotB
        real :: rx, rz  ! 滚轮坐标        
        ! 分配数组，调整维度以匹配新的存储布局
        allocate(transformedResults(4,2))        
        ! 获取变换后的点和切线
        call this%FGetTheoryPointByRollerInSw0(thetaG3, thetaG2, theoryCP, theoryCT, transformedResults)        
        ! 计算旋转角A，使用滚轮的CutterPT切向量
        if (allocated(this%RollerActive%CutterPT)) then
            rotA = this%FGetRotAByVectorModify(transformedResults(:,2), this%RollerActive%CutterPT(:,2))
        else
            rotA = this%FGetRotAByVectorModify(transformedResults(:,2), [1d0, 0d0, 0d0, 0d0])
        end if        
        ! 修正：从RollerActive的CutterPT获取滚轮坐标
        if (allocated(this%RollerActive%CutterPT)) then
            rx = this%RollerActive%CutterPT(1,1)  ! CutterPT第1列第1行：滚轮X坐标
            rz = this%RollerActive%CutterPT(3,1)  ! CutterPT第1列第3行：滚轮Z坐标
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
        if (associated(this%GearPair)) then
            rotB = this%WormAddAngle + (this%GearPair%Worm%iwg2 * thetaG2)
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
        ! 修正：从RollerActive的CutterPT获取滚轮坐标
        if (allocated(this%RollerActive%CutterPT)) then
            rx = this%RollerActive%CutterPT(1,1)  ! CutterPT第1列第1行：滚轮X坐标
            rz = this%RollerActive%CutterPT(3,1)  ! CutterPT第1列第3行：滚轮Z坐标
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
        if (associated(this%GearPair)) then
            rotB = this%WormAddAngle + (this%GearPair%Worm%iwg2 * thetaG2)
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
        use TAN_BasicCoef, only: PI
        implicit none
        class(MachineWormModify_TAN), intent(inout) :: this
        real :: iwg2
        
        ! 从GearPair获取iwg2参数
        if (associated(this%GearPair)) then
            iwg2 = this%GearPair%Worm%iwg2
        else
            iwg2 = 1.0d0  ! 默认值
        end if
        
        ! 根据SideNotation选择计算公式
        if (this%SideNotation == 1) then
            ! 对应MachineRoughModifyObjPositive: iwg2*ThetaG2AddAngle
            this%WormAddAngle = iwg2 * this%ThetaG2AddAngle
        else
            ! 对应MachineRoughModifyObjNegative: iwg2*ThetaG2AddAngle-2*Pi
            this%WormAddAngle = iwg2 * this%ThetaG2AddAngle - 2d0 * PI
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
    !计算加工范围,好像没有用上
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
    !由thetaG3和H范围确定thetaG2范围,不考虑齿厚对应转角 FGetthetaG2Range,已验证,添加最小值在前的判断
    subroutine FGetthetaG2RangeOneSide_TAN(InThetaG3,InMachineWormObj,OutThetaG2Range)
        implicit none
        real::InThetaG3,InHMin,InHMax
        type(MachineWormModify_TAN)::InMachineWormObj
        real::TmpVar
        real::OutThetaG2Range(2)
        OutThetaG2Range(1)=GetRollerThetaG2ByThetaG3H_Tan(InThetaG3,InMachineWormObj%HMinCut,InMachineWormObj%GearPair%Worm)
        OutThetaG2Range(2)=GetRollerThetaG2ByThetaG3H_Tan(InThetaG3,InMachineWormObj%HMaxCut,InMachineWormObj%GearPair%Worm)  
        TmpVar=minval(OutThetaG2Range)        
        OutThetaG2Range(2)=maxval(OutThetaG2Range)
        OutThetaG2Range(1)=TmpVar
        return
        end subroutine FGetthetaG2RangeOneSide_TAN
    !基于附加齿厚角计算thetaG2范围,FGetTwoSideThetaG2RangeTable,已验证
    subroutine FGetTwoSideThetaG2RangeTable_TAN(InThicknessAngle, InThetaG2RangePositive, InThetaG2RangeNegative,OutThetaG2RangeTable)
        implicit none
        real::InThicknessAngle,InThetaG2RangePositive(2),InThetaG2RangeNegative(2),OutThetaG2RangeTable(2,2)
        real,allocatable::pTmpThetaG2Range(:,:)
        allocate(pTmpThetaG2Range(2,2))!第一列正面，第二列负面
        pTmpThetaG2Range(:,1)=InThetaG2RangePositive
        pTmpThetaG2Range(:,2)=InThetaG2RangeNegative
        pTmpThetaG2Range(:,2)=pTmpThetaG2Range(:,2)+InThicknessAngle
        OutThetaG2RangeTable(:,1)=[minval(pTmpThetaG2Range),maxval(pTmpThetaG2Range)]
        pTmpThetaG2Range(:,:)=pTmpThetaG2Range(:,:)-InThicknessAngle
        OutThetaG2RangeTable(:,2)=[minval(pTmpThetaG2Range),maxval(pTmpThetaG2Range)]     
        deallocate(pTmpThetaG2Range)
        return
    end subroutine FGetTwoSideThetaG2RangeTable_TAN
    !FGetThetaG2TheoryRange,计算thetaG2范围,基于ThetaG3,已验证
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
        TmpThicknessAngle=InMachineObjPositive%GearPair%Worm%InvGearPtr%ThetaG2AddAngle-InMachineObjNegative%GearPair%Worm%InvGearPtr%ThetaG2AddAngle
        call  FGetTwoSideThetaG2RangeTable_TAN(TmpThicknessAngle, pTmpThetaG2Range(:,1), pTmpThetaG2Range(:,2),OutThetaG2RangeTable)
        deallocate(pTmpThetaG2Range)
        return
    end subroutine FGetThetaG2TheoryRange_TAN
    
    
    
    !求ThetaG3范围
    !先求理论模型ThetaG2范围
    real function AuxiliaryFGetThetaG3ByThetaG2AndH_Tan(InVar,InFuncObjPrtList) result(val)
    implicit none
    real::InVar(:)!ThetaG1
    type(c_ptr),optional::InFuncObjPrtList(:)  
    real,pointer::thetaG2,h
    type(FaceWorm_Tan),pointer::tmpWorm
    !解包
    call c_f_pointer(InFuncObjPrtList(1), ThetaG2)  
    call c_f_pointer(InFuncObjPrtList(2), h)  
    call c_f_pointer(InFuncObjPrtList(3), tmpWorm)  
    val=MeshEquForwtForthetaG2ForRollGeneral_Tan(ThetaG2+InVar(1),ThetaG2,h,tmpWorm)
    return
    end function AuxiliaryFGetThetaG3ByThetaG2AndH_Tan    
    !FGetthetaG2ByThetaG3AndH
    real function FGetThetaG3ByThetaG2AndH_Tan(InThetaG2,InHH,InWormObj,InOptThetaG3) result(ans)
    use TAN_NumericSolveEqu
    implicit none
    real,target::InThetaG2,InHH
    type(FaceWorm_Tan),target::InWormObj
    real,optional::InOptThetaG3
    real,pointer::pTmpVar(:)
    type(c_ptr),pointer::pTempFuncObjPrtList(:)
    real::TmpIncr=1d-2
    allocate(pTmpVar(2))!第一个是解,其它是辅助函数
    allocate(pTempFuncObjPrtList(3))        
    if(PRESENT(InOptThetaG3)) then
        pTmpVar(1)=InOptThetaG3
    else
        pTmpVar(1)=sign(0.2,InWormObj%InvGearPtr%alphan)
    end if
    !封包    
    pTempFuncObjPrtList(1)=c_Loc(InThetaG2)
    pTempFuncObjPrtList(2)=c_Loc(InHH)
    pTempFuncObjPrtList(3)=c_Loc(InWormObj)
    pTmpVar(2)=pTmpVar(1)+1.0
    pTmpVar(1)=pTmpVar(1)-1.0
    pTmpVar(1)=FindScalarEquRootByBisection_Tan(AuxiliaryFGetThetaG3ByThetaG2AndH_Tan,pTmpVar,pTempFuncObjPrtList)
    call FindScalarEquRootByNewton_Tan(AuxiliaryFGetThetaG3ByThetaG2AndH_Tan,pTmpVar(1:1),pTempFuncObjPrtList)
    ans=pTmpVar(1)    
    deallocate(pTmpVar)    
    deallocate(pTempFuncObjPrtList)
    return
    end function FGetThetaG3ByThetaG2AndH_Tan
    !FGetThetaG3RangeTable
    subroutine FGetThetaG3RangeForOneSide_TAN(InMachineGearPairObj,OutThetaG3Range)
    implicit none
    type(MachineWormModify_TAN)::InMachineGearPairObj
    real::OutThetaG3Range(2)
    real,allocatable::pTmpThetaG3Range(:,:)
    real,allocatable::pTmpVal(:)
    integer::i,j
    allocate(pTmpVal(2))!"HMinCut"和"HMaxCut"
    allocate(pTmpThetaG3Range(2,2))
    pTmpVal(1)=InMachineGearPairObj%HMinCut
    pTmpVal(2)=InMachineGearPairObj%HMaxCut
    do i=1,2
        do j=1,2
            pTmpThetaG3Range(i,j)=FGetThetaG3ByThetaG2AndH_Tan(InMachineGearPairObj%ThetaG2ModifyRange(i),pTmpVal(j),InMachineGearPairObj%GearPair%Worm) 
        end do
    end do
    OutThetaG3Range(1)=minval(pTmpThetaG3Range)
    OutThetaG3Range(2)=maxval(pTmpThetaG3Range)
    deallocate(pTmpVal)
    deallocate(pTmpThetaG3Range)
    return
    end subroutine FGetThetaG3RangeForOneSide_TAN
    !综合考虑两侧刀具的ThetaG3范围
    subroutine FGetThetaG3RangeForTwoSide_TAN(InMachineWormModifyObjP,InMachineWormModifyObjN,OutThetaG3Range)
    implicit none
    type(MachineWormModify_TAN)::InMachineWormModifyObjP,InMachineWormModifyObjN
    real::OutThetaG3Range(2)
    real,allocatable::pTmpThetaG3Range(:,:)
    allocate(pTmpThetaG3Range(2,2))!第一列正面，第二列负面
    call FGetThetaG3RangeForOneSide_TAN(InMachineWormModifyObjP,pTmpThetaG3Range(:,1))
    call FGetThetaG3RangeForOneSide_TAN(InMachineWormModifyObjN,pTmpThetaG3Range(:,2))
    OutThetaG3Range(1)=minval(pTmpThetaG3Range)
    OutThetaG3Range(2)=maxval(pTmpThetaG3Range)
    deallocate(pTmpThetaG3Range)
    return
    end subroutine FGetThetaG3RangeForTwoSide_TAN
    
    !刀盘平放开槽时的点位FGetPointByThoeryLineHightInSt
    subroutine FGetPointByThoeryLineHightInSt_TAN( inH, InMachineWormObj,point)
        implicit none
        type(MachineWormModify_TAN), intent(in) :: InMachineWormObj
        real, intent(in) :: inH
        real, intent(out) :: point(4)
        point(1)=inH
        point(2)=0d0
        point(3)=InH*tan(InMachineWormObj%GearPair%InvGear%alphan)
        point(4)=1d0
    end subroutine FGetPointByThoeryLineHightInSt_TAN
    !获取初切时的刀具顶点和切点,在刀具坐标系中
    subroutine FGetCutterPointForRough_TAN(InTheoryH,InMachineWormObj,InRollerObj,OutCutterPoint)
    implicit none
    real::InTheoryH
    type(MachineWormModify_TAN),intent(in)::InMachineWormObj
    type(FaceRoller_Tan),intent(in)::InRollerObj
    real::OutCutterPoint(4)!第一列顶点，第二列切点
    if(abs(InMachineWormObj%GearPair%InvGear%alphan)>abs(InRollerObj%alphan)) then
        call FGetPointByThoeryLineHightInSt_TAN( InTheoryH, InMachineWormObj,OutCutterPoint(:))
    else
        OutCutterPoint(:)=InMachineWormObj%TheoryRootPTForRough(:,1)+(InTheoryH-InMachineWormObj%hMin)/cos(InRollerObj%alphan)*InMachineWormObj%TheoryRootPTForRough(:,2)
    end if
    
    return
    end subroutine FGetCutterPointForRough_TAN
    
    !获取单边的理论点和切线, 根据ThetaG2范围
    ! FGetZMeshEndInSw0ForSingleSideRough - 对应 Mathematica FGetZMeshEndInSw0ForSingleSideRough
    subroutine MachineWormModify_FGetZMeshEndInSw0ForSingleSideRough_TAN(this, InThetaG3, InThetaG2Edge, InTheoryH, OutZEdgePT, OutPointInSt)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: InThetaG3, InTheoryH
        real, intent(in) :: InThetaG2Edge(2)  ! 对应 Mathematica InThetaG2Edge_（两个边缘值）
        real, intent(out) :: OutZEdgePT(4,4)  ! 对应 Mathematica OutZEdgePT{{,}}（4个分量，2个边缘点）
        real, intent(out) :: OutPointInSt(4)  ! 对应 Mathematica OutPointInSt={}        
        call FGetCutterPointForRough_TAN(InTheoryH, this,this%RollerActive, OutPointInSt)
        ! 计算第一个边缘点
        ! 对应 Mathematica: OutZEdgePT[[1]]=FGetTheoryPointByRollerInSw0[InThetaG3,InThetaG2Edge[[1]],OutPointInSt,InMachineObj["RollerCutterPT"][[2]],InMachineObj["ParRollModify"]]
        call this%FGetTheoryPointByRollerInSw0(InThetaG3, InThetaG2Edge(1), OutPointInSt, this%RollerActive%CutterPT(:,2), OutZEdgePT(:,1:2))        
        ! 计算第二个边缘点  
        ! 对应 Mathematica: OutZEdgePT[[2]]=FGetTheoryPointByRollerInSw0[InThetaG3,InThetaG2Edge[[2]],OutPointInSt,InMachineObj["RollerCutterPT"][[2]],InMachineObj["ParRollModify"]]
        call this%FGetTheoryPointByRollerInSw0(InThetaG3, InThetaG2Edge(2), OutPointInSt, this%RollerActive%CutterPT(:,2), OutZEdgePT(:,3:4))
        ! 函数返回 {OutZEdgePT, tmpPointInSt}，在Fortran中通过输出参数实现        
    end subroutine MachineWormModify_FGetZMeshEndInSw0ForSingleSideRough_TAN
    
    ! FGetWormCutEdge - 对应 Mathematica FGetWormCutEdge，计算蜗杆切削边缘Z坐标范围
    subroutine MachineWormModify_FGetWormCutEdge_TAN(this, InMeshZEdgePT, OutWormEdgeZ0)
        use TAN_GeometryLine  ! 使用几何线模块中的函数
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: InMeshZEdgePT(4,4)  ! 对应 Mathematica InMeshZEdgePT_
        ! InMeshZEdgePT(:,1) 对应 InMeshZEdgePT[[1,1,1]]
        ! InMeshZEdgePT(:,2) 对应 InMeshZEdgePT[[1,2,1]]
        ! InMeshZEdgePT(:,3) 对应 InMeshZEdgePT[[2,1,1]]
        ! InMeshZEdgePT(:,4) 对应 InMeshZEdgePT[[2,2,1]]
        real, intent(out) :: OutWormEdgeZ0(2)  ! 对应 Mathematica tmpWormEdgeZ0={,}
        
        ! 局部变量
        real :: tmpLineDistance  ! 点到直线距离
        real,allocatable:: tmpWormMeshEdge(:,:)  ! 直线与圆的交点 [x,z; x,z]
        allocate(tmpWormMeshEdge(2,2))
        ! 先判断是否在圆范围内
        ! 对应 Mathematica: tmpLineDistance=FStraightLinePointDistance[InMeshZEdgePT[[1,1,1]],InMeshZEdgePT[[1,1,3]],InMeshZEdgePT[[2,1,1]],InMeshZEdgePT[[2,1,3]],InMachineObj["GearAxisOffset"],0]
        tmpLineDistance = FStraightLinePointDistance_TAN( &
            InMeshZEdgePT(1,1), InMeshZEdgePT(3,1), &  ! x0, z0 (第1列的x,z分量)
            InMeshZEdgePT(1,3), InMeshZEdgePT(3,3), &  ! x1, z1 (第3列的x,z分量)
            this%GearAxisOffset, 0.0)                 ! 点坐标 (GearAxisOffset, 0)
        
        ! 判断圆与啮合轨迹是否有交点
        ! 对应 Mathematica: If[tmpLineDistance<InMachineObj["Ra"]+InMachineObj["GearAxisOffset"]
        if (tmpLineDistance < this%Ra + this%GearAxisOffset) then
            ! 如果圆与啮合轨迹有交点
            call GetInterPointBetweenLineAndCircle_TAN( &
                InMeshZEdgePT(1,1), InMeshZEdgePT(3,1), &  ! x0, z0 (第1列的x,z分量)
                InMeshZEdgePT(1,3), InMeshZEdgePT(3,3), &  ! x1, z1 (第3列的x,z分量)
                this%Ra, this%GearAxisOffset, 0.0, &      ! 圆参数：半径，圆心x，圆心z
                tmpWormMeshEdge(1,:), tmpWormMeshEdge(2,:)) ! 两个交点
            
            ! 对应 Mathematica: tmpWormEdgeZ0={Min[tmpWormMeshEdge[[;;,2]]],Max[tmpWormMeshEdge[[;;,2]]]}
            ! 在Fortran中，第2列对应Z坐标
            OutWormEdgeZ0(1) = min(tmpWormMeshEdge(1,2), tmpWormMeshEdge(2,2))  ! 最小Z
            OutWormEdgeZ0(2) = max(tmpWormMeshEdge(1,2), tmpWormMeshEdge(2,2))  ! 最大Z
            
            ! 边界条件检查和修正
            ! 对应 Mathematica: If[tmpWormEdgeZ0[[1]]<InMachineObj["WormEdgeZ"][[1]],tmpWormEdgeZ0[[1]]=InMachineObj["WormEdgeZ"][[1]]]
            if (OutWormEdgeZ0(1) < this%EdgeZ(1)) then
                OutWormEdgeZ0(1) = this%EdgeZ(1)
            end if
            
            ! 对应 Mathematica: If[tmpWormEdgeZ0[[1]]<InMeshZEdgePT[[1,1,3]],tmpWormEdgeZ0[[1]]=InMeshZEdgePT[[1,1,3]]]
            if (OutWormEdgeZ0(1) < InMeshZEdgePT(3,1)) then
                OutWormEdgeZ0(1) = InMeshZEdgePT(3,1)
            end if
            
            ! 对应 Mathematica: If[tmpWormEdgeZ0[[2]]>InMachineObj["WormEdgeZ"][[2]],tmpWormEdgeZ0[[2]]=InMachineObj["WormEdgeZ"][[2]]]
            if (OutWormEdgeZ0(2) > this%EdgeZ(2)) then
                OutWormEdgeZ0(2) = this%EdgeZ(2)
            end if
            
            ! 对应 Mathematica: If[tmpWormEdgeZ0[[2]]>InMeshZEdgePT[[2,1,3]],tmpWormEdgeZ0[[2]]=InMeshZEdgePT[[2,1,3]]]
            if (OutWormEdgeZ0(2) > InMeshZEdgePT(3,3)) then
                OutWormEdgeZ0(2) = InMeshZEdgePT(3,3)
            end if
        else
            ! 如果圆与啮合轨迹没有交点
            ! 对应 Mathematica: tmpWormEdgeZ0={0,0}
            OutWormEdgeZ0 = [0.0, 0.0]
        end if
        deallocate(tmpWormMeshEdge)
        return
        
    end subroutine MachineWormModify_FGetWormCutEdge_TAN
    !根据两边缘点和对应的理论刀尖点求对应theta2,FGetTheta2ByZw0ThoeryPointWithA[InThetaG3_, InRX_, InRZ_, InZw0_]
    !辅助方程
    real function AuxiliaryFGetThetaG2ByZw0ThoeryPointWithA_Tan(InVar,InFuncObjPrtList) result(val)
    implicit none
        real::InVar(:)!ThetaG2
        type(c_ptr),optional::InFuncObjPrtList(:)
        real :: InThetaG2     ! ThetaG2 参数
        real, pointer:: InThetaG3     ! ThetaG3 参数  
        real, pointer :: InRX, InRZ    ! R坐标分量
        real, pointer:: InZw0
        type(FaceWorm_Tan), pointer :: InWormObj  ! 蜗杆对象        
        ! 局部变量
        real :: rm1           ! 齿轮中径半径
        real :: fiToothUz     ! 对应 FiToothUzByThetaG (GetUz方法)
        real :: cosG3, sinG3  ! 三角函数值
        call c_f_pointer(InFuncObjPrtList(1), InThetaG3)
        call c_f_pointer(InFuncObjPrtList(2), InRX)
        call c_f_pointer(InFuncObjPrtList(3), InRZ)
        call c_f_pointer(InFuncObjPrtList(4), InZw0)
        call c_f_pointer(InFuncObjPrtList(5), InWormObj)
        rm1 = InWormObj%InvGearPtr%rm1        
        ! 获取 FiToothUzByThetaG 值（对应 CutPara 的 GetUz 方法）
        fiToothUz = InWormObj%CutPara%GetUz(InVar(1) + InThetaG3)        
        ! 计算三角函数值
        cosG3 = cos(InThetaG3)
        sinG3 = sin(InThetaG3)        
        ! 计算方程值
        ! 对应: InRZ Cos[InThetaG3]+Cos[InThetaG3] FiToothUzByThetaG[InThetaG2+InThetaG3,itg1,aa,thetaGm]-InRX Sin[InThetaG3]-rm1 Sin[InThetaG3]
        val = InRZ * cosG3 + cosG3 * fiToothUz - InRX * sinG3 - rm1 * sinG3-InZw0
        return
    end function AuxiliaryFGetThetaG2ByZw0ThoeryPointWithA_Tan
    !对应FGetTheta2ByZw0TPVector
    real function FGetThetaG2ByZw0ThoeryPointWithA_Tan(InThetaG3, InThoeryPoint, InZw0, InWormObj, InOptThetaG2) result(ans)
    use TAN_NumericSolveEqu
    implicit none
    real,target::InThetaG3, InThoeryPoint(:), InZw0
    type(FaceWorm_Tan),target::InWormObj
    real,optional::InOptThetaG2
    type(c_ptr),pointer::pTempFuncObjPrtList(:)
    real,allocatable::pTmpVar(:)
    allocate(pTmpVar(2))!第一个是解,其它是辅助函数
    if (PRESENT(InOptThetaG2)) then
        pTmpVar(1)=InOptThetaG2
    else
        pTmpVar(1)=0d0
    end if
    allocate(pTempFuncObjPrtList(5))
    pTempFuncObjPrtList(1)=c_Loc(InThetaG3)
    pTempFuncObjPrtList(2)=c_Loc(InThoeryPoint(1))
    pTempFuncObjPrtList(3)=c_Loc(InThoeryPoint(3))
    pTempFuncObjPrtList(4)=c_Loc(InZw0)
    pTempFuncObjPrtList(5)=c_Loc(InWormObj)
    call FindScalarEquRootByIteration_Tan(AuxiliaryFGetThetaG2ByZw0ThoeryPointWithA_Tan,pTmpVar,pTempFuncObjPrtList)
    ans=pTmpVar(1)
    deallocate(pTempFuncObjPrtList)
    deallocate(pTmpVar)
    return
    end function FGetThetaG2ByZw0ThoeryPointWithA_Tan
    
    !! ================== 新增的数控代码生成函数 ==================

    ! 获取初加工时刀具单边的在刀具坐标系的顶部理论点，考虑了压力角不等的情况
    ! 对应 Mathematica FGetToothTipInStForSingleSideRough,已验证
    subroutine FGetToothTipInStForSingleSideRough_TAN(this, thetaG3, theoryH, outPointInSt)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: thetaG3, theoryH
        real, intent(out) :: outPointInSt(4)
        
        ! 如果刀具齿形角小于齿轮压力角
        if (abs(this%RollerActive%alphan) <= abs(this%GearPair%InvGear%alphan)) then
            ! 理论高度，从hMax到hMin
            call FGetPointByThoeryLineHightInSt_TAN(theoryH, this, outPointInSt)
        else
            ! 否则，使用TheoryRootPTForRough计算,此时,刀具顶点是按照根部为基准点,沿滚轮齿形方向移动deltaH/cos(alphan)得到的
            outPointInSt = this%TheoryRootPTForRough(:,1) + &
                          (theoryH - this%hMax) / cos(this%RollerActive%alphan) * &
                          this%TheoryRootPTForRough(:,2)
        end if
    end subroutine FGetToothTipInStForSingleSideRough_TAN

    ! 根据Sw0中的点求加工轴坐标（带预设RotA）
    ! 对应 Mathematica FGetMachineCoorByPointAtSw0WithRotA,已验证
    subroutine FGetMachineCoorByPointAtSw0WithRotA_TAN(this, thetaG3, thetaG2, rotA, pointInSw, outMachineCoords)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: thetaG3, thetaG2, rotA
        real, intent(in) :: pointInSw(4)
        real, intent(out) :: outMachineCoords(5)  ! [X, Y, Z, A, B]
        
        real :: tmpU(4), tmpRotB
        
        ! 使用MachineModifyObj计算机床坐标
        if (associated(this%MachineModifyObj) .and. allocated(this%RollerActive%CutterPT)) then
            call this%MachineModifyObj%FGetMachineCoorExternal( &
                pointInSw(1), pointInSw(3), &                     ! wx, wz
                this%RollerActive%CutterPT(1,1), this%RollerActive%CutterPT(3,1), &  ! rx, rz
                rotA, tmpU)
            outMachineCoords(1:4) = tmpU(1:4)
        else
            outMachineCoords(1:4) = [0d0, 0d0, 0d0, 1d0]
        end if
        
        ! 计算RotB
        if (associated(this%GearPair)) then
            tmpRotB = this%WormAddAngle + (this%GearPair%Worm%iwg2 * thetaG2)
        else
            tmpRotB = this%WormAddAngle
        end if
        
        outMachineCoords(4) = rotA
        outMachineCoords(5) = tmpRotB
    end subroutine FGetMachineCoorByPointAtSw0WithRotA_TAN

    ! 根据Sw0中的点和切线求加工轴坐标（同时计算A轴转角），已验证
    ! 对应 Mathematica FGetMachineCoorByPointAtSw0
    subroutine FGetMachineCoorByPointAtSw0_TAN(this, thetaG3, thetaG2, pointInSw, tangentInSw, outMachineCoords)
        implicit none
        class(MachineWormModify_TAN), intent(inout) :: this
        real, intent(in) :: thetaG3, thetaG2
        real, intent(in) :: pointInSw(4), tangentInSw(4)
        real, intent(out) :: outMachineCoords(5)  ! [X, Y, Z, A, B]
        
        real :: tmpRotA
        
        ! 计算RotA
        if (allocated(this%RollerActive%CutterPT)) then
            tmpRotA = this%FGetRotAByVectorModify(tangentInSw, this%RollerActive%CutterPT(:,2))
        else
            tmpRotA = 0d0
        end if
        
        ! 调用带RotA的版本
        call this%FGetMachineCoorByPointAtSw0WithRotA(thetaG3, thetaG2, tmpRotA, pointInSw, outMachineCoords)
    end subroutine FGetMachineCoorByPointAtSw0_TAN

    ! 根据理论刀具坐标系的中点，获取其在Sw0中坐标
    ! 对应 Mathematica FGetTheoryCutterPointInSw0，已验证
    subroutine FGetTheoryCutterPointInSw0_TAN(this, thetaG3, thetaG2, theoryCutterPoint, outPointInSw0)
        implicit none
        class(MachineWormModify_TAN), intent(in) :: this
        real, intent(in) :: thetaG3, thetaG2
        real, intent(in) :: theoryCutterPoint(4)
        real, intent(out) :: outPointInSw0(4)        
        real, allocatable :: tmpTransformMatrix(:,:)        
        ! 分配并计算变换矩阵
        allocate(tmpTransformMatrix(4,4))
        call this%mw0StAFix(thetaG3, thetaG2, tmpTransformMatrix)
        outPointInSw0 = matmul(tmpTransformMatrix, theoryCutterPoint)
        deallocate(tmpTransformMatrix)
    end subroutine FGetTheoryCutterPointInSw0_TAN

    ! 根据Zdelta求对应一个thetaG3，thetaG2和H的Z向走刀距离
    ! 对应 Mathematica FGetZDistAtThetaGAndH - 静态成员函数，不含this参数，已验证
    real function FGetZDistAtThetaGAndH_TAN(thetaG3, thetaG2, cutPointInStPositive, cutPointInStNegative, &
                                           machineObjPositive, machineObjNegative) result(tmpZTotalDist)
        implicit none
        real, intent(in) :: thetaG3, thetaG2
        real, intent(in) :: cutPointInStPositive(4), cutPointInStNegative(4)
        type(MachineWormModify_TAN), intent(in) :: machineObjPositive, machineObjNegative
        
        real :: tmpCutPointInSw0Positive(4), tmpCutPointInSw0Negative(4)
        real :: tmpThetaG2Negative
        tmpThetaG2Negative=thetaG2+machineObjNegative%ThetaG2AddAngle-machineObjPositive%ThetaG2AddAngle
        ! 求取刀具点在蜗杆坐标系值 - 使用对应的机床对象调用
        call machineObjPositive%FGetTheoryCutterPointInSw0(thetaG3, thetaG2, cutPointInStPositive, tmpCutPointInSw0Positive)
        call machineObjNegative%FGetTheoryCutterPointInSw0(thetaG3, tmpThetaG2Negative, cutPointInStNegative, tmpCutPointInSw0Negative)
        
        ! 计算总距离
        tmpZTotalDist = sqrt(sum((tmpCutPointInSw0Positive(1:3) - tmpCutPointInSw0Negative(1:3))**2))
    end function FGetZDistAtThetaGAndH_TAN

    ! 根据Zdelta求对应一个thetaG3，thetaG2和H的离散点数
    ! 对应 Mathematica FGetDiscretCountAtThetaGAndH - 静态成员函数，不含this参数，已验证
    integer function FGetDiscretCountAtThetaGAndH_TAN(thetaG3, thetaG2, cutPointInStPositive, cutPointInStNegative, &
                                                     machineObjPositive, machineObjNegative, zElemDist) result(tmpZCount)
        implicit none
        real, intent(in) :: thetaG3, thetaG2, zElemDist
        real, intent(in) :: cutPointInStPositive(4), cutPointInStNegative(4)
        type(MachineWormModify_TAN), intent(in) :: machineObjPositive, machineObjNegative
        
        real :: tmpZTotalDist
        
        ! 计算总距离
        tmpZTotalDist = FGetZDistAtThetaGAndH_TAN(thetaG3, thetaG2, cutPointInStPositive, cutPointInStNegative, &
                                                  machineObjPositive, machineObjNegative)
        
        ! 计算离散点数
        tmpZCount = int(tmpZTotalDist / zElemDist)  ! Floor功能
        if (tmpZCount == 0) then
            ! 可以在这里添加警告逻辑
        end if
        tmpZCount = tmpZCount + 1
    end function FGetDiscretCountAtThetaGAndH_TAN

    ! 获取离散轨迹点
    ! 对应 Mathematica FGetDistPointAtThetaGAndH - 静态成员函数，不含this参数，已验证
    subroutine FGetDistPointAtThetaGAndH_TAN(thetaG3, thetaG2, cutPointInStPositiveP, cutPointInStPositiveN, &
                                           machineObjPositive, machineObjNegative, zCount, outCutPointInSw0List)
        use vector_array_module
        implicit none
        real, intent(in) :: thetaG3, thetaG2
        real, intent(in) :: cutPointInStPositiveP(4), cutPointInStPositiveN(4)
        type(MachineWormModify_TAN), intent(in) :: machineObjPositive, machineObjNegative
        integer, intent(in) :: zCount
        real:: outCutPointInSw0List(:,:)
        real :: tmpThetaG2Negative
        real, allocatable :: tmpPoint(:),tmpIncrPoint(:),tmpCutPointInSw0Positive(:), tmpCutPointInSw0Negative(:)
        integer :: i
        allocate(tmpIncrPoint(4))
        allocate(tmpPoint(4))
        allocate(tmpCutPointInSw0Positive(4))
        allocate(tmpCutPointInSw0Negative(4))
        ! 计算负面的thetaG2
        tmpThetaG2Negative = thetaG2 + machineObjNegative%ThetaG2AddAngle - machineObjPositive%ThetaG2AddAngle        
        ! 计算起始和终止点 - 使用对应的机床对象调用
        call machineObjPositive%FGetTheoryCutterPointInSw0(thetaG3, thetaG2, cutPointInStPositiveP, tmpCutPointInSw0Positive)
        call machineObjNegative%FGetTheoryCutterPointInSw0(thetaG3, tmpThetaG2Negative, cutPointInStPositiveN, tmpCutPointInSw0Negative)        
        ! 计算增量
        if (zCount > 1) then
            tmpIncrPoint = (tmpCutPointInSw0Negative - tmpCutPointInSw0Positive) / real(zCount - 1)
        else
            tmpIncrPoint = 0d0
        end if        
        ! 生成离散点列表
        do i = 1, zCount
            !可以考虑添加可行域检查函数
            outCutPointInSw0List(:,i) = tmpCutPointInSw0Positive + tmpIncrPoint * real(i - 1)
        end do
        deallocate(tmpCutPointInSw0Positive)
        deallocate(tmpCutPointInSw0Negative)
        deallocate(tmpIncrPoint)
        deallocate(tmpPoint)
    end subroutine FGetDistPointAtThetaGAndH_TAN

    !! 获取ThetaG2范围表
    !! FGetThetaG2RangeTable - 对应修正后的 Mathematica FGetThetaG2RangeTable,已验证
    !! 静态模块函数，不需要this参数  
    subroutine FGetThetaG2RangeTable_TAN(InTheoryH, InThetaG3, InMachineObjPositive, InMachineObjNegative, outThetaG2Table)
        implicit none
        real, intent(in) :: InTheoryH, InThetaG3
        type(MachineWormModify_TAN), intent(in) :: InMachineObjPositive, InMachineObjNegative
        real, intent(out) :: outThetaG2Table(2,2)  ! 输出的ThetaG2表格
    
        ! 局部变量 - 对应Mathematica中的所有变量
        real :: tmpWormEdgeZ1(2)  ! 蜗杆边缘Z坐标，对应Mathematica中的tmpWormEdgeZ1
        real, allocatable :: tmpThetaG2Table(:,:)  ! 临时ThetaG2表格，对应Mathematica中的tmpThetaG2Table
        real :: tmpToothTipInStPositive(4), tmpToothTipInStNegative(4)  ! 正负面刀尖点
        real :: tmpTheoryThetaG2Table(2,2)  ! 理论ThetaG2表格，对应Mathematica中的tmpTheoryThetaG2Table
        real :: tmpEdgePTInSw01(4,4)  ! 边缘点在Sw0中的坐标，对应Mathematica中的tmpEdgePTInSw01
        real :: tmpTheoryPInSt1(4)  ! 理论点在St1中的坐标，对应Mathematica中的tmpTheoryPInSt1
        integer :: i
        integer, parameter :: edgeCount = 2  ! 假设最多2个边缘点    
        ! 分配临时数组（2行对应正负面，列数根据边缘点数量确定）
        allocate(tmpThetaG2Table(2,2))  ! 假设最多2个边缘点    
        ! 获取正负面的刀尖点，对应Mathematica代码：
        ! tmpToothTipInStPositive=FGetToothTipInStForSingleSideRough[InThetaG3,InTheoryH,InMachineObjPositive]
        ! tmpToothTipInStNegative=FGetToothTipInStForSingleSideRough[InThetaG3,InTheoryH,InMachineObjNegative]
        call InMachineObjPositive%FGetToothTipInStForSingleSideRough(InThetaG3, InTheoryH, tmpToothTipInStPositive)
        call InMachineObjNegative%FGetToothTipInStForSingleSideRough(InThetaG3, InTheoryH, tmpToothTipInStNegative)    
        ! 获取理论ThetaG2表格，对应Mathematica代码：
        ! tmpTheoryThetaG2Table=FGetThetaG2TheoryRange[InThetaG3,InMachineObjPositive,InMachineObjNegative]
        call FGetThetaG2TheoryRange_TAN(InThetaG3, InMachineObjPositive, InMachineObjNegative, tmpTheoryThetaG2Table)    
        ! 判断是否计算蜗杆切削边缘，对应Mathematica代码：
        ! If[Abs[InThetaG3]>0.0001, 
        !   {tmpEdgePTInSw01,tmpTheoryPInSt1}=FGetZMeshEndInSw0ForSingleSideRough[InThetaG3,tmpTheoryThetaG2Table[[1]],InTheoryH,InMachineObjPositive];
        !   tmpWormEdgeZ1=FGetWormCutEdge[tmpEdgePTInSw01,InMachineObjPositive],
        !   tmpWormEdgeZ1=InMachineObjPositive["WormEdgeZ"]
        ! ]
        if (abs(InThetaG3) > 0.0001d0) then
            ! 调用FGetZMeshEndInSw0ForSingleSideRough获取边缘点和理论点
            call InMachineObjPositive%FGetZMeshEndInSw0ForSingleSideRough( &
                InThetaG3, tmpTheoryThetaG2Table(:,1), InTheoryH, tmpEdgePTInSw01, tmpTheoryPInSt1)
            ! 然后调用FGetWormCutEdge获取蜗杆边缘Z坐标
            call InMachineObjPositive%FGetWormCutEdge(tmpEdgePTInSw01, tmpWormEdgeZ1)
        else
            ! 直接使用机床对象的蜗杆边缘Z坐标
            tmpWormEdgeZ1 = InMachineObjPositive%EdgeZ
        end if    
        ! 对应ZEdgeTheTaG2点 - 计算ThetaG2表格，对应Mathematica代码：
        ! tmpThetaG2Table[[1]]=Table[FGetTheta2ByZw0TPVector[InThetaG3,tmpToothTipInStPositive,tmpWormEdgeZ1[[i]],InMachineObjPositive["ParRollModify"]],{i,Length[tmpWormEdgeZ1]}]
        ! tmpThetaG2Table[[2]]=Table[FGetTheta2ByZw0TPVector[InThetaG3,tmpToothTipInStNegative,tmpWormEdgeZ1[[i]],InMachineObjNegative["ParRollModify"]],{i,Length[tmpWormEdgeZ1]}]
        do i = 1, edgeCount
            ! 第1行：正面的ThetaG2值
            tmpThetaG2Table(i,1) = FGetThetaG2ByZw0ThoeryPointWithA_Tan( &
                InThetaG3, tmpToothTipInStPositive, tmpWormEdgeZ1(i), InMachineObjPositive%GearPair%Worm)
            ! 第2行：负面的ThetaG2值  
            tmpThetaG2Table(i,2) = FGetThetaG2ByZw0ThoeryPointWithA_Tan( &
                InThetaG3, tmpToothTipInStNegative, tmpWormEdgeZ1(i), InMachineObjNegative%GearPair%Worm)
        end do    
        ! 综合两边的ThetaG2范围确定最后的ThetaG2列表，对应Mathematica代码：
        ! tmpThetaG2Table=FGetTwoSideThetaG2RangeTable[InMachineObjPositive["ThetaG2AddAngle"]-InMachineObjNegative["ThetaG2AddAngle"],tmpThetaG2Table[[1]],tmpThetaG2Table[[2]]]
        call FGetTwoSideThetaG2RangeTable_TAN( &
            InMachineObjPositive%ThetaG2AddAngle - InMachineObjNegative%ThetaG2AddAngle, &  ! 厚度角
            [minval(tmpThetaG2Table(:,1)), maxval(tmpThetaG2Table(:,1))], &  ! 正面范围
            [minval(tmpThetaG2Table(:,2)), maxval(tmpThetaG2Table(:,2))], &  ! 负面范围
            outThetaG2Table)  ! 输出结果    
        ! 释放临时数组
        deallocate(tmpThetaG2Table)
    
    end subroutine FGetThetaG2RangeTable_TAN
    
    
    !! FGetMachineCoorByThetaG2RangeAndH - 对应 Mathematica FGetMachineCoorByThetaG2RangeAndH,已验证
    !! 对应一个H和thetaG3的所有加工点机器坐标
    !! 静态模块函数，不需要this参数
    !!添加起刀点
    subroutine FGetMachineCoorByThetaG2RangeAndH_TAN(InTheoryH, InThetaG3, InRotA, InMachineObjPositive, InMachineObjNegative, &
                                                      InZElemDist, ResultMachineCoorList,InOptHIndex)
        use TAN_BasicFunction, only: BuildArithmeticList_Tan
        implicit none
        real, intent(in) :: InTheoryH, InThetaG3, InRotA, InZElemDist
        type(MachineWormModify_TAN), intent(in) :: InMachineObjPositive, InMachineObjNegative
        type(vector_array_real) :: ResultMachineCoorList ! 输出机床坐标列表 (5, N)          
        integer, optional, intent(in) :: InOptHIndex  ! 可选的H索引，用于说明是第几条高度方向线
        ! 局部变量 - 所有临时数组改为allocatable - 对应Mathematica中的所有变量
        real, allocatable :: tmpWormEdgeZ1(:)  ! 蜗杆边缘Z坐标 - 改为allocatable
        real, allocatable :: tmpThetaG2Table(:,:)  ! ThetaG2表格 - 保持allocatable
        integer :: tmpZCount, tmpZCount1  ! Z向计数
        real, allocatable :: tmpThetaG2CountList(:)  ! ThetaG2计数列表，取3点评估 - 改为allocatable
        real, allocatable :: tmpThetaG2List(:)  ! ThetaG2插补列表 - 保持allocatable
        integer :: tmpThetaG2Count  ! ThetaG2插补点数
        real, allocatable :: tmpToothTipInStPositive(:), tmpToothTipInStNegative(:)  ! 正负面刀尖点 - 改为allocatable
        real, allocatable :: tmpRollerTipInSw0CoorTable(:,:,:)  !轮顶部坐标表格 - 保持allocatable,在蜗杆坐标系中，还未转换到机床坐标系，后续可以考虑优化重复刀轨
        type(vector_array_real),allocatable :: tmpMachineCoorTable(:)  ! 机床坐标表格 - 保持allocatable
        real, allocatable :: tmpThetaG2TableLocal(:,:)  ! 局部ThetaG2表格 - 新增allocatable
        real, allocatable :: tmpPointInSw0List(:)  ! 临时Sw0点列表 - 新增allocatable
        real, allocatable :: tmpPointMachineCoor(:)  ! Sw0点坐标转换为机床坐标的临时存储量
        real,allocatable::tmpPoint(:)        
        real::TmpStartHOffset
        integer :: i, j    
        ! 分配基本数组
        allocate(tmpToothTipInStPositive(4))
        allocate(tmpToothTipInStNegative(4))
        allocate(tmpThetaG2TableLocal(2,2))
        allocate(tmpWormEdgeZ1(2))  ! 通常有2个边缘点
        allocate(tmpThetaG2CountList(3))  ! 3点评估
        allocate(tmpPointInSw0List(4))  ! 临时点列表    
        allocate(tmpPointMachineCoor(5))  ! 临时机床坐标存储量
        allocate(tmpPoint(5))
        ! 刀尖点位 - 对应Mathematica代码：
        ! tmpToothTipInStPositive=FGetToothTipInStForSingleSideRough[InThetaG3,InTheoryH,InMachineObjPositive]
        ! tmpToothTipInStNegative=FGetToothTipInStForSingleSideRough[InThetaG3,InTheoryH,InMachineObjNegative]
        call InMachineObjPositive%FGetToothTipInStForSingleSideRough(InThetaG3, InTheoryH, tmpToothTipInStPositive)
        !测试代码
        write(6,*) tmpToothTipInStPositive
        call InMachineObjNegative%FGetToothTipInStForSingleSideRough(InThetaG3, InTheoryH, tmpToothTipInStNegative)    
        ! 求实际所需的ThetaG2 - 对应Mathematica代码：
        ! tmpThetaG2Table=FGetThetaG2RangeTable[InTheoryH,InThetaG3,InMachineObjPositive,InMachineObjNegative]
        call FGetThetaG2RangeTable_TAN(InTheoryH, InThetaG3, InMachineObjPositive, InMachineObjNegative, tmpThetaG2TableLocal)    
        ! 添加余量 - 对应Mathematica代码：
        ! tmpToothTipInStPositive[[3]]=tmpToothTipInStPositive[[3]]-InMachineObjPositive["SideTolerance"]
        ! tmpToothTipInStNegative[[3]]=tmpToothTipInStNegative[[3]]+InMachineObjNegative["SideTolerance"]
        tmpToothTipInStPositive(3) = tmpToothTipInStPositive(3) - InMachineObjPositive%SideTolerance
        tmpToothTipInStNegative(3) = tmpToothTipInStNegative(3) + InMachineObjNegative%SideTolerance    
        ! 取3点评估需要的Z向分割数量 - 对应Mathematica代码：
        ! tmpThetaG2CountList={tmpThetaG2Table[[1,1]],(tmpThetaG2Table[[1,1]]+tmpThetaG2Table[[1,2]])/2,tmpThetaG2Table[[1,2]]}
        ! 注意：Mathematica行主序tmpThetaG2Table[[1,1]]对应Fortran列主序tmpThetaG2TableLocal(1,1)
        ! Mathematica行主序tmpThetaG2Table[[1,2]]对应Fortran列主序tmpThetaG2TableLocal(2,1)
        tmpThetaG2CountList(1) = tmpThetaG2TableLocal(1,1)  ! 第1行第1列
        tmpThetaG2CountList(2) = (tmpThetaG2TableLocal(1,1) + tmpThetaG2TableLocal(2,1)) / 2.0d0  ! 修正：使用(2,1)而不是(1,2)
        tmpThetaG2CountList(3) = tmpThetaG2TableLocal(2,1)  ! 第1行第2列 -> Fortran第2行第1列    
        ! 计算Z向分割数量 - 对应Mathematica代码：
        ! tmpZCount=0;
        ! Do[tmpZCount1=FGetDiscretCountAtThetaGAndH[InThetaG3,tmpThetaG2CountList[[i]],tmpToothTipInStPositive,tmpToothTipInStNegative,InMachineObjPositive,InMachineObjNegative,InZElemDist];
        !    If[tmpZCount1>tmpZCount,tmpZCount=tmpZCount1], {i,Length[tmpThetaG2CountList]}]
        tmpZCount = 0
        do i = 1, 3
            tmpZCount1 = FGetDiscretCountAtThetaGAndH_TAN(InThetaG3, tmpThetaG2CountList(i), tmpToothTipInStPositive, tmpToothTipInStNegative, InMachineObjPositive, InMachineObjNegative, InZElemDist)
            if (tmpZCount1 > tmpZCount) then
                tmpZCount = tmpZCount1
            end if
        end do    
        ! Z向循环次数是偶数次 - 对应Mathematica代码：
        ! tmpZCount=Floor[(tmpZCount+1)/2]*2
        tmpZCount = ((tmpZCount + 1) / 2) * 2    
        ! 求插补的ThetaG2列表 - 对应Mathematica代码：
        ! tmpThetaG2Count=Ceiling[(tmpThetaG2Table[[1,2]]-tmpThetaG2Table[[1,1]])/InMachineObjPositive["ThetaG2Interp"]]+1
        ! tmpThetaG2List=GenValueList[tmpThetaG2Table[[1,1]],tmpThetaG2Table[[1,2]],tmpThetaG2Count]
        ! 修正：Mathematica tmpThetaG2Table[[1,1]]和tmpThetaG2Table[[1,2]]对应Fortran tmpThetaG2TableLocal(1,1)和tmpThetaG2TableLocal(2,1)
        tmpThetaG2Count = ceiling((tmpThetaG2TableLocal(2,1) - tmpThetaG2TableLocal(1,1)) / InMachineObjPositive%ThetaG2Interp) + 1
        allocate(tmpThetaG2List(tmpThetaG2Count))    
        ! 生成等差数列 - 使用BuildArithmeticList_Tan替代GenValueList
        call BuildArithmeticList_Tan(tmpThetaG2TableLocal(1,1), tmpThetaG2TableLocal(2,1), tmpThetaG2List)    
        ! 处理负向面对应点，考虑滚轮顶部厚度进行补偿 - 对应Mathematica代码：
        ! tmpToothTipInStNegative[[3]]=tmpToothTipInStNegative[[3]]+InMachineObjPositive["RollerObj"]["Sa"]
        tmpToothTipInStNegative(3) = tmpToothTipInStNegative(3) + InMachineObjPositive%RollerActive%Sa    
        ! 生成Sw0中的离散滚轮正向面顶部坐标列表 - 对应Mathematica代码：
        ! tmpRollerTipInSw0CoorTable=Table[FGetDistPointAtThetaGAndH[InThetaG3,tmpThetaG2List[[i]],tmpToothTipInStPositive,tmpToothTipInStNegative,InMachineObjPositive,InMachineObjNegative,tmpZCount],{i,tmpThetaG2Count}]
        allocate(tmpRollerTipInSw0CoorTable(4,tmpZCount,tmpThetaG2Count))
        do i = 1, tmpThetaG2Count
            call FGetDistPointAtThetaGAndH_TAN(InThetaG3, tmpThetaG2List(i), tmpToothTipInStPositive, tmpToothTipInStNegative, InMachineObjPositive, InMachineObjNegative, tmpZCount, tmpRollerTipInSw0CoorTable(:,:,i))
        end do    
        ! 将理论坐标点转换为机器坐标 - 对应Mathematica代码：
        ! tmpMachineCoorTable=Table[,{i,tmpZCount},{j,tmpThetaG2Count}]
        ! Do[tmpMachineCoorTable[[i,j]]=FGetMachineCoorByPointAtSw0WithRotA[InThetaG3,tmpThetaG2List[[j]],InRotA,tmpRollerTipInSw0CoorTable[[j,i]],InMachineObjPositive], {i,tmpZCount},{j,tmpThetaG2Count}]
        allocate(tmpMachineCoorTable(tmpZCount+1))!额外添加的一行为存储起刀点
        !额外添加代码，添加起刀点
        !求取偏置H时起始点的偏量坐标，当为第一刀时，应为安全距离，目前设置为2毫米
        if (present(InOptHIndex)) then
            if (InOptHIndex==1) then
                tmpToothTipInStPositive(1)=tmpToothTipInStPositive(1)+InMachineObjPositive%hMax-InTheoryH+InMachineObjPositive%CutStartHeight
            else
                tmpToothTipInStPositive(1)=tmpToothTipInStPositive(1)+InMachineObjPositive%DepthFeedRough
            end if            
        else
            tmpToothTipInStPositive(1)=tmpToothTipInStPositive(1)+InMachineObjPositive%DepthFeedRough
        end if
        call FGetTheoryCutterPointInSw0_TAN(InMachineObjPositive,InThetaG3,tmpThetaG2List(1),tmpToothTipInStPositive,tmpPoint)
        call InMachineObjPositive%FGetMachineCoorByPointAtSw0WithRotA(InThetaG3, tmpThetaG2List(1), InRotA, tmpPoint, tmpPointMachineCoor)
        call tmpMachineCoorTable(1)%init(5,1)
        call tmpMachineCoorTable(1)%push_back(tmpPointMachineCoor)
        !call FGetDistPointAtThetaGAndH_TAN(InThetaG3, tmpThetaG2List(1), tmpToothTipInStPositive, tmpToothTipInStNegative, InMachineObjPositive, InMachineObjNegative, tmpZCount, tmpRollerTipInSw0CoorTable(:,:,i))
        do i = 1, tmpZCount
            call tmpMachineCoorTable(i+1)%init(5,tmpThetaG2Count)            
            do j = 1, tmpThetaG2Count
                ! 在这里插入可行域检察函数？,在可行域内才进行转换
                call InMachineObjPositive%FGetMachineCoorByPointAtSw0WithRotA(InThetaG3, tmpThetaG2List(j), InRotA, tmpRollerTipInSw0CoorTable(:,i,j), tmpPointMachineCoor)
                call tmpMachineCoorTable(i+1)%push_back(tmpPointMachineCoor)
            end do
        end do        
        ! 将轨迹线转换为往复运动 - 对应Mathematica代码：
        !! 扁平化数组并转换为往复运动模式
        call ResultMachineCoorList%init(5, tmpThetaG2Count * tmpZCount + 1)
        call FConvertOneWayPointToDoubleWayList_TAN(tmpMachineCoorTable, ResultMachineCoorList,2)
        !call ResultMachineCoorList%push_back(tmpMachineCoorTable(1)%data(:,1))
        !call ResultMachineCoorList%shrink_to_fit()    
        ! 释放临时数组
        deallocate(tmpToothTipInStPositive)
        deallocate(tmpToothTipInStNegative)
        deallocate(tmpThetaG2TableLocal)
        deallocate(tmpWormEdgeZ1)
        deallocate(tmpThetaG2CountList)
        deallocate(tmpThetaG2List)
        deallocate(tmpRollerTipInSw0CoorTable)
        deallocate(tmpMachineCoorTable)
        deallocate(tmpPointInSw0List)
        deallocate(tmpPointMachineCoor)
        deallocate(tmpPoint)    
    end subroutine FGetMachineCoorByThetaG2RangeAndH_TAN
                                           
 
    !! WidthInSw0ByThetaGAndHForRough - 对应 Mathematica WidthInSw0ByThetaGAndHForRough,已验证
    !! 对应一个高度的最小厚度函数
    !! 静态函数，不需要this参数
    real function WidthInSw0ByThetaGAndHForRough_TAN(InTheoryH, InThetaG3, InThetaG2Range, InMachineObjPositive, InMachineObjNegative) result(tmpZWidth)
        implicit none
        real, intent(in) :: InTheoryH, InThetaG3
        real, intent(in) :: InThetaG2Range(2)  ! 正向面的ThetaG2范围
        type(MachineWormModify_TAN), intent(in) :: InMachineObjPositive, InMachineObjNegative    
        ! 局部变量 - 所有临时数组改为allocatable
        real, allocatable :: tmpToothTipInStPositive(:), tmpToothTipInStNegative(:)
        real, allocatable :: tmpThetaG2CountList(:)  ! 3点评估列表 - 改为allocatable
        real :: tmpZWidth1
        integer :: i    
        ! 分配临时数组
        allocate(tmpToothTipInStPositive(4))
        allocate(tmpToothTipInStNegative(4))
        allocate(tmpThetaG2CountList(3))  ! 取3点评估    
        ! 获取刀尖点位 - 对应Mathematica代码：
        ! tmpToothTipInStPositive=FGetToothTipInStForSingleSideRough[InThetaG3,InTheoryH,InMachineObjPositive]
        ! tmpToothTipInStNegative=FGetToothTipInStForSingleSideRough[InThetaG3,InTheoryH,InMachineObjNegative]
        call InMachineObjPositive%FGetToothTipInStForSingleSideRough(InThetaG3, InTheoryH, tmpToothTipInStPositive)
        call InMachineObjNegative%FGetToothTipInStForSingleSideRough(InThetaG3, InTheoryH, tmpToothTipInStNegative)    
        ! 添加余量 - 对应Mathematica代码：
        ! tmpToothTipInStPositive[[3]]=tmpToothTipInStPositive[[3]]-InMachineObjPositive["SideTolerance"]
        ! tmpToothTipInStNegative[[3]]=tmpToothTipInStNegative[[3]]+InMachineObjNegative["SideTolerance"]
        tmpToothTipInStPositive(3) = tmpToothTipInStPositive(3) - InMachineObjPositive%SideTolerance
        tmpToothTipInStNegative(3) = tmpToothTipInStNegative(3) + InMachineObjNegative%SideTolerance    
        ! 取3点评估需要的Z向厚度 - 对应Mathematica代码：
        ! tmpThetaG2CountList={InThetaG2Range[[1]],(InThetaG2Range[[1]]+InThetaG2Range[[2]])/2,InThetaG2Range[[2]]}
        tmpThetaG2CountList(1) = InThetaG2Range(1)
        tmpThetaG2CountList(2) = (InThetaG2Range(1) + InThetaG2Range(2)) / 2.0d0
        tmpThetaG2CountList(3) = InThetaG2Range(2)    
        ! 初始化为一个很大的值 - 对应Mathematica代码：
        ! tmpZWidth=1000000.0
        tmpZWidth = 1000000.0d0    
        ! 遍历3点，找到最小宽度 - 对应Mathematica代码：
        ! Do[tmpZWidth1=FGetZDistAtThetaGAndH[InThetaG3,tmpThetaG2CountList[[i]],tmpToothTipInStPositive,tmpToothTipInStNegative,InMachineObjPositive,InMachineObjNegative];
        !    If[tmpZWidth1<tmpZWidth,tmpZWidth=tmpZWidth1], {i,Length[tmpThetaG2CountList]}]
        do i = 1, 3
            tmpZWidth1 = FGetZDistAtThetaGAndH_TAN(InThetaG3, tmpThetaG2CountList(i),  tmpToothTipInStPositive, tmpToothTipInStNegative,  InMachineObjPositive, InMachineObjNegative)
            if (tmpZWidth1 < tmpZWidth) then
                tmpZWidth = tmpZWidth1
            end if
        end do    
        ! 释放临时数组
        deallocate(tmpToothTipInStPositive)
        deallocate(tmpToothTipInStNegative)
        deallocate(tmpThetaG2CountList)    
    end function WidthInSw0ByThetaGAndHForRough_TAN
    !求解一个宽度对应高度的辅助函数
    real function AuxiliaryFGetHightByWidthForRough_Tan(InVar,InFuncObjPrtList) result(ans)
        implicit none
        real::InVar(:)!InTheoryH
        type(c_ptr),optional::InFuncObjPrtList(:)
        real, pointer:: InThetaG3     ! ThetaG3 参数  
        real, pointer :: InThetaG2Range(:),InWidth
        type(MachineWormModify_TAN),pointer:: InMachineObjPositive ! 正面机床对象
        type(MachineWormModify_TAN),pointer :: InMachineObjNegative ! 负面机床对象
        call c_f_pointer(InFuncObjPrtList(1), InThetaG3)
        call c_f_pointer(InFuncObjPrtList(2), InThetaG2Range,[2])
        call c_f_pointer(InFuncObjPrtList(3), InMachineObjPositive)
        call c_f_pointer(InFuncObjPrtList(4), InMachineObjNegative)
        call c_f_pointer(InFuncObjPrtList(5), InWidth)
        ans=WidthInSw0ByThetaGAndHForRough_TAN(InVar(1),InThetaG3,InThetaG2Range,InMachineObjPositive,InMachineObjNegative)-InWidth
        return
    end function AuxiliaryFGetHightByWidthForRough_Tan
    !根据加工宽度求解高度函数，已验证
    real function FGetHightByWidthForRough_Tan(InWidth, InThetaG3, InThetaG2Range, InMachineObjPositive, InMachineObjNegative,InOptInitialH) result(OutTheoryH)
    use TAN_NumericSolveEqu, only: FindScalarEquRootByIteration_Tan
        implicit none
        real, intent(in), target :: InWidth, InThetaG3
        real, intent(in), target :: InThetaG2Range(2)
        type(MachineWormModify_TAN), intent(in) ,target:: InMachineObjPositive, InMachineObjNegative
        real, intent(in), optional :: InOptInitialH
        real,allocatable :: pTmpInitialH(:)
        type(c_ptr),allocatable :: tmpFuncObjPrtList(:)
        ! 设置初始猜测值和步长
        allocate(pTmpInitialH(1))
        allocate(tmpFuncObjPrtList(5))
        if (present(InOptInitialH)) then
            pTmpInitialH(1)=InOptInitialH
        else
            pTmpInitialH(1)=InMachineObjPositive%hMin
        end if
        ! 准备函数指针列表
        tmpFuncObjPrtList(1) = c_loc(InThetaG3)
        tmpFuncObjPrtList(2) = c_loc(InThetaG2Range)
        tmpFuncObjPrtList(3) = c_loc(InMachineObjPositive)
        tmpFuncObjPrtList(4) = c_loc(InMachineObjNegative)    
        tmpFuncObjPrtList(5) = c_loc(InWidth)
        ! 调用求根函数
        call FindScalarEquRootByIteration_Tan(AuxiliaryFGetHightByWidthForRough_Tan, pTmpInitialH, tmpFuncObjPrtList)
        OutTheoryH=pTmpInitialH(1)
        deallocate(pTmpInitialH)
        deallocate(tmpFuncObjPrtList)
        return
    end function FGetHightByWidthForRough_Tan
    !! FGenMachineCoorByThetaG3ForRough - 对应 Mathematica FGenMachineCoorByThetaG3ForRough,已验证
    !! 生成对应1个theta3所有高度的机器轨迹列表
    !! 静态模块函数，不需要this参数
    subroutine FGenMachineCoorByThetaG3ForRough_TAN(InThetaG3, InMachineObjPositive, InMachineObjNegative,ResultMachineCoorList)
        use TAN_BasicFunction, only: BuildArithmeticList_Tan
        implicit none
        real, intent(in) :: InThetaG3
        type(MachineWormModify_TAN) :: InMachineObjPositive, InMachineObjNegative
        type(vector_array_real), intent(out) :: ResultMachineCoorList  ! 输出机床坐标列表 (5, totalSize)    
        ! 局部变量 - 所有临时数组改为allocatable
        real :: tmpTheoryHMax, tmpTheoryHMin, TmpCutHMin
        integer :: tmpHCount
        real, allocatable :: tmpHList(:)  ! H的离散值列表 - allocatable
        real, allocatable :: tmpThetaG2TheoryRange(:,:)  ! 理论ThetaG2范围 - allocatable
        real, allocatable :: tmpTheoryTangentInSw(:)  ! 理论切线在Sw中 - allocatable
        real, allocatable :: tmpTransformMatrix(:,:)  ! 变换矩阵 - allocatable
        real, allocatable :: tmpStorageMatrix(:,:)
        real :: tmpRotA, tmpWidth
        !real, allocatable :: tmpSingleMachineCoorList(:,:)  ! 单个H值的机床坐标列表 - allocatable
        type(vector_array_real), allocatable :: tmpMachineCoorTable(:)  ! 机床坐标表格 - allocatable (tmpHCount)
        integer :: i, j, k, tmpListSize, maxListSize, totalPoints, currentIndex    
        ! 分配基本数组
        allocate(tmpThetaG2TheoryRange(2,2))
        allocate(tmpTheoryTangentInSw(4))
        allocate(tmpTransformMatrix(4,4))    
        ! 先确定切削深度 - 对应Mathematica代码：
        ! tmpTheoryHMin=hMin/.InMachineObjPositive["ParRollModify"]
        ! tmpTheoryHMax=hMax/.InMachineObjPositive["ParRollModify"]
        ! tmpTheoryHMin=InMachineObjPositive["hMin"]-InMachineObjPositive["RollerHg"]
        tmpTheoryHMin = InMachineObjPositive%hMin
        tmpTheoryHMax = InMachineObjPositive%hMax
        tmpTheoryHMin = InMachineObjPositive%hMin - InMachineObjPositive%RollerFine%Hg   
        ! 演算是否要调整tmpTheoryHMin - 对应Mathematica代码：
        ! tmpThetaG2TheoryRange=FGetThetaG2RangeTable[tmpTheoryHMin,InThetaG3,InMachineObjPositive,InMachineObjNegative]
        call FGetThetaG2RangeTable_TAN(tmpTheoryHMin, InThetaG3, InMachineObjPositive, InMachineObjNegative, tmpThetaG2TheoryRange)    
        ! 对应滚轮齿顶宽度的切削深度 - 对应Mathematica代码：
        ! tmpWidth=WidthInSw0ByThetaGAndHForRough[tmpTheoryHMin,InThetaG3,tmpThetaG2TheoryRange[[1]],InMachineObjPositive,InMachineObjNegative]
        ! 注意：Mathematica行主序tmpThetaG2TheoryRange[[1]]对应Fortran列主序tmpThetaG2TheoryRange(:,1)
        tmpWidth = WidthInSw0ByThetaGAndHForRough_TAN(tmpTheoryHMin, InThetaG3, tmpThetaG2TheoryRange(:,1), InMachineObjPositive, InMachineObjNegative)    
        ! If[tmpWidth<InMachineObjPositive["RollerObj"]["Sa"], ...]
        if (tmpWidth < InMachineObjPositive%RollerActive%Sa) then
            ! 需要调整tmpTheoryHMin,因为滚轮齿顶宽大于了切削宽度
            tmpTheoryHMin=FGetHightByWidthForRough_Tan(InMachineObjPositive%RollerActive%Sa, InThetaG3, tmpThetaG2TheoryRange(:,1), InMachineObjPositive, InMachineObjNegative)
        end if    
        
        InMachineObjPositive%CutRealDepth=tmpTheoryHMax-tmpTheoryHMin
        InMachineObjNegative%CutRealDepth=tmpTheoryHMax-tmpTheoryHMin
        
        ! 求转角 - 对应Mathematica代码：
        ! tmpTheoryTangentInSw=mw0StAFix[InThetaG3,0].(InMachineObjPositive["RollerCutterPT"][[2]])
        ! tmpRotA=FGetRotAByVectorModify[tmpTheoryTangentInSw,InMachineObjPositive["RollerCutterPT"][[2]]]
        call InMachineObjPositive%mw0StAFix(InThetaG3, 0.0d0, tmpTransformMatrix)
        tmpTheoryTangentInSw = matmul(tmpTransformMatrix, InMachineObjPositive%RollerActive%CutterPT(:,2))
        tmpRotA = InMachineObjPositive%FGetRotAByVectorModify(tmpTheoryTangentInSw, InMachineObjPositive%RollerActive%CutterPT(:,2))    
        ! 生成H的离散值列表，偶数值 - 对应Mathematica代码：
        ! tmpHCount=Ceiling[(tmpTheoryHMax-tmpTheoryHMin)/InMachineObjPositive["DepthFeed"]]
        ! tmpHCount=Floor[(tmpHCount+1)/2]*2
        ! tmpHList=GenValueList[tmpTheoryHMax,tmpTheoryHMin,tmpHCount]
        tmpHCount = ceiling((tmpTheoryHMax - tmpTheoryHMin) / InMachineObjPositive%DepthFeedRough)
        !tmpHCount = ((tmpHCount + 1) / 2) * 2  ! 确保偶数
        allocate(tmpHList(tmpHCount))        
        ! 使用BuildArithmeticList_Tan生成等差数列（注意：从大到小）
        call BuildArithmeticList_Tan(tmpTheoryHMax, tmpTheoryHMin, tmpHList)
        InMachineObjPositive%DepthFeedRough = abs(tmpHList(2)-tmpHList(1)) ! 更新实际切削深度
        ! 生成机床坐标表格 - 对应Mathematica代码：
        ! tmpMachineCoorTable=Table[FGetMachineCoorByThetaG2RangeAndH[tmpHList[[i]],InThetaG3,tmpRotA,InMachineObjPositive,InMachineObjNegative,InMachineObjPositive["ZInterpDist"]],{i,Length[tmpHList]}]
        allocate(tmpMachineCoorTable(tmpHCount))
        ! 分配每个H值的机床坐标列表
        do i = 1, tmpHCount
            call FGetMachineCoorByThetaG2RangeAndH_TAN(tmpHList(i),InThetaG3,tmpRotA,InMachineObjPositive,InMachineObjNegative,InMachineObjPositive%ZInterpDist,tmpMachineCoorTable(i),i)
        end do
        !添加起刀点和退刀路径
        allocate(tmpStorageMatrix(5,6))
        !!起刀路径，一会应该反向回退
        !!起刀点坐标,默认在退刀安全点位置，先沿轴线方向移动  
        !生成起刀路径
        call GenMachineCoorListFromRetractToCut_TAN(InMachineObjPositive%MachineModifyObj, tmpMachineCoorTable(1)%data(1:5,1), tmpStorageMatrix(1:5,1:4))
        !加上起刀点和退刀点，压平 
        call ResultMachineCoorList%init(5, tmpMachineCoorTable(size(tmpMachineCoorTable))%size*size(tmpMachineCoorTable) + 11)
        !压入起刀部分
        do i=1,4
            call ResultMachineCoorList%push_back(tmpStorageMatrix(:,i))
        end do
        !添加夹紧标识符号
        call ResultMachineCoorList%push_back(tmpStorageMatrix(:,4))
        ResultMachineCoorList%data(1:3,ResultMachineCoorList%size)=[AAxisClampSign,AAxisClampSign,AAxisClampSign]  ! 夹紧标识符号
        !压入加工路径部分
        do i = 1, tmpHCount
            do j=1, tmpMachineCoorTable(i)%size
                call ResultMachineCoorList%push_back(tmpMachineCoorTable(i)%data(:,j))
            end do
        end do
        !退刀部分
        !!退刀路径
        !!对应最后一个点的坐标变换矩阵
        !call InMachineObjPositive%MachineModifyObj%mmwSmrByMachineCoor(tmpRotA,0.0d0, ResultMachineCoorList%data(2,ResultMachineCoorList%size),ResultMachineCoorList%data(3,ResultMachineCoorList%size), tmpTransformMatrix)
        !!write(6,*) [ResultMachineCoorList%data(1,ResultMachineCoorList%size),0.0d0,ResultMachineCoorList%data(3,ResultMachineCoorList%size)]
        !!write(6,*) [tmpMachineCoorTable(tmpHCount)%data(1,tmpMachineCoorTable(tmpHCount)%size),0.0d0,ResultMachineCoorList%data(3,ResultMachineCoorList%size)]
        !!滚轮坐标系原点对应的蜗杆坐标系矢量
        !tmpStorageMatrix(1:4,5) = matmul(tmpTransformMatrix, [0d0,0d0,0d0,1d0])!蜗杆回退径向在绝对坐标系中矢量
        !!滚轮坐标系X轴负向InMachineObjPositive%CutRealDepth + InMachineObjPositive%CutStartHeight的坐标点重新与蜗杆矢量匹配，即可回退
        !call InMachineObjPositive%MachineModifyObj%FGetMachineCoorExternal( tmpStorageMatrix(1,5), tmpStorageMatrix(3,5), &      ! wx, wz
        !        -(InMachineObjPositive%CutRealDepth + InMachineObjPositive%CutStartHeight), 0.0, &                                        ! rx, rz (滚轮坐标从CutterPT获取)
        !        tmpRotA, tmpStorageMatrix(1:4,6)) 
        !!退到确保转轴角度不变
        !tmpStorageMatrix(4:5,6)=ResultMachineCoorList%data(4:5,ResultMachineCoorList%size)  
        !!确保退刀到位后蜗杆才开始转动
        !tmpStorageMatrix(5,4)=tmpStorageMatrix(5,6)
        !!write(6,*) tmpStorageMatrix(:,6)
        !退刀点
        
        call GenReturnPointAfterCut_TAN(InMachineObjPositive%MachineModifyObj, ResultMachineCoorList%get(-1), TmpRotA, InMachineObjPositive%CutRealDepth, InMachineObjPositive%CutStartHeight, tmpStorageMatrix(1:5,5))        
        !压入放松标识符
        call ResultMachineCoorList%push_back(tmpStorageMatrix(1:5,5)) 
        ResultMachineCoorList%data(1:3,ResultMachineCoorList%size)=[AAxisRelaxSign,AAxisRelaxSign,AAxisRelaxSign]  ! 放松标识符号
        !压入退刀部分        
        call ResultMachineCoorList%push_back(tmpStorageMatrix(1:5,5))        
        do i = 1,4
            call ResultMachineCoorList%push_back(tmpStorageMatrix(:,4-i+1))
            !write(6,*) tmpStorageMatrix(:,4-i+1)
        end do
        call ResultMachineCoorList%Shrink_to_fit()
        ! 释放临时数组
        deallocate(tmpThetaG2TheoryRange)
        deallocate(tmpTheoryTangentInSw)
        deallocate(tmpTransformMatrix)
        deallocate(tmpHList)
        deallocate(tmpMachineCoorTable)
        deallocate(tmpStorageMatrix)    
    end subroutine FGenMachineCoorByThetaG3ForRough_TAN
    !生成粗切点
    subroutine GenRoughModifyNCCoor_TAN(InRoughCutCount,InMachineWormModifyP,InMachineWormModifyN,OutNCOutPointList)
    use TAN_BasicFunction, only: BuildArithmeticList_Tan
    implicit none
    integer, intent(in) :: InRoughCutCount
    type(MachineWormModify_TAN), intent(in) :: InMachineWormModifyP,InMachineWormModifyN
    type(vector_array_real), intent(out) :: OutNCOutPointList
    real, allocatable :: tmpThetaG3Range(:)
    real, allocatable :: tmpThetaG3List(:)    
    type(vector_array_real), allocatable :: TmpNCPointStorageTable(:)
    integer:: i,tmpMidIndex,tmpEndIndex
    allocate(tmpThetaG3Range(2))
    call FGetThetaG3RangeForTwoSide_TAN(InMachineWormModifyP,InMachineWormModifyN,tmpThetaG3Range)
    !依次输出NC点
    allocate (tmpThetaG3List(InRoughCutCount))
    !建thetaG3等差列表
    call BuildArithmeticList_Tan(tmpThetaG3Range(1),tmpThetaG3Range(2),tmpThetaG3List)
    tmpMidIndex=(InRoughCutCount+1)/2
    tmpEndIndex=size(tmpThetaG3List,1)
    tmpThetaG3List(tmpMidIndex)=0d0  !确保中间点为0度    
    allocate(TmpNCPointStorageTable(tmpEndIndex))
    call FGenMachineCoorByThetaG3ForRough_TAN(tmpThetaG3List(tmpMidIndex), InMachineWormModifyP, InMachineWormModifyN,TmpNCPointStorageTable(1))   
    do i=1,tmpMidIndex-1
        call FGenMachineCoorByThetaG3ForRough_TAN(tmpThetaG3List(i), InMachineWormModifyP, InMachineWormModifyN,TmpNCPointStorageTable(i+1))
    end do
    do i=tmpMidIndex+1,tmpEndIndex
        call FGenMachineCoorByThetaG3ForRough_TAN(tmpThetaG3List(i), InMachineWormModifyP, InMachineWormModifyN,TmpNCPointStorageTable(i))
    end do
    call FConvertOneWayPointToOneWayList_TAN(TmpNCPointStorageTable, OutNCOutPointList)
    
    deallocate(tmpThetaG3Range)
    deallocate(tmpThetaG3List)
    deallocate(TmpNCPointStorageTable)
    end subroutine GenRoughModifyNCCoor_TAN
    
    !生成粗切NC代码到文件
    subroutine GenWormRoughNCCodeToFile_TAN(InRoughCutCount,InMachineWormModifyP,InMachineWormModifyN,OutFilePath)    
    use TAN_BasicFunction, only: num_to_str
    implicit none
    integer, intent(in) :: InRoughCutCount
    type(MachineWormModify_TAN), intent(in) :: InMachineWormModifyP,InMachineWormModifyN
    character(len=*), intent(in) :: OutFilePath
    type(vector_array_real) :: tmpNCOutPointList
    call GenRoughModifyNCCoor_TAN(3,InMachineWormModifyP,InMachineWormModifyN,tmpNCOutPointList)
    !进给速度
    open(unit=600, file=OutFilePath)
    write(600,*) "G94 F"//num_to_str(InMachineWormModifyP%WormRoughFeedRate) !进给速度
    close(600)
    call ExportNCCode6AxisToFile_TAN(tmpNCOutPointList,[1,1,1,1,1,0],OutFilePath,1)
    return
    end subroutine GenWormRoughNCCodeToFile_TAN
    
    ! 从某点按某A轴角度回退一定距离
    ! 对应 Mathematica FReturnDistanceAsAAngle
    ! InStartPoint: 起始点坐标 (至少3个分量)
    ! InAAngle: A轴角度
    ! InDist: 回退距离
    ! OutEndPoint: 返回的终点坐标 (3个分量)
    subroutine FReturnDistanceAsAAngle_TAN(InStartPoint, InAAngle, InDist, OutEndPoint)
        implicit none
        real, intent(in) :: InStartPoint(:)  ! 起始点坐标
        real, intent(in) :: InAAngle         ! A轴角度
        real, intent(in) :: InDist           ! 回退距离
        real, intent(out) :: OutEndPoint(3)  ! 输出终点坐标    
        
        ! 对应 Mathematica: InStartPoint[[1;;3]]+{0,-Sin[InAAngle],-Cos[InAAngle]}*InDist
        OutEndPoint(1) = InStartPoint(1) + 0.0d0 * InDist
        OutEndPoint(2) = InStartPoint(2) - sin(InAAngle) * InDist
        OutEndPoint(3) = InStartPoint(3) - cos(InAAngle) * InDist    
    end subroutine FReturnDistanceAsAAngle_TAN
    ! 生成从回退点到切削点的机床坐标列表
    ! FGenMachineCoorListFromRetractToCut - 生成从回退位置到切削起始点的轨迹
    ! InMachineModifyObj: 机床修整对象，包含回退坐标信息
    ! InFirstCutPoint: 第一个切削点的机床坐标 [X, Y, Z, A, B]
    ! OutMachineCoorList: 输出的机床坐标列表 (5, 4) - 四个过渡点
    subroutine GenMachineCoorListFromRetractToCut_TAN(InMachineModifyObj, InFirstCutPoint, OutMachineCoorList)
        implicit none
        type(MachineModify_TAN), intent(in) :: InMachineModifyObj
        real, intent(in) :: InFirstCutPoint(5)  ! [X, Y, Z, A, B]
        real, intent(out) :: OutMachineCoorList(5, 4)  ! 4个过渡点        
        ! 第1点：回退点坐标（保持所有轴在回退位置）
        OutMachineCoorList(1:5, 1) = InMachineModifyObj%RetractCoor(1:5)        
        ! 第2点：移动Y轴到切削Y坐标，B轴转到切削角度
        OutMachineCoorList(1:5, 2) = InMachineModifyObj%RetractCoor(1:5)
        OutMachineCoorList(2, 2) = InFirstCutPoint(2)  ! Y轴移动到位
        OutMachineCoorList(5, 2) = InFirstCutPoint(5)  ! B轴转动到位        
        ! 第3点：保持第2点坐标作为基准
        OutMachineCoorList(1:5, 3) = OutMachineCoorList(1:5, 2)        
        ! 判断Z轴关系，决定是先移动Z轴还是先转A轴
        if (InMachineModifyObj%RetractCoor(3) > InFirstCutPoint(3)) then
            ! 回退点Z轴在切削点上方，先移动Z轴再转A轴            
            ! 第3点：Z轴移动到切削起始位置
            OutMachineCoorList(3, 3) = InFirstCutPoint(3)            
            ! 第4点：A轴转动到切削角度
            OutMachineCoorList(1:5, 4) = OutMachineCoorList(1:5, 3)
            OutMachineCoorList(4, 4) = InFirstCutPoint(4)
        else
            ! 回退点Z轴在切削点下方，先转A轴再移动Z轴（避免干涉）            
            ! 第3点：A轴转动到切削角度
            OutMachineCoorList(4, 3) = InFirstCutPoint(4)            
            ! 第4点：Z轴移动到切削起始位置
            OutMachineCoorList(1:5, 4) = OutMachineCoorList(1:5, 3)
            OutMachineCoorList(3, 4) = InFirstCutPoint(3)
        end if        
    end subroutine GenMachineCoorListFromRetractToCut_TAN
    ! 生成加工后的回退点坐标
    ! GenReturnPointAfterCut - 根据最后加工点生成回退路径点
    ! InMachineModifyObj: 机床修整对象
    ! InLastMachineCoor: 最后一个加工点的机床坐标 [X, Y, Z, A, B]
    ! InRotA: A轴旋转角度
    ! InCutRealDepth: 实际切削深度
    ! InCutStartHeight: 起刀高度
    ! OutReturnPoint: 输出的回退点坐标 (5)
    subroutine GenReturnPointAfterCut_TAN(InMachineModifyObj, InLastMachineCoor, InRotA, InCutRealDepth, InCutStartHeightOffset, OutReturnPoint)
        implicit none
        type(MachineModify_TAN), intent(in) :: InMachineModifyObj
        real, intent(in) :: InLastMachineCoor(5)  ! [X, Y, Z, A, B]
        real, intent(in) :: InRotA
        real, intent(in) :: InCutRealDepth
        real, intent(in) :: InCutStartHeightOffset
        real, intent(out) :: OutReturnPoint(5)
    
        real,allocatable:: tmpTransformMatrix(:,:)
        real,allocatable:: tmpWormVector(:)
        real,allocatable :: tmpReturnCoor(:)
        allocate(tmpTransformMatrix(4,4))
        allocate(tmpWormVector(4))
        allocate(tmpReturnCoor(4))
    
        ! 对应最后一个点的坐标变换矩阵
        call InMachineModifyObj%mmwSmrByMachineCoor(InRotA, 0.0d0, InLastMachineCoor(2), InLastMachineCoor(3), tmpTransformMatrix)
    
        ! 滚轮坐标系原点对应的蜗杆坐标系矢量
        tmpWormVector(1:4) = matmul(tmpTransformMatrix, [0d0, 0d0, 0d0, 1d0])
    
        ! 滚轮坐标系X轴负向InCutRealDepth + InCutStartHeight的坐标点重新与蜗杆矢量匹配，即可回退
        call InMachineModifyObj%FGetMachineCoorExternal( &
            tmpWormVector(1), tmpWormVector(3), &  ! wx, wz
            -(InCutRealDepth + InCutStartHeightOffset), 0.0d0, &  ! rx, rz (滚轮坐标)
            InRotA, tmpReturnCoor(1:4))
    
        ! 设置回退点坐标，保持转轴角度不变
        OutReturnPoint(1:3) = tmpReturnCoor(1:3)
        OutReturnPoint(4:5) = InLastMachineCoor(4:5)  ! A轴和B轴保持不变
        deallocate(tmpTransformMatrix)
        deallocate(tmpWormVector)
        deallocate(tmpReturnCoor)
    
    end subroutine GenReturnPointAfterCut_TAN
    
    ! 获取单个thetaG3的精修坐标(单刀修过去),已验证
    ! 对应 Mathematica FGetFineModifyCoorForSingleThetaG3ForOneSide,未验证
    subroutine FGetFineModifyCoorForSingleThetaG3ForOneSide_TAN(this, InThetaG3, ResultCoorList,OutOptRotA)
        use TAN_MachineModify
        use TAN_BasicFunction, only: FGenDataByIncre_Tan
        implicit none
        type(MachineWormModify_TAN), intent(inout),target :: this
        real, intent(in) :: InThetaG3
        type(vector_array_real), intent(out) :: ResultCoorList    
        real, intent(out), optional :: OutOptRotA
        ! 局部变量 - 所有数组改为allocatable
        real, allocatable :: tmpPointInSt(:)
        real, allocatable :: tmpHList(:)
        real, allocatable :: tmpThetaG2List(:)
        real, allocatable :: tmpThetaG2Range(:)
        real, allocatable :: tmpWormEdgeZ1(:)
        real, allocatable :: tmpEdgePTInSw01(:,:)
        real, allocatable :: tmpTheoryPInSt1(:)
        type(vector_array_real), allocatable :: tmpMachineCoorTable(:)
        real, allocatable :: tmpTheoryTangentInSw(:)
        real, allocatable :: tmpTransformMatrix(:,:)
        real, allocatable :: tmpReturnCoor(:)
        real :: tmpRotA
        real :: returnDistance,tmpThetaG2Val
        integer :: i, j, tmpHCount, tmpThetaG2Count
        ! 分配基本数组
        allocate(tmpPointInSt(4))
        allocate(tmpThetaG2Range(2))
        allocate(tmpWormEdgeZ1(2))
        allocate(tmpEdgePTInSw01(4,4))
        allocate(tmpTheoryPInSt1(4))
        allocate(tmpTheoryTangentInSw(4))
        allocate(tmpTransformMatrix(4,4))
        allocate(tmpReturnCoor(5))    
        !把激活滚轮改为精修滚轮
        this%RollerActive=>this%RollerFine
        ! 计算ThetaG2范围 - 对应 tmpThetaG2Range=FGetthetaG2RangeForOneSide[InThetaG3,InMachineObj["hMin"],InMachineObj["hMax"],InMachineObj["SideNotation"]]
        call FGetthetaG2RangeOneSide_TAN(InThetaG3, this, tmpThetaG2Range)    
        ! 生成H列表 - 对应 tmpHList=FGenDataByIncre[InMachineObj["hMax"],InMachineObj["hMin"],InMachineObj["DepthFeed"]]
        call FGenDataByIncre_Tan(this%hMax, this%hMin, this%DepthFeedFine, tmpHList)
        tmpHCount = size(tmpHList)    
        ! 获取边缘点和理论点 - 对应 {tmpEdgePTInSw01,tmpPointInSt}=FGetZMeshEndInSw0ForSingleSideRough[InThetaG3,tmpThetaG2Range,InMachineObj["hMin"],InMachineObj]
        call this%FGetZMeshEndInSw0ForSingleSideRough(InThetaG3, tmpThetaG2Range, this%hMin, tmpEdgePTInSw01, tmpTheoryPInSt1)
    
        ! 计算蜗杆切削边缘 - 对应 tmpWormEdgeZ1=FGetWormCutEdge[tmpEdgePTInSw01,InMachineObj]
        call this%FGetWormCutEdge(tmpEdgePTInSw01, tmpWormEdgeZ1)
    
        ! 计算边缘对应的ThetaG2点 - 对应 tmpThetaG2Range=Table[FGetTheta2ByZw0TPVector[InThetaG3,tmpPointInSt,tmpWormEdgeZ1[[i]],InMachineObj["ParRollModify"]],{i,Length[tmpWormEdgeZ1]}]
        do i = 1, 2
            tmpThetaG2Range(i) = FGetThetaG2ByZw0ThoeryPointWithA_Tan(InThetaG3, tmpTheoryPInSt1, tmpWormEdgeZ1(i), this%GearPair%Worm)
        end do    
        ! 添加余量 - 对应 tmpThetaG2Range={Min[tmpThetaG2Range]-0.05,Max[tmpThetaG2Range]+0.05}
        tmpThetaG2Val = minval(tmpThetaG2Range) - 0.05d0        
        tmpThetaG2Range(2) = maxval(tmpThetaG2Range) + 0.05d0
        tmpThetaG2Range(1) = tmpThetaG2Val    
        ! 生成ThetaG2列表 - 对应 tmpThetaG2List=FGenDataByIncre[tmpThetaG2Range[[1]],tmpThetaG2Range[[2]],InMachineObj["ThetaG2Interp"]]
        call FGenDataByIncre_Tan(tmpThetaG2Range(1), tmpThetaG2Range(2), this%ThetaG2Interp, tmpThetaG2List)
        tmpThetaG2Count = size(tmpThetaG2List)    

        ! 求RotA - 对应 tmpTheoryTangentInSw=mw0StAFix[InThetaG3,0].STheoryRollLineInStDh
        call this%mw0StAFix(InThetaG3, 0.0d0, tmpTransformMatrix)
        call this%STheoryRollLineInStDh(tmpTheoryTangentInSw)
        tmpTheoryTangentInSw = matmul(tmpTransformMatrix, tmpTheoryTangentInSw)    
        ! 计算RotA - 对应 tmpRotA=FGetRotAByVectorModify[tmpTheoryTangentInSw,InMachineObj["RollerCutterPT"][[2]]]
        tmpRotA = this%FGetRotAByVectorModify(tmpTheoryTangentInSw, this%RollerActive%CutterPT(:,2))    
        if (present(OutOptRotA)) then
            OutOptRotA = tmpRotA
        end if
        ! 对应每一个H求机床坐标 - 对应 Do[tmpPointInSt=FGetPointByThoeryLineHightInSt[tmpHList[[i]]]; ResultMachineCoorTable[[i]]=Table[FGetMachineCoorByPointAtStWithRotA[InThetaG3,tmpThetaG2List[[j]],tmpRotA,tmpPointInSt,InMachineObj],{j,Length[tmpThetaG2List]}]]
 
        allocate(tmpMachineCoorTable(tmpHCount+1))!多的这行为起刀行
        
        do i = 1, tmpHCount
            ! 获取理论点 - 对应 tmpPointInSt=FGetPointByThoeryLineHightInSt[tmpHList[[i]]]
            call FGetPointByThoeryLineHightInSt_TAN(tmpHList(i), this, tmpPointInSt)        
            ! 初始化当前H的坐标列表
            call tmpMachineCoorTable(i+1)%init(5, tmpThetaG2Count)        
            ! 对每个ThetaG2计算机床坐标 - 对应 ResultMachineCoorTable[[i]]=Table[FGetMachineCoorByPointAtStWithRotA[InThetaG3,tmpThetaG2List[[j]],tmpRotA,tmpPointInSt,InMachineObj],{j,Length[tmpThetaG2List]}]
            do j = 1, tmpThetaG2Count
                ! 调用带RotA的机床坐标计算函数
                call this%FGetMachineCoorWithRotA(InThetaG3, tmpThetaG2List(j), tmpRotA, tmpPointInSt, tmpReturnCoor(:))
                call tmpMachineCoorTable(i+1)%push_back(tmpReturnCoor(:))
            end do
        end do
        !添加起刀部分
        call tmpMachineCoorTable(1)%init(5, 2) 
        !tmpReturnCoor(:) = tmpMachineCoorTable(2)%data(:, 1)    
        !call FReturnDistanceAsAAngle_TAN(tmpReturnCoor(:), tmpReturnCoor(4),  this%RollerActive%Hg+2d0, tmpReturnCoor(1:3))
        call GenReturnPointAfterCut_TAN(this%MachineModifyObj, tmpMachineCoorTable(2)%data(:, 1), tmpRotA, this%hMax - this%hMin + this%RollerActive%Hg, 2.0d0, tmpReturnCoor)
        
        call tmpMachineCoorTable(1)%push_back(tmpReturnCoor)
        !添加夹紧标识符号
        tmpReturnCoor(1:3)=[AAxisClampSign,AAxisClampSign,AAxisClampSign]
        call tmpMachineCoorTable(1)%push_back(tmpReturnCoor)
        call tmpMachineCoorTable(1)%shrink_to_fit()
        
        
        !tmpReturnCoor(:) = ResultCoorList%data(:, ResultCoorList%size - 1)    
        !call FReturnDistanceAsAAngle_TAN(tmpReturnCoor(:), tmpReturnCoor(4),  (this%HMaxCut - this%HMinCut + this%RollerActive%Hg + 1.0d0) / cos(abs(tmpReturnCoor(4))), tmpReturnCoor(1:3))
        
        ! 将轨迹线转换为往复运动 - 对应 ResultCoorList=FConvertOneWayPointToDoubleWayList[ResultMachineCoorTable]
        call FConvertOneWayPointToDoubleWayList_TAN(tmpMachineCoorTable, ResultCoorList, 2)    
        ! 添加回退部分 - 对应 tmpReturnCoor={,}; tmpReturnCoor[[1]]=ResultCoorList[[-2]]; tmpReturnCoor[[2]]=Join[FReturnDistanceAsAAngle[...]]
        ! tmpReturnCoor[[1]]是直接提刀，沿A轴角度方向回退一定距离
        call GenReturnPointAfterCut_TAN(this%MachineModifyObj, ResultCoorList%data(:, ResultCoorList%size), tmpRotA, this%hMax - this%hMin + this%RollerActive%Hg, 2.0d0, tmpReturnCoor)
        
        
        !tmpReturnCoor(:) = ResultCoorList%data(:, ResultCoorList%size)    
        !
        !call FReturnDistanceAsAAngle_TAN(tmpReturnCoor(:), tmpReturnCoor(4),  (this%hMax - this%hMin + this%RollerActive%Hg + 1.0d0) , tmpReturnCoor(1:3))
        !call FReturnDistanceAsAAngle_TAN(tmpReturnCoor(:), tmpReturnCoor(4),  (this%HMaxCut - this%HMinCut + this%RollerActive%Hg + 1.0d0) / cos(abs(tmpReturnCoor(4))), tmpReturnCoor(1:3))
        !tmpReturnCoor(4,2) = tmpReturnCoor(4,1)  ! A轴角度不变
        !tmpReturnCoor(5,2) = tmpReturnCoor(5,1)  ! B轴角度不变    
        ! 将回退点添加到结果列表
        call ResultCoorList%push_back(tmpReturnCoor)
        !添加放松标识符号
        tmpReturnCoor(1:3)=[AAxisRelaxSign,AAxisRelaxSign,AAxisRelaxSign]
        call ResultCoorList%push_back(tmpReturnCoor)
        call ResultCoorList%shrink_to_fit()
        !call ResultCoorList%push_back(tmpReturnCoor(:,2))
        call ResultCoorList%shrink_to_fit()
        !write(6,*) tmpReturnCoor(:,1)  
        !write(6,*) ResultCoorList%get(-1)
        !write(6,*) ResultCoorList%data(:,1)
        !write(6,*) ResultCoorList%data(:,ResultCoorList%size) 
        !write(6,*) tmpReturnCoor(:,1)  
        !write(6,*) ResultCoorList%data(:,ResultCoorList%size)    
        ! 释放所有临时数组
        deallocate(tmpPointInSt)
        deallocate(tmpHList)
        deallocate(tmpThetaG2List)
        deallocate(tmpThetaG2Range)
        deallocate(tmpWormEdgeZ1)
        deallocate(tmpEdgePTInSw01)
        deallocate(tmpTheoryPInSt1)
        deallocate(tmpMachineCoorTable)
        deallocate(tmpTheoryTangentInSw)
        deallocate(tmpTransformMatrix)
        deallocate(tmpReturnCoor)    
    end subroutine FGetFineModifyCoorForSingleThetaG3ForOneSide_TAN
    
    ! 功能：生成单侧精修加工的完整NC坐标列表
    ! 输入：
    !   InMachineObj - 机床蜗杆修整对象
    !   InThetaG3Count - ThetaG3离散点数量
    ! 输出：
    !   OutNCPointList - 完整的NC点列表（包含起刀、加工、退刀）    
    subroutine GenFineModifyNCCoorForOneSide_TAN(InMachineObj, InThetaG3Count, OutNCPointList)    
        use TAN_BasicFunction, only: BuildArithmeticList_Tan!, FConvertOneWayPointToOneWayList_TAN
        implicit none
        type(MachineWormModify_TAN):: InMachineObj
        integer, intent(in) :: InThetaG3Count
        type(vector_array_real), intent(out) :: OutNCPointList    
        ! 局部变量
        real, allocatable :: ThetaG3Range(:)
        real, allocatable :: ThetaG3List(:)
        type(vector_array_real), allocatable :: FineModifyNCCoor(:)
        real, allocatable :: FineModifyStorageCoorList(:,:)
        real :: tmpRotA
        integer :: i
    
        ! 分配内存
        allocate(ThetaG3Range(2))
        allocate(ThetaG3List(InThetaG3Count))
        allocate(FineModifyNCCoor(InThetaG3Count + 2))
        allocate(FineModifyStorageCoorList(5, 5))
    
        ! 获取ThetaG3范围并生成等差数列
        call FGetThetaG3RangeForOneSide_TAN(InMachineObj, ThetaG3Range)
        call BuildArithmeticList_Tan(ThetaG3Range(1), ThetaG3Range(2), ThetaG3List)
    
        ! 生成走刀代码（不包括最后一个点,第一行为起刀，最后一行为退刀，中间为走刀，走刀代码最后有松刀标记）
        do i = 1, InThetaG3Count - 1
            call FGetFineModifyCoorForSingleThetaG3ForOneSide_TAN(InMachineObj, ThetaG3List(i), FineModifyNCCoor(i + 1))
        end do
        ! 生成最后一个走刀点并获取旋转角
        i = InThetaG3Count
        call FGetFineModifyCoorForSingleThetaG3ForOneSide_TAN(InMachineObj, ThetaG3List(i), FineModifyNCCoor(i + 1), OutOptRotA=tmpRotA)
        ! 删除最后走刀的松轴标记
        i = InThetaG3Count+1 
        FineModifyNCCoor(i)%data(:, FineModifyNCCoor(i)%size) = FineModifyNCCoor(i)%get(-2)  ! 放松标识位置设为最后一个点的坐标，取消方式标识符

        ! 补充起刀代码
        call GenMachineCoorListFromRetractToCut_TAN(InMachineObj%MachineModifyObj, FineModifyNCCoor(2)%data(1:5, 1), FineModifyStorageCoorList(1:5, 1:4))        
        call FineModifyNCCoor(1)%init(5, 4)
        do i = 1, 4
            call FineModifyNCCoor(1)%push_back(FineModifyStorageCoorList(:, i))
        end do
    
        ! 补充退刀代码
        call GenMachineCoorListFromRetractToCut_TAN(InMachineObj%MachineModifyObj, FineModifyNCCoor(InThetaG3Count + 1)%data(1:5, 1), FineModifyStorageCoorList(1:5, 1:4))
        write(6,*) "退刀点坐标：", FineModifyNCCoor(InThetaG3Count + 1)%get(-1)
        call GenReturnPointAfterCut_TAN(InMachineObj%MachineModifyObj, FineModifyNCCoor(InThetaG3Count + 1)%get(-1), tmpRotA, InMachineObj%CutRealDepth, InMachineObj%CutStartHeight, FineModifyStorageCoorList(1:5, 5))
        call FineModifyNCCoor(InThetaG3Count + 2)%init(5, 6)
        !call FineModifyNCCoor(InThetaG3Count + 2)%init(5, 5)
        do i = 1, 5
            call FineModifyNCCoor(InThetaG3Count + 2)%push_back(FineModifyStorageCoorList(:, 5 - i + 1))
        end do
        call FineModifyNCCoor(InThetaG3Count + 2)%push_back([AAxisRelaxSign, AAxisRelaxSign, AAxisRelaxSign,0d0,0d0])
            
        ! 生成完整代码列表
        call FConvertOneWayPointToOneWayList_TAN(FineModifyNCCoor, OutNCPointList)
        call OutNCPointList%shrink_to_fit()
    
        ! 释放内存
        deallocate(ThetaG3Range)
        deallocate(ThetaG3List)
        deallocate(FineModifyNCCoor)
        deallocate(FineModifyStorageCoorList)
    
    end subroutine GenFineModifyNCCoorForOneSide_TAN
    
    !生成精切NC代码到文件
    subroutine GenWormFineNCCodeToFile_TAN(InMachineWormModify, InNiap,OutFilePath)    
    use TAN_BasicFunction, only: num_to_str
    implicit none
    integer, intent(in) :: InNiap
    type(MachineWormModify_TAN), intent(in) :: InMachineWormModify
    character(len=*), intent(in) :: OutFilePath
    type(vector_array_real) :: tmpNCOutPointList
    call GenFineModifyNCCoorForOneSide_TAN(InMachineWormModify, InNiap, tmpNCOutPointList)
    !进给速度
    open(unit=600, file=OutFilePath)
    write(600,*) "G94 F"//num_to_str(InMachineWormModify%WormFineFeedRate) !进给速度
    close(600)
    call ExportNCCode6AxisToFile_TAN(tmpNCOutPointList,[1,1,1,1,1,0],OutFilePath,1)
    return
    end subroutine GenWormFineNCCodeToFile_TAN

    !计算进给速度
    real function GetWormModifyFeedSpeed_TAN(InWormRotSpeed,InIwg2,InInvRm) result(ans)
        implicit none
        real, intent(in) :: InWormRotSpeed,InIwg2,InInvRm
        real::tmpInvRotSpeed
        tmpInvRotSpeed=abs(InWormRotSpeed/InIwg2)
        ans=2*pi*tmpInvRotSpeed*InInvRm
        return
    end function GetWormModifyFeedSpeed_TAN
    
end module TAN_MachineWormModify