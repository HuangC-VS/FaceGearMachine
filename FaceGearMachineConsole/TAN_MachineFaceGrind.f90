module TAN_MachineFaceGrind
    use TAN_BasicCoef
    use TAN_MachineWormModify
    use TAN_FaceGearPair
    use TAN_FaceGear
    use TAN_BasicFunction
    implicit none
    
    ! MachineFaceGrind_TAN 类 - 对应 Mathematica 中的 MachineFaceToothObj
    type :: MachineFaceGrind_TAN
        ! 引用MachineWormModify对象，避免参数重复
        type(MachineWormModify_TAN), pointer :: MachineWormModifyObj => null()
        
        ! 面齿轮加工参数（在初始化时从MachineWormModifyObj中计算得到）
        real :: UFYFix = 0d0              ! 对应MachineObj["Ycw"]
        real :: UFZFix = 0d0              ! 加工对刀时的Z坐标
        real :: UFXFix = 0d0              ! 对应MachineObj["Xbc"]
        real :: TheryAngle = 0d0          ! 理论导程角
        real, allocatable :: FaceRRange(:)  ! 面齿轮加工半径范围(2)
        real :: RIncre = 1d0              ! 径向插补步长
        real:: FaceGearHBase = 0d0       ! 面齿轮基准高度
        ! 机床偏差参数
        type(FaceMachineDev_TAN) :: MachineDev
        
    contains
        !procedure :: init => MachineFaceGrind_Init_TAN
        procedure :: destroy => MachineFaceGrind_Destroy_TAN
        procedure :: mpfSw0Fine => MachineFaceGrind_mpfSw0Fine_TAN
        procedure :: FGetOAUXUXUZFaceMachine => MachineFaceGrind_FGetOAUXUXUZFaceMachine_TAN
        procedure :: FGetMachineCoorTooth => MachineFaceGrind_FGetMachineCoorTooth_TAN
        procedure :: FGetFaceToothMachineCoorAtAFaceR => MachineFaceGrind_FGetFaceToothMachineCoorAtAFaceR_TAN
        !procedure :: FGetFaceToothMachineCoorList => MachineFaceGrind_FGetFaceToothMachineCoorList_TAN
        final :: MachineFaceGrind_AutoDestroy_TAN
    end type MachineFaceGrind_TAN
    
contains

    ! 初始化 MachineFaceGrind_TAN
    subroutine MachineFaceGrind_Init_TAN(this, InMachineWormModifyObj, InUFZFix, InRIncre, InMachineDev)
        implicit none
        type(MachineFaceGrind_TAN), intent(inout) :: this
        type(MachineWormModify_TAN), target, intent(in) :: InMachineWormModifyObj
        real, intent(in) :: InUFZFix
        real, intent(in), optional :: InRIncre
        type(FaceMachineDev_TAN), intent(in), optional :: InMachineDev
        
        ! 设置对象引用
        this%MachineWormModifyObj => InMachineWormModifyObj
        
        ! 设置加工对刀Z坐标
        this%UFZFix = InUFZFix
        
        ! 设置径向插补步长
        if (present(InRIncre)) then
            this%RIncre = InRIncre
        else
            this%RIncre = 1d0
        end if
        
        ! 设置机床偏差参数
        if (present(InMachineDev)) then
            this%MachineDev = InMachineDev
        else
            this%MachineDev%ThetaCX = 0d0
            this%MachineDev%CUX = 0d0
            this%MachineDev%CUY = 0d0
            this%MachineDev%CUZ = 0d0
            this%MachineDev%betaCorrect = 0d0
        end if
        
        ! 直接计算各参数值
        ! UFYFix = MachineObj["Ycw"] = MachineModifyObj%BasePtr%ycw
        this%UFYFix = InMachineWormModifyObj%MachineModifyObj%BasePtr%ycw
        
        ! UFXFix = MachineObj["Xbc"] = MachineModifyObj%BasePtr%xbc
        this%UFXFix = InMachineWormModifyObj%MachineModifyObj%BasePtr%xbc
        
        ! TheryAngle模拟理论导程角 = -GearPair%Worm%LeadAngle
        this%TheryAngle = -InMachineWormModifyObj%GearPair%Worm%LeadAngle
        this%FaceGearHBase= InMachineWormModifyObj%GearPair%FaceGear%FaceGearRect(2,1)
        ! FaceRRange = {FaceGearRMin-2, FaceGearRMax+2}
        if (.not. allocated(this%FaceRRange)) then
            allocate(this%FaceRRange(2))
        end if
        this%FaceRRange(1) = InMachineWormModifyObj%GearPair%FaceGear%RMin - 2d0
        this%FaceRRange(2) = InMachineWormModifyObj%GearPair%FaceGear%RMax + 2d0
        
    end subroutine MachineFaceGrind_Init_TAN

    ! 销毁 MachineFaceGrind_TAN
    subroutine MachineFaceGrind_Destroy_TAN(this)
        implicit none
        class(MachineFaceGrind_TAN), intent(inout) :: this
        
        if (allocated(this%FaceRRange)) then
            deallocate(this%FaceRRange)
        end if        
        this%MachineWormModifyObj => null()
    end subroutine MachineFaceGrind_Destroy_TAN

    ! 自动析构函数
    subroutine MachineFaceGrind_AutoDestroy_TAN(this)
        implicit none
        type(MachineFaceGrind_TAN), intent(inout) :: this
        call this%destroy()
    end subroutine MachineFaceGrind_AutoDestroy_TAN

    ! mpfSw0Fine - 从蜗杆坐标系到面齿轮坐标系的变换矩阵 (Mathematica Out[326])，已验证
        subroutine MachineFaceGrind_mpfSw0Fine_TAN(this, FaceGearRadius, InFaceGearH, matrix)
        implicit none
        class(MachineFaceGrind_TAN), intent(in) :: this
        real, intent(in) :: InFaceGearH, FaceGearRadius
        real :: beta, betaCorrect, InOffsetAngle, ThetaCX
        real:: CUX, WormXOffset, CUY, CUZ
        
        real, intent(out) :: matrix(4,4)        
        ! 角度变量
        real :: angle_beta        
        real :: cb, sb, co, so, ct, st
        real :: cbc, cbs, sbc, sbs, sbst, cbst, cbct
        real :: ctso, cost, ctco, sost
        real :: CUXo, CUZo, term1, term2, term3, term4, term5, term6
        beta = this%MachineWormModifyObj%GearPair%FaceGear%Beta
        ThetaCX = this%MachineDev%ThetaCX
        CUX = this%MachineDev%CUX
        CUY = this%MachineDev%CUY
        CUZ = this%MachineDev%CUZ
        betaCorrect = this%MachineDev%BetaCorrect
        InOffsetAngle = this%TheryAngle
        WormXOffset = this%MachineWormModifyObj%GearPair%Worm%XOffset
        
        ! 1. 计算角度和并预计算三角函数
        angle_beta = beta + betaCorrect
        cb = cos(angle_beta)
        sb = sin(angle_beta)
        co = cos(InOffsetAngle)
        so = sin(InOffsetAngle)
        ct = cos(ThetaCX)
        st = sin(ThetaCX)        
        ! 2. 预计算乘积项
        cbc = cb * co      ! cos(beta)*cos(offset)
        cbs = cb * so      ! cos(beta)*sin(offset)
        sbc = sb * co      ! sin(beta)*cos(offset)
        sbs = sb * so      ! sin(beta)*sin(offset)
        sbst = sb * st     ! sin(beta)*sin(ThetaCX)
        cbst = cb * st     ! cos(beta)*sin(ThetaCX)
        cbct = cb * ct     ! cos(beta)*cos(ThetaCX)        
        ! 3. 预计算三角函数组合
        ctso = ct * so     ! cos(ThetaCX)*sin(offset)
        cost = co * st     ! cos(offset)*sin(ThetaCX)
        ctco = ct * co     ! cos(ThetaCX)*cos(offset)
        sost = so * st     ! sin(offset)*sin(ThetaCX)        
        ! 4. 预计算偏移量和常用项
        CUXo = CUX - WormXOffset
        CUZo = CUZ - FaceGearRadius        
        term1 = sbc * st   ! sin(beta)*cos(offset)*sin(ThetaCX)
        term2 = sbs * st   ! sin(beta)*sin(offset)*sin(ThetaCX)
        term3 = sbc * ct   ! sin(beta)*cos(offset)*cos(ThetaCX)
        term4 = sbs * ct   ! sin(beta)*sin(offset)*cos(ThetaCX)
        term5 = CUXo * cb + CUZo * sb
        term6 = CUZo * cb - CUXo * sb        
        ! 5. 计算矩阵元素        
        ! 第一行
        matrix(1,1) = cbc
        matrix(1,2) = -ctso + term1
        matrix(1,3) = term3 + sost
        matrix(1,4) = cbc * CUXo + sbc * CUZo - CUY * so
        
        ! 第二行
        matrix(2,1) = cbs
        matrix(2,2) = ctco + term2
        matrix(2,3) = term4 - cost
        matrix(2,4) = CUY * co + term5 * so
        
        ! 第三行
        matrix(3,1) = -sb
        matrix(3,2) = cbst
        matrix(3,3) = cbct
        matrix(3,4) = -InFaceGearH + term6
        
        ! 第四行
        matrix(4,1) = 0.0d0
        matrix(4,2) = 0.0d0
        matrix(4,3) = 0.0d0
        matrix(4,4) = 1.0d0        
    end subroutine MachineFaceGrind_mpfSw0Fine_TAN
        
    subroutine MachineFaceGrind_mw0SpfFine_TAN(this, FaceGearRadius, InFaceGearH, matrix)
        implicit none
        class(MachineFaceGrind_TAN), intent(in) :: this
        real, intent(in) :: InFaceGearH, FaceGearRadius
        real :: beta, betaCorrect, InOffsetAngle, ThetaCX
        real:: CUX, WormXOffset, CUY, CUZ
        
        real, intent(out) :: matrix(4,4)        
        ! 角度变量
        real :: angle_beta        
        ! 三角函数值
        real :: cos_beta, sin_beta, cos_offset, sin_offset, cos_ThetaCX, sin_ThetaCX        
        ! 中间表达式
        real :: CUX_offset, CUZ_offset
        real :: cos_beta_cos_offset, cos_beta_sin_offset
        real :: sin_beta_cos_offset, sin_beta_sin_offset
        real :: sin_beta_sin_ThetaCX, cos_beta_sin_ThetaCX, cos_beta_cos_ThetaCX
        real :: term1, term2, term3, term4, term5, term6
        beta = this%MachineWormModifyObj%GearPair%FaceGear%Beta
        ThetaCX = this%MachineDev%ThetaCX
        CUX = this%MachineDev%CUX
        CUY = this%MachineDev%CUY
        CUZ = this%MachineDev%CUZ
        betaCorrect = this%MachineDev%BetaCorrect
        InOffsetAngle = this%TheryAngle
        WormXOffset = this%MachineWormModifyObj%GearPair%Worm%XOffset


        ! 1. 计算角度和
        angle_beta = beta + betaCorrect
        
        ! 2. 预计算所有三角函数
        cos_beta = cos(angle_beta)
        sin_beta = sin(angle_beta)
        cos_offset = cos(InOffsetAngle)
        sin_offset = sin(InOffsetAngle)
        cos_ThetaCX = cos(ThetaCX)
        sin_ThetaCX = sin(ThetaCX)
        
        ! 3. 计算偏移量
        CUX_offset = -CUX + WormXOffset
        CUZ_offset = -CUZ + FaceGearRadius
        
        ! 4. 预计算常用乘积项
        cos_beta_cos_offset = cos_beta * cos_offset
        cos_beta_sin_offset = cos_beta * sin_offset
        sin_beta_cos_offset = sin_beta * cos_offset
        sin_beta_sin_offset = sin_beta * sin_offset
        
        sin_beta_sin_ThetaCX = sin_beta * sin_ThetaCX
        cos_beta_sin_ThetaCX = cos_beta * sin_ThetaCX
        cos_beta_cos_ThetaCX = cos_beta * cos_ThetaCX
        
        ! 5. 预计算更复杂的组合项
        term1 = cos_ThetaCX * sin_offset
        term2 = cos_offset * sin_ThetaCX
        term3 = cos_ThetaCX * cos_offset
        term4 = sin_offset * sin_ThetaCX
        term5 = CUZ_offset + InFaceGearH * cos_beta
        term6 = CUY * sin_ThetaCX
        
        ! 6. 计算矩阵元素
        
        ! 第一行
        matrix(1,1) = cos_beta_cos_offset
        matrix(1,2) = cos_beta_sin_offset
        matrix(1,3) = -sin_beta
        matrix(1,4) = CUX_offset - InFaceGearH * sin_beta
        
        ! 第二行
        matrix(2,1) = -term1 + sin_beta_cos_offset * sin_ThetaCX
        matrix(2,2) = term3 + sin_beta_sin_offset * sin_ThetaCX
        matrix(2,3) = cos_beta_sin_ThetaCX
        matrix(2,4) = -CUY * cos_ThetaCX + term5 * sin_ThetaCX
        
        ! 第三行
        matrix(3,1) = sin_beta_cos_offset * cos_ThetaCX + term4
        matrix(3,2) = sin_beta_sin_offset * cos_ThetaCX - term2
        matrix(3,3) = cos_beta_cos_ThetaCX
        matrix(3,4) = term5 * cos_ThetaCX + term6
        
        ! 第四行
        matrix(4,1) = 0.0d0
        matrix(4,2) = 0.0d0
        matrix(4,3) = 0.0d0
        matrix(4,4) = 1.0d0
        
    end subroutine MachineFaceGrind_mw0SpfFine_TAN

    ! FGetOAUXUXUZFaceMachine - 求解偏置量 (Mathematica Out[346]),已验证
    subroutine MachineFaceGrind_FGetOAUXUXUZFaceMachine_TAN(this, wx, wy, wz, fx, fy, fz, RotA, outOffsets)
        implicit none
        class(MachineFaceGrind_TAN), intent(in) :: this
        real, intent(in) :: wx, wy, wz, fx, fy, fz, RotA
        real, intent(out) :: outOffsets(3)  ! {WormOAUX, InUx, WormUZ}
        
        real :: WormXFixOffset, WormZFixOffset, WormOAUZ, UYFix, UZFix
        real :: secRotA, tanRotA, cosRotA
        
        ! 直接获取固定参数
        WormXFixOffset = this%MachineWormModifyObj%MachineModifyObj%wormXFixOffset
        WormZFixOffset = this%MachineWormModifyObj%MachineModifyObj%wormZFixOffset
        WormOAUZ = this%MachineWormModifyObj%MachineModifyObj%wormOAUZ
        UYFix = this%MachineWormModifyObj%MachineModifyObj%UYFix
        UZFix = this%MachineWormModifyObj%MachineModifyObj%UZFix
        
        ! 计算三角函数值
        cosRotA = cos(RotA)
        if (abs(cosRotA) > 1d-12) then
            secRotA = 1d0 / cosRotA
            tanRotA = sin(RotA) / cosRotA
        else
            secRotA = 1d10
            tanRotA = 1d10
        end if
        
        ! 计算偏置量
        outOffsets(1) = fz + this%UFZFix - UZFix + (WormXFixOffset - wx) * secRotA + &
                        (fy + this%UFYFix - UYFix - WormOAUZ) * tanRotA
        outOffsets(2) = fx + this%UFXFix - wy
        outOffsets(3) = -secRotA * (-fy - this%UFYFix + UYFix + WormOAUZ + &
                                     (WormZFixOffset + wz) * cosRotA + &
                                     (-WormXFixOffset + wx) * sin(RotA))
        
    end subroutine MachineFaceGrind_FGetOAUXUXUZFaceMachine_TAN

    ! FGetMachineCoorTooth - 获取机床坐标
    subroutine MachineFaceGrind_FGetMachineCoorTooth_TAN(this, InVw, InVf, outMachineCoor)
        implicit none
        class(MachineFaceGrind_TAN), intent(in) :: this
        real, intent(in) :: InVw(4), InVf(4)
        real, intent(out) :: outMachineCoor(4)
        
        real, allocatable :: tmpSolve(:)
        real :: MachineUYOffset, MachineUZOffset        
        allocate(tmpSolve(3))        
        call this%FGetOAUXUXUZFaceMachine(InVw(1), InVw(2), InVw(3), &
                                          InVf(1), InVf(2), InVf(3), 0d0, tmpSolve)        
        MachineUYOffset = this%MachineWormModifyObj%MachineModifyObj%machineUYOffset
        MachineUZOffset = this%MachineWormModifyObj%MachineModifyObj%machineUZOffset        
        outMachineCoor(1) = tmpSolve(2)
        outMachineCoor(2) = tmpSolve(3) + MachineUYOffset
        outMachineCoor(3) = tmpSolve(1) + MachineUZOffset
        outMachineCoor(4) = 1d0        
        deallocate(tmpSolve)
        
    end subroutine MachineFaceGrind_FGetMachineCoorTooth_TAN

    ! FGetFaceToothMachineCoorAtAFaceR - 生成单个半径的机床G54坐标
    subroutine MachineFaceGrind_FGetFaceToothMachineCoorAtAFaceR_TAN(this, InR, InFaceGearH, outMachineCoor)
    use TAN_BasicFunction
        implicit none
        class(MachineFaceGrind_TAN), intent(in) :: this
        real, intent(in) :: InR, InFaceGearH
        real, intent(out) :: outMachineCoor(4)
        
        real, allocatable :: tmpPathCoor(:)
        real, allocatable :: tmpTransformMatrix(:,:)
        
        allocate(tmpPathCoor(4))
        allocate(tmpTransformMatrix(4,4))
        
        call this%mpfSw0Fine(InR, InFaceGearH, tmpTransformMatrix)
        tmpPathCoor = matmul(tmpTransformMatrix, [0d0, 0d0, 0d0, 1d0])
        call this%FGetMachineCoorTooth([0d0, 0d0, 0d0, 1d0], tmpPathCoor, outMachineCoor)        
        !call PrintMatrixByDeviceNum_Tan(tmpTransformMatrix, 6)
        deallocate(tmpPathCoor)
        deallocate(tmpTransformMatrix)
        
    end subroutine MachineFaceGrind_FGetFaceToothMachineCoorAtAFaceR_TAN

    ! FGetFaceToothMachineCoorList - 生成加工路径列表
    subroutine MachineFaceGrind_FGetFaceToothMachineCoorList_TAN(this, InDepth, outCoorList)
        use vector_array_module
        implicit none
        type(MachineFaceGrind_TAN), intent(in) :: this
        real, intent(in) :: InDepth
        type(vector_array_real), intent(out) :: outCoorList        
        real, pointer :: tmpRList(:)
        real, allocatable :: tmpMachineCoor(:)
        integer :: i, tmpRCount        
        allocate(tmpMachineCoor(4))        
        !call FGenDataByIncre_Tan(this%FaceRRange(2), this%FaceRRange(1), this%RIncre, tmpRList)
        !直接用直线插补，不加中间点
        call BuildArithmeticListAndCreatSpace_Tan(this%FaceRRange(2), this%FaceRRange(1), 2, tmpRList)
        tmpRCount = size(tmpRList)        
        call outCoorList%init(4, tmpRCount)        
        do i = 1, tmpRCount
            call this%FGetFaceToothMachineCoorAtAFaceR(-tmpRList(i), this%FaceGearHBase + InDepth, tmpMachineCoor)
            call outCoorList%push_back(tmpMachineCoor)
        end do        
        call outCoorList%shrink_to_fit()        
        deallocate(tmpMachineCoor)
        deallocate(tmpRList)        
    end subroutine MachineFaceGrind_FGetFaceToothMachineCoorList_TAN
    
    subroutine GenGearGrindNCCoor_TAN(InMachineObj, InDepth, OutNCPointList)    
        implicit none
        class(MachineFaceGrind_TAN), intent(in) :: InMachineObj
        real:: InDepth        
        type(vector_array_real), intent(out) :: OutNCPointList
        real,allocatable :: tmpCoor(:)
        type(vector_array_real), allocatable:: GearGrindNCCoor(:)
        allocate(GearGrindNCCoor(3))
        allocate(tmpCoor(4))
        ! 补充起刀代码
        call MachineFaceGrind_FGetFaceToothMachineCoorList_TAN(InMachineObj, InDepth, GearGrindNCCoor(2))
        tmpCoor = GearGrindNCCoor(2)%data(:,1)
        tmpCoor(3) = tmpCoor(3) + InDepth+5!Z轴起刀高度5mm
        call GearGrindNCCoor(1)%init(4,1)
        call GearGrindNCCoor(1)%push_back(tmpCoor)
        ! 补充退刀代码
        call GearGrindNCCoor(3)%init(4,2)
        tmpCoor= GearGrindNCCoor(2)%data(:,GearGrindNCCoor(2)%size)
        tmpCoor(3)= tmpCoor(3)+ InDepth + 5!Z轴起刀高度5mm
        call GearGrindNCCoor(3)%push_back(tmpCoor)
        call GearGrindNCCoor(3)%push_back(GearGrindNCCoor(1)%data(:,1))
        ! 生成完整代码列表
        call FConvertOneWayPointToOneWayList_TAN(GearGrindNCCoor, OutNCPointList)
        deallocate(tmpCoor)
        deallocate(GearGrindNCCoor)
        return
    end subroutine GenGearGrindNCCoor_TAN
    
    subroutine GenGearGrindNCCodeToFile_TAN(InMachineObj,InInitDepth,InTargeDepth,InDepthIncr,InGrindSpeed,InFeedSpeed,InRotC,InWormN,InFaceGearZ,filePath)
        implicit none
        class(MachineFaceGrind_TAN), intent(in) :: InMachineObj
        real, intent(in) :: InInitDepth, InDepthIncr, InTargeDepth
        real:: InGrindSpeed!砂轮转速
        real:: InFeedSpeed!进给速度
        real::InRotC!C轴初始角度
        real::InWormN!蜗杆齿数
        real::InFaceGearZ!面齿轮齿数
        character(len=*), intent(in) :: filePath
        real,pointer:: tmpDepthList(:)        
        type(vector_array_real),allocatable:: tmpNCPointTable(:)
        type(vector_array_real):: tmpNCPointList
        integer::tmpDepthCount,i
        ! 设定转速和头文件
        open(unit=600, file=filePath)
        write(600,*) 'G94 G90'  ! 设置单位为毫米
        write(600,*) "F"//num_to_str(int(abs(InGrindSpeed))) !进给速度
        !设定电子齿轮，留白
        write(600,*) 'EGOFS(C)'!关闭电子齿轮功能
        write(600,*) 'EDDEL(C)'!删除电子齿轮功能
        !转到C对刀初始位置
        write(600,*) 'G01 C'//num_to_str((abs(InRotC)),3) !转到C对刀初始位置
        !转到B轴为0
        write(600,*) 'G01 B0' !转到B轴为0
        write(600,*) 'EGDEF(C,B,0)'   !新建立C轴与B和A的同步    其中C为跟随轴，B和A为引导轴，数字1或0表示跟随轴额定值或实际值
        write(600,*) 'EGON(C,"FINE",B,'//num_to_str(abs(InWormN),3)//','//num_to_str(abs(InFaceGearZ),3)//')' !启动电子齿轮功能  FINE为精密同步模式
        !主轴旋转
        write(600,*) "M3 S"//num_to_str(int(abs(InGrindSpeed)),3) !主轴正转
        !进给速度        
        close(600)                
        ! 生成深度列表
        tmpDepthCount=ceiling(abs(InTargeDepth-InInitDepth)/abs(InDepthIncr))
        if (tmpDepthCount<1) then
            tmpDepthCount=1
        end if
        allocate(tmpNCPointTable(tmpDepthCount+2))
        call BuildArithmeticListAndCreatSpace_Tan(InInitDepth,InTargeDepth,tmpDepthCount,tmpDepthList)        
        do i=1,tmpDepthCount
            call GenGearGrindNCCoor_TAN(InMachineObj, tmpDepthList(i), tmpNCPointTable(i+1))
        end do
        !A轴夹紧标识
        call tmpNCPointTable(1)%init(5,2)
        call tmpNCPointTable(1)%push_back(tmpNCPointTable(2)%data(:,1))!起刀位置
        call tmpNCPointTable(1)%push_back(tmpNCPointTable(2)%data(:,1))
        tmpNCPointTable(1)%data(1:3,tmpNCPointTable(1)%size)=[AAxisClampSign,AAxisClampSign,AAxisClampSign]
        !A轴放松标识
        call tmpNCPointTable(tmpDepthCount+2)%init(5,1)
        call tmpNCPointTable(tmpDepthCount+2)%push_back(tmpNCPointTable(tmpDepthCount+1)%data(:,tmpNCPointTable(tmpDepthCount+1)%size))
        call FConvertOneWayPointToOneWayList_TAN(tmpNCPointTable, tmpNCPointList)
        call ExportNCCode6AxisToFile_TAN(tmpNCPointList,[1,1,1,0,0,0],filePath,1)
        open(unit=600, file=filePath,position='append')
        write(600,*) 'M5' !主轴停止
        !设定电子齿轮，留白        
        write(600,*) 'EGOFS(C)'!关闭电子齿轮功能
        write(600,*) 'EDDEL(C)'!删除电子齿轮功能
        write(600,*) 'M30'
        close(600)


        !
        !
        !do i=1,tmpDepthCount
        !    call GenGearGrindNCCoor_TAN(InMachineObj, tmpDepthList(i), tmpNCPointList)
        !end do
        !call GenGearGrindNCCoor_TAN(InMachineObj, InTargeDepth, tmpNCPointList)
        
        
        deallocate(tmpNCPointTable)
        deallocate(tmpDepthList)
        !call FWriteNCCodeByPointList_Tan(tmpNCPointList, filePath, 1000d0, 500d0, 200d0, 50d0, 5d0)
    end subroutine GenGearGrindNCCodeToFile_TAN

end module TAN_MachineFaceGrind
