module TAN_MachineFaceGrind
    use TAN_BasicCoef
    use TAN_MachineWormModify
    use TAN_FaceGearPair
    use TAN_FaceGear
    use TAN_BasicFunction
    use HC_MachinFaceGrindLambdaComp
    implicit none
    
    ! MachineFaceGrind_TAN �� - ��Ӧ Mathematica �е� MachineFaceToothObj
    type :: MachineFaceGrind_TAN
        ! ����MachineWormModify���󣬱�������ظ�
        type(MachineWormModify_TAN), pointer :: MachineWormModifyObj => null()
        
        ! ����ּӹ��������ڳ�ʼ��ʱ��MachineWormModifyObj�м���õ���
        real :: UFYFix = 0d0              ! ��ӦMachineObj["Ycw"]
        real :: UFZFix = 0d0              ! �ӹ��Ե�ʱ��Z����
        real :: UFXFix = 0d0              ! ��ӦMachineObj["Xbc"]
        real :: TheryAngle = 0d0          ! ���۵��̽�
        real, allocatable :: FaceRRange(:)  ! ����ּӹ��뾶��Χ(2)
        real :: RIncre = 1d0              ! ����岹����
        real:: FaceGearHBase = 0d0       ! ����ֻ�׼�߶�
        ! ����ƫ�����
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

    ! ��ʼ�� MachineFaceGrind_TAN
    subroutine MachineFaceGrind_Init_TAN(this, InMachineWormModifyObj, InUFZFix, InRIncre, InMachineDev)
        implicit none
        type(MachineFaceGrind_TAN), intent(inout) :: this
        type(MachineWormModify_TAN), target, intent(in) :: InMachineWormModifyObj
        real, intent(in) :: InUFZFix
        real, intent(in), optional :: InRIncre
        type(FaceMachineDev_TAN), intent(in), optional :: InMachineDev
        
        ! ���ö�������
        this%MachineWormModifyObj => InMachineWormModifyObj
        
        ! ���üӹ��Ե�Z����
        this%UFZFix = InUFZFix
        
        ! ���þ���岹����
        if (present(InRIncre)) then
            this%RIncre = InRIncre
        else
            this%RIncre = 1d0
        end if
        
        ! ���û���ƫ�����
        if (present(InMachineDev)) then
            this%MachineDev = InMachineDev
        else
            this%MachineDev%ThetaCX = 0d0
            this%MachineDev%CUX = 0d0
            this%MachineDev%CUY = 0d0
            this%MachineDev%CUZ = 0d0
            this%MachineDev%betaCorrect = 0d0
        end if
        
        ! ֱ�Ӽ��������ֵ
        ! UFYFix = MachineObj["Ycw"] = MachineModifyObj%BasePtr%ycw
        this%UFYFix = InMachineWormModifyObj%MachineModifyObj%BasePtr%ycw
        
        ! UFXFix = MachineObj["Xbc"] = MachineModifyObj%BasePtr%xbc
        this%UFXFix = InMachineWormModifyObj%MachineModifyObj%BasePtr%xbc
        
        ! TheryAngleģ�����۵��̽� = -GearPair%Worm%LeadAngle
        this%TheryAngle = -InMachineWormModifyObj%GearPair%Worm%LeadAngle
        this%FaceGearHBase= InMachineWormModifyObj%GearPair%FaceGear%FaceGearRect(2,1)
        ! FaceRRange = {FaceGearRMin-2, FaceGearRMax+2}
        if (.not. allocated(this%FaceRRange)) then
            allocate(this%FaceRRange(2))
        end if
        this%FaceRRange(1) = InMachineWormModifyObj%GearPair%FaceGear%RMin - 2d0
        this%FaceRRange(2) = InMachineWormModifyObj%GearPair%FaceGear%RMax + 2d0
        
    end subroutine MachineFaceGrind_Init_TAN

    ! ���� MachineFaceGrind_TAN
    subroutine MachineFaceGrind_Destroy_TAN(this)
        implicit none
        class(MachineFaceGrind_TAN), intent(inout) :: this
        
        if (allocated(this%FaceRRange)) then
            deallocate(this%FaceRRange)
        end if        
        this%MachineWormModifyObj => null()
    end subroutine MachineFaceGrind_Destroy_TAN

    ! �Զ���������
    subroutine MachineFaceGrind_AutoDestroy_TAN(this)
        implicit none
        type(MachineFaceGrind_TAN), intent(inout) :: this
        call this%destroy()
    end subroutine MachineFaceGrind_AutoDestroy_TAN

    ! mpfSw0Fine - ���ϸ�����ϵ�����������ϵ�ı任���� (Mathematica Out[326])������֤
        subroutine MachineFaceGrind_mpfSw0Fine_TAN(this, FaceGearRadius, InFaceGearH, matrix)
        implicit none
        class(MachineFaceGrind_TAN), intent(in) :: this
        real, intent(in) :: InFaceGearH, FaceGearRadius
        real :: beta, betaCorrect, InOffsetAngle, ThetaCX
        real:: CUX, WormXOffset, CUY, CUZ
        
        real, intent(out) :: matrix(4,4)        
        ! �Ƕȱ���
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
        
        ! 1. ����ǶȺͲ�Ԥ�������Ǻ���
        angle_beta = beta + betaCorrect
        cb = cos(angle_beta)
        sb = sin(angle_beta)
        co = cos(InOffsetAngle)
        so = sin(InOffsetAngle)
        ct = cos(ThetaCX)
        st = sin(ThetaCX)        
        ! 2. Ԥ����˻���
        cbc = cb * co      ! cos(beta)*cos(offset)
        cbs = cb * so      ! cos(beta)*sin(offset)
        sbc = sb * co      ! sin(beta)*cos(offset)
        sbs = sb * so      ! sin(beta)*sin(offset)
        sbst = sb * st     ! sin(beta)*sin(ThetaCX)
        cbst = cb * st     ! cos(beta)*sin(ThetaCX)
        cbct = cb * ct     ! cos(beta)*cos(ThetaCX)        
        ! 3. Ԥ�������Ǻ������
        ctso = ct * so     ! cos(ThetaCX)*sin(offset)
        cost = co * st     ! cos(offset)*sin(ThetaCX)
        ctco = ct * co     ! cos(ThetaCX)*cos(offset)
        sost = so * st     ! sin(offset)*sin(ThetaCX)        
        ! 4. Ԥ����ƫ�����ͳ�����
        CUXo = CUX - WormXOffset
        CUZo = CUZ - FaceGearRadius        
        term1 = sbc * st   ! sin(beta)*cos(offset)*sin(ThetaCX)
        term2 = sbs * st   ! sin(beta)*sin(offset)*sin(ThetaCX)
        term3 = sbc * ct   ! sin(beta)*cos(offset)*cos(ThetaCX)
        term4 = sbs * ct   ! sin(beta)*sin(offset)*cos(ThetaCX)
        term5 = CUXo * cb + CUZo * sb
        term6 = CUZo * cb - CUXo * sb        
        ! 5. �������Ԫ��        
        ! ��һ��
        matrix(1,1) = cbc
        matrix(1,2) = -ctso + term1
        matrix(1,3) = term3 + sost
        matrix(1,4) = cbc * CUXo + sbc * CUZo - CUY * so
        
        ! �ڶ���
        matrix(2,1) = cbs
        matrix(2,2) = ctco + term2
        matrix(2,3) = term4 - cost
        matrix(2,4) = CUY * co + term5 * so
        
        ! ������
        matrix(3,1) = -sb
        matrix(3,2) = cbst
        matrix(3,3) = cbct
        matrix(3,4) = -InFaceGearH + term6
        
        ! ������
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
        ! �Ƕȱ���
        real :: angle_beta        
        ! ���Ǻ���ֵ
        real :: cos_beta, sin_beta, cos_offset, sin_offset, cos_ThetaCX, sin_ThetaCX        
        ! �м���ʽ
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


        ! 1. ����ǶȺ�
        angle_beta = beta + betaCorrect
        
        ! 2. Ԥ�����������Ǻ���
        cos_beta = cos(angle_beta)
        sin_beta = sin(angle_beta)
        cos_offset = cos(InOffsetAngle)
        sin_offset = sin(InOffsetAngle)
        cos_ThetaCX = cos(ThetaCX)
        sin_ThetaCX = sin(ThetaCX)
        
        ! 3. ����ƫ����
        CUX_offset = -CUX + WormXOffset
        CUZ_offset = -CUZ + FaceGearRadius
        
        ! 4. Ԥ���㳣�ó˻���
        cos_beta_cos_offset = cos_beta * cos_offset
        cos_beta_sin_offset = cos_beta * sin_offset
        sin_beta_cos_offset = sin_beta * cos_offset
        sin_beta_sin_offset = sin_beta * sin_offset
        
        sin_beta_sin_ThetaCX = sin_beta * sin_ThetaCX
        cos_beta_sin_ThetaCX = cos_beta * sin_ThetaCX
        cos_beta_cos_ThetaCX = cos_beta * cos_ThetaCX
        
        ! 5. Ԥ��������ӵ������
        term1 = cos_ThetaCX * sin_offset
        term2 = cos_offset * sin_ThetaCX
        term3 = cos_ThetaCX * cos_offset
        term4 = sin_offset * sin_ThetaCX
        term5 = CUZ_offset + InFaceGearH * cos_beta
        term6 = CUY * sin_ThetaCX
        
        ! 6. �������Ԫ��
        
        ! ��һ��
        matrix(1,1) = cos_beta_cos_offset
        matrix(1,2) = cos_beta_sin_offset
        matrix(1,3) = -sin_beta
        matrix(1,4) = CUX_offset - InFaceGearH * sin_beta
        
        ! �ڶ���
        matrix(2,1) = -term1 + sin_beta_cos_offset * sin_ThetaCX
        matrix(2,2) = term3 + sin_beta_sin_offset * sin_ThetaCX
        matrix(2,3) = cos_beta_sin_ThetaCX
        matrix(2,4) = -CUY * cos_ThetaCX + term5 * sin_ThetaCX
        
        ! ������
        matrix(3,1) = sin_beta_cos_offset * cos_ThetaCX + term4
        matrix(3,2) = sin_beta_sin_offset * cos_ThetaCX - term2
        matrix(3,3) = cos_beta_cos_ThetaCX
        matrix(3,4) = term5 * cos_ThetaCX + term6
        
        ! ������
        matrix(4,1) = 0.0d0
        matrix(4,2) = 0.0d0
        matrix(4,3) = 0.0d0
        matrix(4,4) = 1.0d0
        
    end subroutine MachineFaceGrind_mw0SpfFine_TAN

    ! FGetOAUXUXUZFaceMachine - ���ƫ���� (Mathematica Out[346]),����֤
    subroutine MachineFaceGrind_FGetOAUXUXUZFaceMachine_TAN(this, wx, wy, wz, fx, fy, fz, RotA, outOffsets)
        implicit none
        class(MachineFaceGrind_TAN), intent(in) :: this
        real, intent(in) :: wx, wy, wz, fx, fy, fz, RotA
        real, intent(out) :: outOffsets(3)  ! {WormOAUX, InUx, WormUZ}
        
        real :: WormXFixOffset, WormZFixOffset, WormOAUZ, UYFix, UZFix
        real :: secRotA, tanRotA, cosRotA
        
        ! ֱ�ӻ�ȡ�̶�����
        WormXFixOffset = this%MachineWormModifyObj%MachineModifyObj%wormXFixOffset
        WormZFixOffset = this%MachineWormModifyObj%MachineModifyObj%wormZFixOffset
        WormOAUZ = this%MachineWormModifyObj%MachineModifyObj%wormOAUZ
        UYFix = this%MachineWormModifyObj%MachineModifyObj%UYFix
        UZFix = this%MachineWormModifyObj%MachineModifyObj%UZFix
        
        ! �������Ǻ���ֵ
        cosRotA = cos(RotA)
        if (abs(cosRotA) > 1d-12) then
            secRotA = 1d0 / cosRotA
            tanRotA = sin(RotA) / cosRotA
        else
            secRotA = 1d10
            tanRotA = 1d10
        end if
        
        ! ����ƫ����
        outOffsets(1) = fz + this%UFZFix - UZFix + (WormXFixOffset - wx) * secRotA + &
                        (fy + this%UFYFix - UYFix - WormOAUZ) * tanRotA
        outOffsets(2) = fx + this%UFXFix - wy
        outOffsets(3) = -secRotA * (-fy - this%UFYFix + UYFix + WormOAUZ + &
                                     (WormZFixOffset + wz) * cosRotA + &
                                     (-WormXFixOffset + wx) * sin(RotA))
        
    end subroutine MachineFaceGrind_FGetOAUXUXUZFaceMachine_TAN

    ! FGetMachineCoorTooth - ��ȡ��������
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

    ! FGetFaceToothMachineCoorAtAFaceR - ���ɵ����뾶�Ļ���G54����
    subroutine MachineFaceGrind_FGetFaceToothMachineCoorAtAFaceR_TAN(this, InR, InFaceGearH, outMachineCoor, InLambda)
        implicit none
        class(MachineFaceGrind_TAN), intent(in) :: this
        real, intent(in) :: InR, InFaceGearH
        real, intent(out) :: outMachineCoor(4)
        real, intent(in), optional :: InLambda
        
        real, allocatable :: tmpPathCoor(:)
        real, allocatable :: tmpTransformMatrix(:,:)
        real :: tmpLambdaOffset(3)
        logical, save :: isLambdaVerifyInit = .true.   ! lambda-verify first-call flag
        
        allocate(tmpPathCoor(4))
        allocate(tmpTransformMatrix(4,4))
        
        call this%mpfSw0Fine(InR, InFaceGearH, tmpTransformMatrix)
        tmpPathCoor = matmul(tmpTransformMatrix, [0d0, 0d0, 0d0, 1d0])   ! P0 in S2
        ! ---- lambda-verify export: P0 (before compensation) ----
        if (isLambdaVerifyInit) then
            open(unit=780, file='LambdaVerify_P0.dat', status='replace')
            open(unit=781, file='LambdaVerify_PLambda.dat', status='replace')
            open(unit=782, file='LambdaVerify_Attitude.dat', status='replace')
            isLambdaVerifyInit = .false.
        else
            open(unit=780, file='LambdaVerify_P0.dat', position='append')
        end if
        write(780, '(F14.6,1X,F14.6,1X,F14.6,1X,F14.6)') InR, tmpPathCoor(1), tmpPathCoor(2), tmpPathCoor(3)
        close(780)
        ! λ 补偿：刀具姿态不变，仅对砂轮中心位置做线性偏心（偏移到绕 X 轴旋转 λ 后的位置）
        if (present(InLambda)) then
            call CalFaceGrindLambdaOffset_TAN(InLambda, tmpPathCoor(1:3), tmpLambdaOffset)
            tmpPathCoor(1:3) = tmpPathCoor(1:3) + tmpLambdaOffset
        end if
        ! ---- lambda-verify export: P(lambda) and attitude rotation matrix ----
        open(unit=781, file='LambdaVerify_PLambda.dat', position='append')
        write(781, '(F14.6,1X,F14.6,1X,F14.6,1X,F14.6)') InR, tmpPathCoor(1), tmpPathCoor(2), tmpPathCoor(3)
        close(781)
        open(unit=782, file='LambdaVerify_Attitude.dat', position='append')
        write(782, '(10F14.6)') InR, tmpTransformMatrix(1,1), tmpTransformMatrix(1,2), tmpTransformMatrix(1,3), &
                                 tmpTransformMatrix(2,1), tmpTransformMatrix(2,2), tmpTransformMatrix(2,3), &
                                 tmpTransformMatrix(3,1), tmpTransformMatrix(3,2), tmpTransformMatrix(3,3)
        close(782)
        call this%FGetMachineCoorTooth([0d0, 0d0, 0d0, 1d0], tmpPathCoor, outMachineCoor)        
        !call PrintMatrixByDeviceNum_Tan(tmpTransformMatrix, 6)
        deallocate(tmpPathCoor)
        deallocate(tmpTransformMatrix)
        
    end subroutine MachineFaceGrind_FGetFaceToothMachineCoorAtAFaceR_TAN

    ! FGetFaceToothMachineCoorList - ���ɼӹ�·���б�
    subroutine MachineFaceGrind_FGetFaceToothMachineCoorList_TAN(this, InDepth, outCoorList, InLambda)
        implicit none
        type(MachineFaceGrind_TAN), intent(in) :: this
        real, intent(in) :: InDepth
        real, intent(in), optional :: InLambda
        type(vector_array_real), intent(out) :: outCoorList        
        real, pointer :: tmpRList(:)
        real, allocatable :: tmpMachineCoor(:)
        integer :: i, tmpRCount        
        allocate(tmpMachineCoor(4))        
        !call FGenDataByIncre_Tan(this%FaceRRange(2), this%FaceRRange(1), this%RIncre, tmpRList)
        !ֱ����ֱ�߲岹�������м��
        call BuildArithmeticListAndCreatSpace_Tan(this%FaceRRange(2), this%FaceRRange(1), 2, tmpRList)
        tmpRCount = size(tmpRList)        
        call outCoorList%init(4, tmpRCount)        
        do i = 1, tmpRCount
            call this%FGetFaceToothMachineCoorAtAFaceR(-tmpRList(i), this%FaceGearHBase + InDepth, tmpMachineCoor, InLambda)
            call outCoorList%push_back(tmpMachineCoor)
        end do        
        call outCoorList%shrink_to_fit()        
        deallocate(tmpMachineCoor)
        deallocate(tmpRList)        
    end subroutine MachineFaceGrind_FGetFaceToothMachineCoorList_TAN
    
    subroutine GenGearGrindNCCoor_TAN(InMachineObj, InDepth, OutNCPointList, InLambda)
        implicit none
        class(MachineFaceGrind_TAN), intent(in) :: InMachineObj
        real:: InDepth        
        type(vector_array_real), intent(out) :: OutNCPointList
        real, intent(in), optional :: InLambda
        real,allocatable :: tmpCoor(:)
        type(vector_array_real), allocatable:: GearGrindNCCoor(:)
        allocate(GearGrindNCCoor(3))
        allocate(tmpCoor(4))
        ! �����𵶴���
        call MachineFaceGrind_FGetFaceToothMachineCoorList_TAN(InMachineObj, InDepth, GearGrindNCCoor(2), InLambda)
        tmpCoor = GearGrindNCCoor(2)%data(:,1)
        tmpCoor(3) = tmpCoor(3) + InDepth+5!Z���𵶸߶�5mm
        call GearGrindNCCoor(1)%init(4,1)
        call GearGrindNCCoor(1)%push_back(tmpCoor)
        ! �����˵�����
        call GearGrindNCCoor(3)%init(4,2)
        tmpCoor= GearGrindNCCoor(2)%data(:,GearGrindNCCoor(2)%size)
        tmpCoor(3)= tmpCoor(3)+ InDepth + 5!Z���𵶸߶�5mm
        call GearGrindNCCoor(3)%push_back(tmpCoor)
        call GearGrindNCCoor(3)%push_back(GearGrindNCCoor(1)%data(:,1))
        ! �������������б�
        call FConvertOneWayPointToOneWayList_TAN(GearGrindNCCoor, OutNCPointList)
        deallocate(tmpCoor)
        deallocate(GearGrindNCCoor)
        return
    end subroutine GenGearGrindNCCoor_TAN
    
    subroutine GenGearGrindNCCodeToFile_TAN(InMachineObj,InInitDepth,InTargeDepth,InDepthIncr,InGrindSpeed,InFeedSpeed,InRotC,InWormN,InFaceGearZ,filePath,InLambda)
        implicit none
        class(MachineFaceGrind_TAN), intent(in) :: InMachineObj
        real, intent(in) :: InInitDepth, InDepthIncr, InTargeDepth
        real:: InGrindSpeed!ɰ��ת��
        real:: InFeedSpeed!�����ٶ�
        real::InRotC!C���ʼ�Ƕ�
        real::InWormN!�ϸ˳���
        real::InFaceGearZ!����ֳ���
        character(len=*), intent(in) :: filePath
        real, intent(in), optional :: InLambda
        real,pointer:: tmpDepthList(:)        
        type(vector_array_real),allocatable:: tmpNCPointTable(:)
        type(vector_array_real):: tmpNCPointList
        integer::tmpDepthCount,i
        ! �趨ת�ٺ�ͷ�ļ�
        open(unit=600, file=filePath)
        write(600,*) 'G94 G90'  ! ���õ�λΪ����
        write(600,*) "F"//num_to_str(int(abs(InGrindSpeed))) !�����ٶ�
        !�趨���ӳ��֣����
        write(600,*) 'EGOFS(C)'!�رյ��ӳ��ֹ���
        write(600,*) 'EDDEL(C)'!ɾ�����ӳ��ֹ���
        !ת��C�Ե���ʼλ��
        write(600,*) 'G01 C'//num_to_str((abs(InRotC)),3) !ת��C�Ե���ʼλ��
        !ת��B��Ϊ0
        write(600,*) 'G01 B0' !ת��B��Ϊ0
        write(600,*) 'EGDEF(C,B,0)'   !�½���C����B��A��ͬ��    ����CΪ�����ᣬB��AΪ�����ᣬ����1��0��ʾ������ֵ��ʵ��ֵ
        write(600,*) 'EGON(C,"FINE",B,'//num_to_str(abs(InWormN),3)//','//num_to_str(abs(InFaceGearZ),3)//')' !������ӳ��ֹ���  FINEΪ����ͬ��ģʽ
        !������ת
        write(600,*) "M3 S"//num_to_str(int(abs(InGrindSpeed)),3) !������ת
        !�����ٶ�        
        close(600)                
        ! ��������б�
        tmpDepthCount=ceiling(abs(InTargeDepth-InInitDepth)/abs(InDepthIncr))
        if (tmpDepthCount<1) then
            tmpDepthCount=1
        end if
        allocate(tmpNCPointTable(tmpDepthCount+2))
        call BuildArithmeticListAndCreatSpace_Tan(InInitDepth,InTargeDepth,tmpDepthCount,tmpDepthList)        
        do i=1,tmpDepthCount
            call GenGearGrindNCCoor_TAN(InMachineObj, tmpDepthList(i), tmpNCPointTable(i+1), InLambda)
        end do
        !A��н��ʶ
        call tmpNCPointTable(1)%init(5,2)
        call tmpNCPointTable(1)%push_back(tmpNCPointTable(2)%data(:,1))!��λ��
        call tmpNCPointTable(1)%push_back(tmpNCPointTable(2)%data(:,1))
        tmpNCPointTable(1)%data(1:3,tmpNCPointTable(1)%size)=[AAxisClampSign,AAxisClampSign,AAxisClampSign]
        !A����ɱ�ʶ
        call tmpNCPointTable(tmpDepthCount+2)%init(5,1)
        call tmpNCPointTable(tmpDepthCount+2)%push_back(tmpNCPointTable(tmpDepthCount+1)%data(:,tmpNCPointTable(tmpDepthCount+1)%size))
        call FConvertOneWayPointToOneWayList_TAN(tmpNCPointTable, tmpNCPointList)
        call ExportNCCode6AxisToFile_TAN(tmpNCPointList,[1,1,1,0,0,0],filePath,1)
        open(unit=600, file=filePath,position='append')
        write(600,*) 'M5' !����ֹͣ
        !�趨���ӳ��֣����        
        write(600,*) 'EGOFS(C)'!�رյ��ӳ��ֹ���
        write(600,*) 'EDDEL(C)'!ɾ�����ӳ��ֹ���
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
