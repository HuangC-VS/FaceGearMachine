module TAN_WormEndFace
    use TAN_BasicFunction
    use TAN_NumericAlgebra
    use TAN_FaceWorm
    use TAN_FaceRoller
    implicit none
    
    ! 机床修整外部对象参数
    type :: MachineModifyExternal_Tan
        real :: UYFix = -225.0
        real :: UZFix = 1068.443
        real :: WormXOffset = -74.0
        real :: WormYOffset = 138.0
        real :: RaHeightOffset = 131.0
        real :: Ra = 51.0
        real :: SafeUX = 0.0
        real :: SafeUYNegative = -64.0
        real :: SafeUYPositive = -110.0
        real :: SafeUZ = 862.363
        real :: WormXFixOffset = -0.5
        real :: WormZFixOffset = -138.0
        real :: WormOAUZ = 29.315
        real :: MachineUYOffset = -195.685
        real :: MachineUZOffset = 1068.943
    end type MachineModifyExternal_Tan
    
    ! 蜗杆对象参数
    type :: WormObj_Tan
        real :: Dwa0 = 250.16
        real :: Dwa = 250.0
        real :: Tw = 42.0
        real :: S = 41.0
        real :: TMeanToW = 138.0
        real :: DeltaDepthForCylinda = 0.02
        real :: OverCutLengthForCylinda = 2.0
        real, allocatable :: InvExternalOffsetBase(:)  ! 改为allocatable
        
    contains
        procedure :: init_worm_obj => init_worm_obj_proc
        procedure :: cleanup_worm_obj => cleanup_worm_obj_proc
    end type WormObj_Tan
    
    ! 滚轮端面坐标和方向
    type :: RollerFaceCoord_Tan
        real :: coord(4)      ! 坐标点 [x, y, z, 1]
        real :: direction(4)  ! 方向向量 [dx, dy, dz, 0]
    end type RollerFaceCoord_Tan

contains

    ! 初始化蜗杆对象
    subroutine init_worm_obj_proc(this)
        implicit none
        class(WormObj_Tan), intent(inout) :: this
        
        ! 分配并初始化数组
        if (.not. allocated(this%InvExternalOffsetBase)) then
            allocate(this%InvExternalOffsetBase(2))
            this%InvExternalOffsetBase = [-74.0, -115.5]
        end if
    end subroutine init_worm_obj_proc
    
    ! 清理蜗杆对象
    subroutine cleanup_worm_obj_proc(this)
        implicit none
        class(WormObj_Tan), intent(inout) :: this
        
        if (allocated(this%InvExternalOffsetBase)) then
            deallocate(this%InvExternalOffsetBase)
        end if
    end subroutine cleanup_worm_obj_proc

    ! 蜗杆理论模型运动坐标系到蜗杆机床运动坐标系的坐标变换矩阵
    subroutine mmwuzSmw_matrix(WormZFixOffset, matrix)
        implicit none
        real, intent(in) :: WormZFixOffset
        real, intent(out) :: matrix(4,4)
        
        matrix = 0.0
        matrix(1,1) = 1.0
        matrix(2,2) = 1.0
        matrix(3,3) = 1.0
        matrix(4,4) = 1.0
        matrix(3,4) = WormZFixOffset
    end subroutine mmwuzSmw_matrix

    ! 蜗杆平移坐标系到蜗杆转动坐标系坐标变换
    subroutine mmwrSmwuz_matrix(WormUZ, WormXFixOffset, matrix)
        implicit none
        real, intent(in) :: WormUZ, WormXFixOffset
        real, intent(out) :: matrix(4,4)
        
        matrix = 0.0
        matrix(1,1) = 1.0
        matrix(2,2) = 1.0
        matrix(3,3) = 1.0
        matrix(4,4) = 1.0
        matrix(1,4) = -WormXFixOffset
        matrix(3,4) = WormUZ
    end subroutine mmwrSmwuz_matrix

    ! 蜗杆转动坐标系变换
    subroutine mmwrSmwr0_matrix(RotA, matrix)
        implicit none
        real, intent(in) :: RotA
        real, intent(out) :: matrix(4,4)
        
        matrix = 0.0
        matrix(1,1) = cos(-RotA)
        matrix(1,3) = -sin(-RotA)
        matrix(2,2) = 1.0
        matrix(3,1) = sin(-RotA)
        matrix(3,3) = cos(-RotA)
        matrix(4,4) = 1.0
    end subroutine mmwrSmwr0_matrix

    ! 蜗杆旋转中心点到滚轮坐标系偏置量
    subroutine mmrSmwr0_matrix(WormOAUX, WormOAUY, WormOAUZ, matrix)
        implicit none
        real, intent(in) :: WormOAUX, WormOAUY, WormOAUZ
        real, intent(out) :: matrix(4,4)
        
        matrix = 0.0
        matrix(1,1) = 1.0
        matrix(2,2) = 1.0
        matrix(3,3) = 1.0
        matrix(4,4) = 1.0
        matrix(1,4) = WormOAUX
        matrix(2,4) = WormOAUY
        matrix(3,4) = WormOAUZ
    end subroutine mmrSmwr0_matrix

    ! 从蜗杆坐标系到滚轮坐标系的完整坐标变换
    subroutine mmrSmw_matrix(RotA, WormOAUX, WormOAUY, WormUZ, &
                           WormXFixOffset, WormZFixOffset, WormOAUZ, matrix)
        implicit none
        real, intent(in) :: RotA, WormOAUX, WormOAUY, WormUZ
        real, intent(in) :: WormXFixOffset, WormZFixOffset, WormOAUZ
        real, intent(out) :: matrix(4,4)
        
        real, allocatable :: mat1(:,:), mat2(:,:), mat3(:,:), mat4(:,:)  ! 改为allocatable
        real, allocatable :: temp1(:,:), temp2(:,:), temp3(:,:)           ! 改为allocatable
        
        ! 分配矩阵空间
        allocate(mat1(4,4), mat2(4,4), mat3(4,4), mat4(4,4))
        allocate(temp1(4,4), temp2(4,4), temp3(4,4))
        
        ! 构建各个变换矩阵
        call mmrSmwr0_matrix(WormOAUX, WormOAUY, WormOAUZ, mat1)
        call mmwrSmwr0_matrix(RotA, mat2)
        call mmwrSmwuz_matrix(WormUZ, WormXFixOffset, mat3)
        call mmwuzSmw_matrix(WormZFixOffset, mat4)
        
        ! 矩阵乘法链
        call matrix_multiply_4x4(mat1, mat2, temp1)
        call matrix_multiply_4x4(temp1, mat3, temp2)
        call matrix_multiply_4x4(temp2, mat4, matrix)
        
        ! 清理临时矩阵
        deallocate(mat1, mat2, mat3, mat4)
        deallocate(temp1, temp2, temp3)
    end subroutine mmrSmw_matrix

    ! 4x4矩阵乘法
    subroutine matrix_multiply_4x4(A, B, C)
        implicit none
        real, intent(in) :: A(4,4), B(4,4)
        real, intent(out) :: C(4,4)
        integer :: i, j, k
        
        C = 0.0
        do i = 1, 4
            do j = 1, 4
                do k = 1, 4
                    C(i,j) = C(i,j) + A(i,k) * B(k,j)
                end do
            end do
        end do
    end subroutine matrix_multiply_4x4

    ! 根据所需向量求解A轴转角
    function FGetRotA(Wtx, Wtz, Rtx, Rtz) result(RotA)
        implicit none
        real, intent(in) :: Wtx, Wtz, Rtx, Rtz
        real :: RotA
        real :: numerator, denominator
        real, allocatable :: terms(:)  ! 改为allocatable
        
        allocate(terms(5))
        
        numerator = Rtx * Wtx + Rtz * Wtz
        denominator = sqrt((Rtx**2 * Wtx**2) + (Rtz**2 * Wtx**2) + &
                          (Rtx**2 * Wtz**2) + (Rtz**2 * Wtz**2))
        
        terms(1) = Rtx * Rtz * Wtx**2 / sqrt((Rtx**2 + Rtz**2) * (Wtx**2 + Wtz**2))
        terms(2) = -Rtx**2 * Wtx * Wtz / sqrt((Rtx**2 + Rtz**2) * (Wtx**2 + Wtz**2))
        terms(3) = Rtz**2 * Wtx * Wtz / sqrt((Rtx**2 + Rtz**2) * (Wtx**2 + Wtz**2))
        terms(4) = -Rtx * Rtz * Wtz**2 / sqrt((Rtx**2 + Rtz**2) * (Wtx**2 + Wtz**2))
        terms(5) = sum(terms(1:4))
        
        RotA = atan2(terms(5) / numerator, numerator / denominator)
        
        deallocate(terms)
    end function FGetRotA

    ! 根据滚轮坐标系点与蜗杆坐标系点重合求WormOAUX, WormUZ值
    subroutine FGetOAUXUZExternal(Wx, Wz, Rx, Rz, RotA, &
                                WormXFixOffset, WormZFixOffset, WormOAUZ, &
                                WormOAUX, WormUZ)
        implicit none
        real, intent(in) :: Wx, Wz, Rx, Rz, RotA
        real, intent(in) :: WormXFixOffset, WormZFixOffset, WormOAUZ
        real, intent(out) :: WormOAUX, WormUZ
        real, allocatable :: trig_values(:)  ! 改为allocatable存储三角函数值
        
        allocate(trig_values(4))  ! [cos_RotA, sin_RotA, sec_RotA, tan_RotA]
        
        trig_values(1) = cos(RotA)     ! cos_RotA
        trig_values(2) = sin(RotA)     ! sin_RotA
        trig_values(3) = 1.0 / trig_values(1)  ! sec_RotA
        trig_values(4) = tan(RotA)     ! tan_RotA
        
        WormOAUX = Rx + (WormXFixOffset - Wx) * trig_values(3) + &
                   (Rz - WormOAUZ) * trig_values(4)
        
        WormUZ = -trig_values(3) * (-Rz + WormOAUZ + &
                 (WormZFixOffset + Wz) * trig_values(1) + &
                 (-WormXFixOffset + Wx) * trig_values(2))
        
        deallocate(trig_values)
    end subroutine FGetOAUXUZExternal

    ! 获取机床坐标
    subroutine FGetMachineCoorExternal(Wx, Wz, Rx, Rz, RotA, &
                                     MachineModifyObj, MachineCoor)
        implicit none
        real, intent(in) :: Wx, Wz, Rx, Rz, RotA
        type(MachineModifyExternal_Tan), intent(in) :: MachineModifyObj
        real, intent(out) :: MachineCoor(4)
        real, allocatable :: tmpOffset(:)  ! 改为allocatable
        
        allocate(tmpOffset(2))
        
        call FGetOAUXUZExternal(Wx, Wz, Rx, Rz, RotA, &
                              MachineModifyObj%WormXFixOffset, &
                              MachineModifyObj%WormZFixOffset, &
                              MachineModifyObj%WormOAUZ, &
                              tmpOffset(1), tmpOffset(2))
        
        ! 确定各运动轴坐标，而不是绝对坐标
        MachineCoor(1) = 0.0  ! X轴
        MachineCoor(2) = tmpOffset(2) + MachineModifyObj%MachineUYOffset  ! Y轴
        MachineCoor(3) = tmpOffset(1) + MachineModifyObj%MachineUZOffset  ! Z轴
        MachineCoor(4) = 1.0
        
        deallocate(tmpOffset)
    end subroutine FGetMachineCoorExternal

    ! 初始化滚轮端面坐标和方向
    subroutine init_roller_face_coords(RollerObj, RollerPositiveFace, RollerNegativeFace)
        implicit none
        type(FaceRoller_Tan), intent(in) :: RollerObj
        type(RollerFaceCoord_Tan), intent(out) :: RollerPositiveFace, RollerNegativeFace
        real :: alpha_n
        
        alpha_n = 20.0 * 3.14159265 / 180.0  ! 20度压力角
        
        ! 滚轮Z正向面点和方向
        RollerPositiveFace%coord = [-80.0, 0.0, 0.65, 1.0]
        RollerPositiveFace%direction = [1.0, 0.0, tan(alpha_n), 0.0]
        
        ! 滚轮Z负向面点和方向
        RollerNegativeFace%coord = [-80.0, 0.0, -0.65, 1.0]
        RollerNegativeFace%direction = [1.0, 0.0, -tan(alpha_n), 0.0]
    end subroutine init_roller_face_coords

    ! 生成蜗杆端面加工坐标序列
    subroutine generate_worm_end_face_coords(WormObj, MachineModifyObj, &
                                           RollerFaceCoord, WormEndDirect, &
                                           IsPositiveFace, CoordList, Count)
        implicit none
        type(WormObj_Tan), intent(in) :: WormObj
        type(MachineModifyExternal_Tan), intent(in) :: MachineModifyObj
        type(RollerFaceCoord_Tan), intent(in) :: RollerFaceCoord
        real, intent(in) :: WormEndDirect(4)
        logical, intent(in) :: IsPositiveFace
        real, allocatable, intent(out) :: CoordList(:,:)
        integer, intent(out) :: Count
        
        integer :: WormZPointCount, i, j, coord_index
        real, allocatable :: WormXLim(:), WormEndZList(:)  ! 改为allocatable
        real :: z_start, z_end, z_step, WormEndRotA
        real, allocatable :: MachineCoor(:)  ! 改为allocatable
        
        ! 分配工作数组
        allocate(WormXLim(2))
        allocate(MachineCoor(4))
        
        ! 计算Z向点数
        WormZPointCount = ceiling(((WormObj%Tw - WormObj%S) / 2.0) / &
                                WormObj%DeltaDepthForCylinda) + 1
        
        ! 计算X向限制
        WormXLim(1) = WormObj%Dwa / 2.0 + WormObj%OverCutLengthForCylinda
        WormXLim(2) = WormObj%Dwa / 2.0 - (MachineModifyObj%Ra - 120.476)  ! 简化计算
        
        ! 生成Z坐标序列
        allocate(WormEndZList(WormZPointCount-1))
        if (IsPositiveFace) then
            z_start = WormObj%Tw / 2.0
            z_end = WormObj%S / 2.0
            WormEndRotA = -20.0 * 3.14159265 / 180.0  ! -20度
        else
            z_start = -WormObj%Tw / 2.0
            z_end = -WormObj%S / 2.0
            WormEndRotA = 20.0 * 3.14159265 / 180.0   ! 20度
        end if
        
        z_step = (z_end - z_start) / (WormZPointCount - 1)
        do i = 2, WormZPointCount
            WormEndZList(i-1) = z_start + (i-1) * z_step
        end do
        
        ! 分配坐标列表空间
        Count = (WormZPointCount-1) * 2 * 2 - 1  ! 往返路径点数
        allocate(CoordList(4, Count))
        
        coord_index = 1
        ! 生成往返加工路径
        do i = 1, WormZPointCount-1
            do j = 1, 2
                call FGetMachineCoorExternal(WormXLim(j), WormEndZList(i), &
                                           RollerFaceCoord%coord(1), &
                                           RollerFaceCoord%coord(3), &
                                           WormEndRotA, MachineModifyObj, &
                                           MachineCoor)
                CoordList(:, coord_index) = MachineCoor
                coord_index = coord_index + 1
            end do
        end do
        
        ! 清理临时数组
        deallocate(WormXLim, WormEndZList, MachineCoor)
    end subroutine generate_worm_end_face_coords

    ! 生成单个点的G代码
    function FGenNCCodeByPoint(point, axes_mask) result(nc_code)
        implicit none
        real, intent(in) :: point(4)
        integer, intent(in) :: axes_mask(3)  ! [X, Y, Z] 轴使能掩码
        character(len=100) :: nc_code  ! 增加长度以防溢出
        character(len=20), allocatable :: temp_strs(:)  ! 改为allocatable
        
        allocate(temp_strs(3))
        
        nc_code = 'G01'
        
        if (axes_mask(1) == 1) then
            write(temp_strs(1), '(F0.3)') point(1)
            nc_code = trim(nc_code) // ' X' // trim(temp_strs(1))
        end if
        if (axes_mask(2) == 1) then
            write(temp_strs(2), '(F0.3)') point(2)
            nc_code = trim(nc_code) // ' Y' // trim(temp_strs(2))
        end if
        if (axes_mask(3) == 1) then
            write(temp_strs(3), '(F0.3)') point(3)
            nc_code = trim(nc_code) // ' Z' // trim(temp_strs(3))
        end if
        
        deallocate(temp_strs)
    end function FGenNCCodeByPoint

    ! 生成蜗杆端面数控代码
    subroutine generate_worm_end_face_nc_code(WormObj, MachineModifyObj, &
                                            output_path, IsPositiveFace)
        implicit none
        type(WormObj_Tan), intent(inout) :: WormObj  ! 改为inout以便初始化
        type(MachineModifyExternal_Tan), intent(in) :: MachineModifyObj
        character(len=*), intent(in) :: output_path
        logical, intent(in) :: IsPositiveFace
        
        type(RollerFaceCoord_Tan) :: RollerFaceCoord
        real :: WormEndDirect(4) = [1.0, 0.0, 0.0, 0.0]
        real, allocatable :: CoordList(:,:)
        character(len=100), allocatable :: NCCodeList(:)  ! 改为allocatable
        integer :: Count, i, unit_num, total_lines
        real :: RotA_degrees
        character(len=20) :: RotA_str, filename
        character(len=100), allocatable :: SafePoints(:)  ! 改为allocatable
        
        ! 初始化蜗杆对象
        call WormObj%init_worm_obj()
        
        ! 分配安全点数组
        allocate(SafePoints(3))
        
        ! 初始化滚轮端面坐标
        if (IsPositiveFace) then
            RollerFaceCoord%coord = [-80.0, 0.0, -0.65, 1.0]
            RollerFaceCoord%direction = [1.0, 0.0, -tan(20.0 * 3.14159265 / 180.0), 0.0]
            RotA_degrees = -20.0
            filename = 'WormFaceNCCodeList2.txt'
            SafePoints(1) = 'G00 Z862.363'
            SafePoints(2) = 'G00 Y-64.'
        else
            RollerFaceCoord%coord = [-80.0, 0.0, 0.65, 1.0]
            RollerFaceCoord%direction = [1.0, 0.0, tan(20.0 * 3.14159265 / 180.0), 0.0]
            RotA_degrees = 20.0
            filename = 'WormFaceNCCodeList1.txt'
            SafePoints(1) = 'G00 Z862.363'
            SafePoints(2) = 'G00 Y-110.'
        end if
        
        ! 生成坐标列表
        call generate_worm_end_face_coords(WormObj, MachineModifyObj, &
                                         RollerFaceCoord, WormEndDirect, &
                                         IsPositiveFace, CoordList, Count)
        
        ! 分配数控代码列表
        total_lines = Count + 4  ! 额外的安全点和A轴代码
        allocate(NCCodeList(total_lines))
        
        ! 添加安全点和A轴转角
        NCCodeList(1) = SafePoints(1)
        NCCodeList(2) = SafePoints(2)
        
        write(RotA_str, '(I0)') int(RotA_degrees)
        NCCodeList(3) = 'G01 A' // trim(RotA_str)
        NCCodeList(4) = FGenNCCodeByPoint(CoordList(:,1), [0, 1, 1])
        
        ! 生成加工路径代码
        do i = 1, Count
            NCCodeList(i+4) = FGenNCCodeByPoint(CoordList(:,i), [0, 1, 1])
        end do
        
        ! 输出到文件
        open(newunit=unit_num, file=trim(output_path)//trim(filename), &
             status='replace')
        do i = 1, total_lines
            write(unit_num, '(A)') trim(NCCodeList(i))
        end do
        close(unit_num)
        
        ! 清理内存
        deallocate(CoordList, NCCodeList, SafePoints)
    end subroutine generate_worm_end_face_nc_code
    
    ! 主处理程序：生成蜗杆两端面数控代码
    subroutine process_worm_end_faces(WormObj, MachineModifyObj, output_path)
        implicit none
        type(WormObj_Tan), intent(inout) :: WormObj
        type(MachineModifyExternal_Tan), intent(in) :: MachineModifyObj
        character(len=*), intent(in) :: output_path
        
        write(*,*) '开始生成蜗杆端面数控代码...'
        
        ! 生成Z负向端面代码
        write(*,*) '生成Z负向端面代码...'
        call generate_worm_end_face_nc_code(WormObj, MachineModifyObj, &
                                          output_path, .false.)
        
        ! 生成Z正向端面代码
        write(*,*) '生成Z正向端面代码...'
        call generate_worm_end_face_nc_code(WormObj, MachineModifyObj, &
                                          output_path, .true.)
        
        write(*,*) '蜗杆端面数控代码生成完成！'
    end subroutine process_worm_end_faces

end module TAN_WormEndFace