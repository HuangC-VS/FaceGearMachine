!===============================================================================
! Worm Gear Machining System - Fortran Conversion
! Converted from Mathematica notebook for CNC machine tool control
! 
! This module contains coordinate transformations, NC code generation,
! and machine tool control functions for worm gear manufacturing.
!===============================================================================

module worm_machining
    implicit none
    
    ! Precision parameters
    integer, parameter :: dp = selected_real_kind(15, 307)
    integer, parameter :: sp = selected_real_kind(6, 37)
    
    ! Constants
    real(dp), parameter :: PI = 3.141592653589793238462643383279502884197_dp
    real(dp), parameter :: DEG_TO_RAD = PI / 180.0_dp
    real(dp), parameter :: RAD_TO_DEG = 180.0_dp / PI
    
    ! Machine parameters structure
    type :: machine_params
        real(dp) :: deltaab, deltaac, Ypw, Ycw, zbd
        real(dp) :: RaHeightOffset, WormXOffset, WormYOffset
        real(dp) :: WormXFixOffset, WormZFixOffset, WormOAUZ
        real(dp) :: MachineUYOffset, MachineUZOffset
    end type machine_params
    
    ! Worm object parameters
    type :: worm_params
        real(dp) :: Dwa, Tw, S, TMeanToW
        real(dp) :: DeltaDepthForCylinda, OverCutLengthForCylinda
    end type worm_params
    
    ! Roller object parameters
    type :: roller_params
        real(dp) :: Da, Sa, Tg
        real(dp) :: Sg, Dg, alphan, HgForWormTooth, HgForRootClear
    end type roller_params
    
    ! 4D vector type
    type :: vector4d
        real(dp) :: x, y, z, w
    end type vector4d
    
    ! 4x4 transformation matrix
    type :: matrix4x4
        real(dp) :: m(4, 4)
    end type matrix4x4
    
    ! Point list type
    type :: point_list
        real(dp), allocatable :: points(:, :)
        integer :: n_points
    end type point_list
    
contains

!===============================================================================
! Coordinate Transformation Functions
!===============================================================================

! CRtransform - 4D coordinate transformation matrix
! Converts from old coordinate system to new coordinate system
! Parameters: plane (xy/yz/zx), rotation angle, translation (c,d,e)
function cr_transform(plane, theta, c, d, e) result(transform_matrix)
    character(len=2), intent(in) :: plane
    real(dp), intent(in) :: theta, c, d, e
    type(matrix4x4) :: transform_matrix
    real(dp) :: cos_theta, sin_theta
    
    ! Initialize as identity matrix
    transform_matrix%m = 0.0_dp
    transform_matrix%m(1,1) = 1.0_dp
    transform_matrix%m(2,2) = 1.0_dp
    transform_matrix%m(3,3) = 1.0_dp
    transform_matrix%m(4,4) = 1.0_dp
    
    cos_theta = cos(theta)
    sin_theta = sin(theta)
    
    select case(plane)
    case('xy')
        transform_matrix%m(1,1) = cos_theta
        transform_matrix%m(2,2) = cos_theta
        transform_matrix%m(1,2) = sin_theta
        transform_matrix%m(2,1) = -sin_theta
    case('yz')
        transform_matrix%m(2,2) = cos_theta
        transform_matrix%m(3,3) = cos_theta
        transform_matrix%m(2,3) = sin_theta
        transform_matrix%m(3,2) = -sin_theta
    case('zx')
        transform_matrix%m(1,1) = cos_theta
        transform_matrix%m(3,3) = cos_theta
        transform_matrix%m(3,1) = sin_theta
        transform_matrix%m(1,3) = -sin_theta
    end select
    
    ! Set translation components
    transform_matrix%m(1,4) = c
    transform_matrix%m(2,4) = d
    transform_matrix%m(3,4) = e
end function cr_transform

! 4D cross product
function cross4d(v1, v2) result(cross_result)
    type(vector4d), intent(in) :: v1, v2
    type(vector4d) :: cross_result
    
    cross_result%x = v1%y * v2%z - v1%z * v2%y
    cross_result%y = v1%z * v2%x - v1%x * v2%z
    cross_result%z = v1%x * v2%y - v1%y * v2%x
    cross_result%w = 0.0_dp
end function cross4d

! Matrix-vector multiplication for 4x4 matrix and 4D vector
function mat4x4_vec4_mult(matrix, vector) result(result_vec)
    type(matrix4x4), intent(in) :: matrix
    type(vector4d), intent(in) :: vector
    type(vector4d) :: result_vec
    
    result_vec%x = matrix%m(1,1)*vector%x + matrix%m(1,2)*vector%y + &
                   matrix%m(1,3)*vector%z + matrix%m(1,4)*vector%w
    result_vec%y = matrix%m(2,1)*vector%x + matrix%m(2,2)*vector%y + &
                   matrix%m(2,3)*vector%z + matrix%m(2,4)*vector%w
    result_vec%z = matrix%m(3,1)*vector%x + matrix%m(3,2)*vector%y + &
                   matrix%m(3,3)*vector%z + matrix%m(3,4)*vector%w
    result_vec%w = matrix%m(4,1)*vector%x + matrix%m(4,2)*vector%y + &
                   matrix%m(4,3)*vector%z + matrix%m(4,4)*vector%w
end function mat4x4_vec4_mult

! Matrix multiplication for 4x4 matrices
function mat4x4_mult(m1, m2) result(result_matrix)
    type(matrix4x4), intent(in) :: m1, m2
    type(matrix4x4) :: result_matrix
    integer :: i, j, k
    
    result_matrix%m = 0.0_dp
    do i = 1, 4
        do j = 1, 4
            do k = 1, 4
                result_matrix%m(i,j) = result_matrix%m(i,j) + m1%m(i,k) * m2%m(k,j)
            end do
        end do
    end do
end function mat4x4_mult

! Matrix inverse for 4x4 matrices (simplified for transformation matrices)
function mat4x4_inverse(matrix) result(inverse_matrix)
    type(matrix4x4), intent(in) :: matrix
    type(matrix4x4) :: inverse_matrix
    real(dp) :: det, inv_det
    
    ! For transformation matrices, we can use the special structure
    ! This is a simplified version - for general matrices, use full inversion
    inverse_matrix%m = 0.0_dp
    
    ! Rotation part (transpose)
    inverse_matrix%m(1,1) = matrix%m(1,1)
    inverse_matrix%m(1,2) = matrix%m(2,1)
    inverse_matrix%m(1,3) = matrix%m(3,1)
    inverse_matrix%m(2,1) = matrix%m(1,2)
    inverse_matrix%m(2,2) = matrix%m(2,2)
    inverse_matrix%m(2,3) = matrix%m(3,2)
    inverse_matrix%m(3,1) = matrix%m(1,3)
    inverse_matrix%m(3,2) = matrix%m(2,3)
    inverse_matrix%m(3,3) = matrix%m(3,3)
    
    ! Translation part
    inverse_matrix%m(1,4) = -(inverse_matrix%m(1,1)*matrix%m(1,4) + &
                              inverse_matrix%m(1,2)*matrix%m(2,4) + &
                              inverse_matrix%m(1,3)*matrix%m(3,4))
    inverse_matrix%m(2,4) = -(inverse_matrix%m(2,1)*matrix%m(1,4) + &
                              inverse_matrix%m(2,2)*matrix%m(2,4) + &
                              inverse_matrix%m(2,3)*matrix%m(3,4))
    inverse_matrix%m(3,4) = -(inverse_matrix%m(3,1)*matrix%m(1,4) + &
                              inverse_matrix%m(3,2)*matrix%m(2,4) + &
                              inverse_matrix%m(3,3)*matrix%m(3,4))
    
    inverse_matrix%m(4,4) = 1.0_dp
end function mat4x4_inverse

!===============================================================================
! Utility Functions
!===============================================================================

! Generate value list (equivalent to GenValueList)
function gen_value_list(start_val, end_val, num_values) result(value_array)
    real(dp), intent(in) :: start_val, end_val
    integer, intent(in) :: num_values
    real(dp), allocatable :: value_array(:)
    integer :: i
    real(dp) :: step
    
    allocate(value_array(num_values))
    
    if (num_values == 1) then
        value_array(1) = start_val
    else
        step = (end_val - start_val) / real(num_values - 1, dp)
        do i = 1, num_values
            value_array(i) = start_val + real(i - 1, dp) * step
        end do
    end if
end function gen_value_list

! Normalize vector
function normalize_vector(vec) result(norm_vec)
    type(vector4d), intent(in) :: vec
    type(vector4d) :: norm_vec
    real(dp) :: magnitude
    
    magnitude = sqrt(vec%x**2 + vec%y**2 + vec%z**2 + vec%w**2)
    
    if (magnitude > 1.0e-12_dp) then
        norm_vec%x = vec%x / magnitude
        norm_vec%y = vec%y / magnitude
        norm_vec%z = vec%z / magnitude
        norm_vec%w = vec%w / magnitude
    else
        norm_vec = vec
    end if
end function normalize_vector

!===============================================================================
! Machine Tool Coordinate System Functions
!===============================================================================

! Initialize machine parameters
subroutine init_machine_params(machine, worm, roller)
    type(machine_params), intent(out) :: machine
    type(worm_params), intent(out) :: worm
    type(roller_params), intent(out) :: roller
    
    ! Machine parameters (from the notebook)
    machine%deltaab = -0.5_dp
    machine%deltaac = 29.315_dp
    machine%Ypw = -247.5_dp
    machine%Ycw = -196.165_dp
    machine%zbd = 1068.443_dp
    
    machine%RaHeightOffset = -205.0_dp
    machine%WormXOffset = 0.0_dp
    machine%WormYOffset = 138.0_dp
    
    machine%WormXFixOffset = machine%deltaab
    machine%WormZFixOffset = -138.0_dp  ! -TMeanToW
    machine%WormOAUZ = machine%deltaac - (machine%Ypw - machine%Ycw) - roller%Tg/2.0_dp
    
    machine%MachineUYOffset = machine%Ycw + machine%deltaac
    machine%MachineUZOffset = machine%zbd - machine%deltaab
    
    ! Worm parameters
    worm%Dwa = 250.0_dp  ! Example values - should be set from actual data
    worm%Tw = 42.0_dp
    worm%S = 41.0_dp
    worm%TMeanToW = 138.0_dp
    worm%DeltaDepthForCylinda = 0.02_dp
    worm%OverCutLengthForCylinda = 2.0_dp
    
    ! Roller parameters
    roller%Da = 160.0_dp
    roller%Sa = 1.3_dp
    roller%Tg = 45.0_dp
    roller%Sg = 1.3_dp
    roller%Dg = 160.0_dp
    roller%alphan = 20.0_dp * DEG_TO_RAD
    roller%HgForWormTooth = 1.0_dp
    roller%HgForRootClear = 1.2_dp
end subroutine init_machine_params

! Worm coordinate transformation functions
function mmwuz_smw(worm_z_fix_offset) result(transform_matrix)
    real(dp), intent(in) :: worm_z_fix_offset
    type(matrix4x4) :: transform_matrix
    
    transform_matrix = cr_transform('xy', 0.0_dp, 0.0_dp, 0.0_dp, worm_z_fix_offset)
end function mmwuz_smw

function mmwr_smwuz(worm_uz, worm_x_fix_offset) result(transform_matrix)
    real(dp), intent(in) :: worm_uz, worm_x_fix_offset
    type(matrix4x4) :: transform_matrix
    
    transform_matrix = cr_transform('xy', 0.0_dp, 0.0_dp, -worm_x_fix_offset, worm_uz)
end function mmwr_smwuz

function mmwr_smw0(rot_a) result(transform_matrix)
    real(dp), intent(in) :: rot_a
    type(matrix4x4) :: transform_matrix
    
    transform_matrix = cr_transform('zx', -rot_a, 0.0_dp, 0.0_dp, 0.0_dp)
end function mmwr_smw0

function mmr_smw0(worm_oaux, worm_oauy, worm_oauz) result(transform_matrix)
    real(dp), intent(in) :: worm_oaux, worm_oauy, worm_oauz
    type(matrix4x4) :: transform_matrix
    
    transform_matrix = cr_transform('xy', 0.0_dp, worm_oaux, worm_oauy, worm_oauz)
end function mmr_smw0

! Main coordinate transformation from roller to worm system
function mmr_smw(rot_a, worm_oaux, worm_oauy, worm_uz, worm_x_fix_offset, &
                 worm_z_fix_offset, worm_oauz) result(transform_matrix)
    real(dp), intent(in) :: rot_a, worm_oaux, worm_oauy, worm_uz
    real(dp), intent(in) :: worm_x_fix_offset, worm_z_fix_offset, worm_oauz
    type(matrix4x4) :: transform_matrix
    type(matrix4x4) :: m1, m2, m3, m4
    
    m1 = mmr_smw0(worm_oaux, worm_oauy, worm_oauz)
    m2 = mat4x4_inverse(mmwr_smw0(rot_a))
    m3 = mmwr_smwuz(worm_uz, worm_x_fix_offset)
    m4 = mmwuz_smw(worm_z_fix_offset)
    
    transform_matrix = mat4x4_mult(mat4x4_mult(mat4x4_mult(m1, m2), m3), m4)
end function mmr_smw

! Inverse transformation from worm to roller system
function mmw_smr(rot_a, worm_oaux, worm_oauy, worm_uz, worm_x_fix_offset, &
                 worm_z_fix_offset, worm_oauz) result(transform_matrix)
    real(dp), intent(in) :: rot_a, worm_oaux, worm_oauy, worm_uz
    real(dp), intent(in) :: worm_x_fix_offset, worm_z_fix_offset, worm_oauz
    type(matrix4x4) :: transform_matrix
    
    transform_matrix = mat4x4_inverse(mmr_smw(rot_a, worm_oaux, worm_oauy, worm_uz, &
                                              worm_x_fix_offset, worm_z_fix_offset, worm_oauz))
end function mmw_smr

!===============================================================================
! NC Code Generation Functions
!===============================================================================

! Generate NC code for a single point
function gen_nc_code_by_point(point, axes) result(nc_code)
    type(vector4d), intent(in) :: point
    integer, intent(in) :: axes(3)  ! Which axes to include (X=1, Y=2, Z=3)
    character(len=100) :: nc_code
    character(len=20) :: x_str, y_str, z_str
    
    write(x_str, '(F10.3)') point%x
    write(y_str, '(F10.3)') point%y
    write(z_str, '(F10.3)') point%z
    
    nc_code = 'G01'
    if (axes(1) == 1) nc_code = trim(nc_code) // ' X' // trim(adjustl(x_str))
    if (axes(2) == 1) nc_code = trim(nc_code) // ' Y' // trim(adjustl(y_str))
    if (axes(3) == 1) nc_code = trim(nc_code) // ' Z' // trim(adjustl(z_str))
end function gen_nc_code_by_point

! Generate NC code for rotation angle
function gen_nc_code_rotation(angle_deg) result(nc_code)
    real(dp), intent(in) :: angle_deg
    character(len=50) :: nc_code
    character(len=20) :: angle_str
    
    write(angle_str, '(F10.3)') angle_deg
    nc_code = 'G01 A' // trim(adjustl(angle_str))
end function gen_nc_code_rotation

!===============================================================================
! Point Generation and Processing
!===============================================================================

! Convert point table to one-way return list
function convert_one_way_point_to_return_list(point_table) result(point_list)
    real(dp), intent(in) :: point_table(:, :)
    real(dp), allocatable :: point_list(:, :)
    integer :: n_rows, n_cols, i, j, k
    
    n_rows = size(point_table, 1)
    n_cols = size(point_table, 2)
    
    ! Allocate for forward and return path
    allocate(point_list(2 * n_rows * n_cols, 4))
    
    k = 1
    ! Forward path
    do i = 1, n_rows
        do j = 1, n_cols
            point_list(k, :) = point_table(i, j, :)
            k = k + 1
        end do
    end do
    
    ! Return path (reverse order)
    do i = n_rows, 1, -1
        do j = n_cols, 1, -1
            point_list(k, :) = point_table(i, j, :)
            k = k + 1
        end do
    end do
end function convert_one_way_point_to_return_list

!===============================================================================
! File I/O Functions
!===============================================================================

! Export point list to file
subroutine export_point_list(filename, points)
    character(len=*), intent(in) :: filename
    real(dp), intent(in) :: points(:, :)
    integer :: i, unit_num, iostat
    
    open(newunit=unit_num, file=filename, status='replace', iostat=iostat)
    if (iostat /= 0) then
        write(*,*) 'Error opening file: ', filename
        return
    end if
    
    do i = 1, size(points, 1)
        write(unit_num, '(4F15.6)') points(i, :)
    end do
    
    close(unit_num)
    write(*,*) 'Exported point list to: ', filename
end subroutine export_point_list

! Export NC code list to file
subroutine export_nc_code_list(filename, nc_codes)
    character(len=*), intent(in) :: filename
    character(len=*), intent(in) :: nc_codes(:)
    integer :: i, unit_num, iostat
    
    open(newunit=unit_num, file=filename, status='replace', iostat=iostat)
    if (iostat /= 0) then
        write(*,*) 'Error opening file: ', filename
        return
    end if
    
    do i = 1, size(nc_codes)
        write(unit_num, '(A)') trim(nc_codes(i))
    end do
    
    close(unit_num)
    write(*,*) 'Exported NC code list to: ', filename
end subroutine export_nc_code_list

end module worm_machining
