module TAN_MachineModify
    use vector_array_module
    implicit none    
    ! 机床基本参数结构体 (原MachineBase_TAN)
    type :: MachineBase_TAN
        real :: ypw = -247.5d0           ! 滚轮基准位置
        real :: ycw = -196.165d0         ! 砂轮基准位置
        real :: zbd = 1068.443d0         ! 轴向基准位置
        real :: transsp = 0d0            ! 传动参数
        real :: xbc = 0.068d0            ! X轴偏置
        real :: t = 60d0                 ! 厚度参数T
        real :: tf = 57d0                ! 厚度参数Tf
        real :: deltaac = 0.48d0         ! AC方向偏差
        real :: deltaab = -0.5d0         ! AB方向偏差
    contains
        procedure :: init => machineBaseInitialize
    end type MachineBase_TAN
    
    ! 外圆修整参数结构体
    type :: MachineModify_TAN
        ! 虚拟齿轮有效的x坐标最大值        
        real :: ra = 51d0                    
        ! 安全坐标
        real :: safeUX = 0d0
        real :: safeUYNegative = 0d0
        real :: safeUYPositive = 0d0
        real :: safeUZ = 0d0        
        ! 固定偏置量
        real :: wormXFixOffset = 0d0
        real :: wormZFixOffset = 0d0
        real :: wormOAUZ = 0d0
        
    contains
        procedure :: init => machineModifyInitialize
    end type MachineModify_TAN

contains
    
    ! 初始化机床基本参数
    subroutine machineBaseInitialize(this, inYpw, inYcw, inZbd, inTranssp, inXbc, inT, inTf, inDeltaac, inDeltaab)
        implicit none
        class(MachineBase_TAN), intent(inout) :: this
        real, intent(in) :: inYpw, inYcw, inZbd, inTranssp, inXbc
        real, intent(in) :: inT, inTf, inDeltaac, inDeltaab
        
        this%ypw = inYpw
        this%ycw = inYcw
        this%zbd = inZbd
        this%transsp = inTranssp
        this%xbc = inXbc
        this%t = inT
        this%tf = inTf
        this%deltaac = inDeltaac
        this%deltaab = inDeltaab
    end subroutine machineBaseInitialize
    
    ! 初始化外圆修整参数
    subroutine machineModifyInitialize(this, inRa)
        implicit none
        class(MachineModify_TAN), intent(inout) :: this
        real, intent(in) :: inRa        
        this%ra = inRa
    end subroutine machineModifyInitialize

    ! 将单向点变成首尾相连 - FConvertOneWayPointToDoubleWayList函数 (模块内函数)
    subroutine FConvertOneWayPointToDoubleWayList_TAN(inPointTable, outPointList)
        implicit none
        type(vector_array_real), intent(in) :: inPointTable(:)  ! InPointTable_ 输入点表数组
        type(vector_array_real), intent(inout) :: outPointList  ! 输出点列表
        
        integer :: numRows, numCols, i, j
        real, allocatable :: tmpPoint(:)
        
        ! 获取行数
        numRows = size(inPointTable)
        
        ! 清空输出列表
        call outPointList%clear()
        
        do i = 1, numRows
            ! 获取当前行的列数
            numCols = inPointTable(i)%size
            
            if (mod(i, 2) == 1) then
                ! 奇数行：正序
                do j = 1, numCols
                    !tmpPoint = inPointTable(i)%get(j)
                    call outPointList%push_back(inPointTable(i)%data(:,j))
                end do
            else
                ! 偶数行：倒序
                do j = numCols, 1, -1
                    !tmpPoint = inPointTable(i)%get(j)
                    call outPointList%push_back(inPointTable(i)%data(:,j))
                end do
            end if
        end do        
    end subroutine FConvertOneWayPointToDoubleWayList_TAN

    ! FGenNCCodeByPointList函数 - 对应Mathematica中的同名函数 (模块内函数)
    subroutine FGenNCCodeByPointList_TAN(inPointList, inMoveAxisList, outNCCodeList)
        implicit none
        type(vector_array_real), intent(in) :: inPointList      ! InPointList_ 输入点列表
        integer, intent(in) :: inMoveAxisList(3)                ! InMoveAxisList_ 运动轴
        character(len=100), allocatable, intent(out) :: outNCCodeList(:)
        
        integer :: numPoints, i
        character(len=20) :: xStr, yStr, zStr
        real, allocatable :: tmpPoint(:)
        
        ! 获取点数
        numPoints = inPointList%size
        
        ! 分配输出数组
        allocate(outNCCodeList(numPoints))
        
        do i = 1, numPoints
            outNCCodeList(i) = "G01"
            
            ! 获取当前点
            tmpPoint = inPointList%get(i)
            
            ! If[InMoveAxisList[[1]]==1," X"<>ToString[InPointList[[i,1]]],""]
            if (inMoveAxisList(1) == 1) then
                write(xStr, '(F10.3)') tmpPoint(1)
                outNCCodeList(i) = trim(outNCCodeList(i)) // " X" // trim(adjustl(xStr))
            end if
            
            ! If[InMoveAxisList[[2]]==1," Y"<>ToString[InPointList[[i,2]]],""]
            if (inMoveAxisList(2) == 1) then
                write(yStr, '(F10.3)') tmpPoint(2)
                outNCCodeList(i) = trim(outNCCodeList(i)) // " Y" // trim(adjustl(yStr))
            end if
            
            ! If[InMoveAxisList[[3]]==1," Z"<>ToString[InPointList[[i,3]]],""]
            if (inMoveAxisList(3) == 1) then
                write(zStr, '(F10.3)') tmpPoint(3)
                outNCCodeList(i) = trim(outNCCodeList(i)) // " Z" // trim(adjustl(zStr))
            end if
        end do
        
    end subroutine FGenNCCodeByPointList_TAN

end module TAN_MachineModify