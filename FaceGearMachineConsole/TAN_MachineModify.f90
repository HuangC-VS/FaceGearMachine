module TAN_MachineModify
    use vector_array_module
    use TAN_BasicCoef  ! 添加使用TAN_BasicCoef模块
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
        !退刀坐标
        real,allocatable :: RetractCoor(:)  ! 刀具放平的退刀坐标
        ! 固定偏置量
        real :: wormXFixOffset = 0d0      ! 对应Mathematica中的MachineObj["deltaab"]
        real :: wormZFixOffset = 0d0      ! 对应-WormObj["TMeanToW"]
        real :: wormOAUZ = 0d0            ! 对应MachineObj["deltaac"]-(MachineObj["Ypw"]-MachineObj["Ycw"])-RollerObjForExternal["Tg"]/2
        
        ! 两端面加工相关参数 (对应Mathematica中的新增参数)
        real :: machineUYOffset = 0d0     ! 对应MachineObj["Ycw"]+MachineObj["deltaac"]
        real :: machineUZOffset = 0d0     ! 对应MachineObj["zbd"]-MachineObj["deltaab"]
        real::  UYFix=0d0          ! 滚轮坐标系到机床坐标系Y轴固定偏置
        real::  UZFix=0d0          ! 滚轮坐标系到机床坐标系Z轴固定偏置
        type(MachineBase_TAN),pointer::BasePtr
    contains
        procedure :: init => machineModifyInitialize
        procedure :: destroy => machineModify_Destroy_TAN
        procedure :: FGetOAUXUZExternal => FGetOAUXUZExternal_TAN
        procedure :: FGetMachineCoorExternal => FGetMachineCoorExternal_TAN
        procedure :: mmwSmr => MachineModify_mmwSmr_TAN
        procedure :: mmwSmrByMachineCoor => MachineModify_mmwSmrByMachineCoor_TAN
        !! NC代码输出过程
        !procedure :: ExportNCCode3AxisToFile => ExportNCCode3AxisToFile_TAN
        !procedure :: ExportNCCode3AxisToDevice => ExportNCCode3AxisToDevice_TAN
        !procedure :: ExportNCCode6AxisToFile => ExportNCCode6AxisToFile_TAN
        !procedure :: ExportNCCode6AxisToDevice => ExportNCCode6AxisToDevice_TAN
        final:: machineModify_AutoDestroy_TAN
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
    
    ! 合并后的初始化函数 - 同时支持外圆修整和两端面加工参数初始化
    subroutine machineModifyInitialize(this, machineObj, wormObj, rollerObjForExternal, inRa)
        use TAN_MachineWorm
        use TAN_FaceRoller  ! 更新：使用合并后的TAN_FaceRoller模块
        implicit none
        class(MachineModify_TAN), intent(inout) :: this
        type(MachineBase_TAN), intent(in),target :: machineObj
        type(MachineWorm_TAN), intent(in) :: wormObj
        type(FaceRoller_Tan), intent(in) :: rollerObjForExternal  ! 更新：使用合并后的FaceRoller_Tan类型
        real, intent(in), optional :: inRa                  ! ra参数现在是可选的
        if (allocated(this%RetractCoor) ) then
            deallocate(this%RetractCoor)
        end if
        allocate(this%RetractCoor(5))

        ! 如果提供了ra参数，则设置它；否则使用默认值
        if (present(inRa)) then
            this%ra = inRa
        end if
        
        ! 初始化两端面加工相关参数 (对应Mathematica文档中的参数设置)
        ! MachineModifyExternalObj["WormXFixOffset"]=MachineObj["deltaab"]
        this%wormXFixOffset = machineObj%deltaab
        
        ! MachineModifyExternalObj["WormZFixOffset"]=-WormObj["TMeanToW"]
        this%wormZFixOffset = -wormObj%tMeanToW
        
        ! MachineModifyExternalObj["WormOAUZ"]=MachineObj["deltaac"]-(MachineObj["Ypw"]-MachineObj["Ycw"])-RollerObjForExternal["Tg"]/2
        this%wormOAUZ = machineObj%deltaac - (machineObj%ypw - machineObj%ycw) - rollerObjForExternal%tg/2d0
        
        ! MachineModifyExternalObj["MachineUYOffset"]=MachineObj["Ycw"]+MachineObj["deltaac"]
        this%machineUYOffset = machineObj%ycw + machineObj%deltaac
        
        ! MachineModifyExternalObj["MachineUZOffset"]=MachineObj["zbd"]-MachineObj["deltaab"]
        this%machineUZOffset = machineObj%zbd - machineObj%deltaab
        this%UYFix= machineObj%ypw + rollerObjForExternal%tg/2
        this%UZFix= machineObj%zbd
        !write(6,*) [ this%WormXFixOffset, this%WormZFixOffset, this%WormOAUZ]
        !计算退刀坐标
        call FGetMachineCoorExternal_TAN(this,wormObj%Dwa0/2d0+2.0 , 0.0, -rollerObjForExternal%Dg/2d0, 0.0,0.0, this%RetractCoor)
        this%RetractCoor(4:5)=0d0
        this%BasePtr=>machineObj
    end subroutine machineModifyInitialize
    subroutine machineModify_Destroy_TAN(this)
        implicit none
        class(MachineModify_TAN), intent(inout) :: this
        if (allocated(this%RetractCoor)) then
            deallocate(this%RetractCoor)
        end if
    end subroutine machineModify_Destroy_TAN
    subroutine machineModify_AutoDestroy_TAN(this)
        implicit none
        type(MachineModify_TAN), intent(inout) :: this
        call this%destroy()
    end subroutine machineModify_AutoDestroy_TAN

    ! FGetOAUXUZExternal函数 - 对应Mathematica中的同名函数
    ! 根据滚轮坐标系点与蜗杆坐标系点重合求WormOAUX，WormUZ值
    subroutine FGetOAUXUZExternal_TAN(this, wx, wz, rx, rz, rotA, wormOAUX, wormUZ)
        implicit none
        class(MachineModify_TAN), intent(in) :: this
        real, intent(in) :: wx, wz           ! 蜗杆坐标系点坐标
        real, intent(in) :: rx, rz           ! 滚轮坐标系点坐标
        real, intent(in) :: rotA             ! A轴转角(弧度)
        real, intent(out) :: wormOAUX, wormUZ ! 输出偏置量        
        real :: cosRotA, sinRotA, secRotA, tanRotA        
        ! 计算三角函数值
        cosRotA = cos(rotA)
        sinRotA = sin(rotA)
        secRotA = 1d0 / cosRotA
        tanRotA = sinRotA / cosRotA        
        ! 对应Mathematica公式:
        ! {Rx+(WormXFixOffset-Wx) Sec[RotA]+(Rz-WormOAUZ) Tan[RotA],
        !  -Sec[RotA] (-Rz+WormOAUZ+(WormZFixOffset+Wz) Cos[RotA]+(-WormXFixOffset+Wx) Sin[RotA])}
        wormOAUX = rx + (this%wormXFixOffset - wx) * secRotA + (rz - this%wormOAUZ) * tanRotA        
        wormUZ = -secRotA * (-rz + this%wormOAUZ + (this%wormZFixOffset + wz) * cosRotA + &

                           (-this%wormXFixOffset + wx) * sinRotA)
        
    end subroutine FGetOAUXUZExternal_TAN

    ! FGetMachineCoorExternal函数 - 对应Mathematica中的同名函数
    ! 获取机床坐标系中的坐标
    subroutine FGetMachineCoorExternal_TAN(this, wx, wz, rx, rz, rotA, machineCoordinates)
        implicit none
        class(MachineModify_TAN), intent(in) :: this
        real, intent(in) :: wx, wz           ! 蜗杆坐标系点坐标
        real, intent(in) :: rx, rz           ! 滚轮坐标系点坐标
        real, intent(in) :: rotA             ! A轴转角(弧度)
        real, intent(out) :: machineCoordinates(4) ! 输出机床坐标系坐标 [X, Y, Z, W]        
        real :: tmpWormOAUX, tmpWormUZ        
        ! 获取偏置量
        call this%FGetOAUXUZExternal(wx, wz, rx, rz, rotA, tmpWormOAUX, tmpWormUZ)        
        ! 对应Mathematica中的逻辑:
        ! tmpMachineCoor={0,tmpOffset[[2]]+InMachineModifyExternalObj["MachineUYOffset"],tmpOffset[[1]]+InMachineModifyExternalObj["MachineUZOffset"],1}
        ! 确定各运动轴坐标，而不是绝对坐标
        machineCoordinates(1) = 0d0  ! X轴坐标固定为0
        machineCoordinates(2) = tmpWormUZ + this%machineUYOffset    ! Y轴坐标
        machineCoordinates(3) = tmpWormOAUX + this%machineUZOffset  ! Z轴坐标
        machineCoordinates(4) = 1d0  ! 齐次坐标        
    end subroutine FGetMachineCoorExternal_TAN

    ! 将单向点变成首尾相连 - FConvertOneWayPointToOneWayList函数 (模块内函数)
    ! 对应Mathematica中的FConvertOneWayPointToOneWayList函数
    subroutine FConvertOneWayPointToOneWayList_TAN(inPointTable, outPointList)
        implicit none
        type(vector_array_real), intent(in) :: inPointTable(:)  ! InPointTable_ 输入点表数组
        type(vector_array_real), intent(inout) :: outPointList  ! 输出点列表
        
        integer :: tmpTotalPointCount, tmpIndexStart, tmpIndexEnd, i, j,numRows
        real, allocatable :: tmpPoint(:)
        ! 获取总行数
        numRows = size(inPointTable)
        !初始化        
        ! 计算总点数
        tmpTotalPointCount = 0
        do i = 1, numRows
            tmpTotalPointCount = tmpTotalPointCount + inPointTable(i)%size
        end do  
        call outPointList%init(inPointTable(1)%elem_len,tmpTotalPointCount)  
        ! 复制所有点到输出列表
        tmpIndexStart = 0
        tmpIndexEnd = 0
        do i = 1, numRows
            tmpIndexStart = tmpIndexEnd + 1
            tmpIndexEnd = tmpIndexStart + inPointTable(i)%size - 1            
            ! 将当前行的所有点添加到输出列表
            do j = 1, inPointTable(i)%size
                call outPointList%push_back(inPointTable(i)%data(:,j))
            end do
        end do
        call outPointList%shrink_to_fit()
    end subroutine FConvertOneWayPointToOneWayList_TAN

    ! 将单向点变成首尾相连 - FConvertOneWayPointToDoubleWayList函数 (模块内函数)
    subroutine FConvertOneWayPointToDoubleWayList_TAN(inPointTable, outPointList,InOptDoubleStarRowIndex)
        implicit none
        type(vector_array_real), intent(in) :: inPointTable(:)  ! InPointTable_ 输入点表数组
        type(vector_array_real), intent(inout) :: outPointList  ! 输出点列表
        integer, intent(in), optional :: InOptDoubleStarRowIndex  ! 可选参数，起始行索引（默认1）
        integer :: tmpTotalPointCount
        integer :: numRows, numCols, i, j,TmpNumRowsStartIndex
        real, allocatable :: tmpPoint(:)        
        ! 获取行数
        numRows = size(inPointTable)
        !初始化
        ! 计算总点数
        tmpTotalPointCount = 0        
        do i = 1, numRows
            tmpTotalPointCount = tmpTotalPointCount + inPointTable(i)%size
        end do  
        call outPointList%init(inPointTable(1)%elem_len,tmpTotalPointCount)
        if (present(InOptDoubleStarRowIndex)) then
            ! 如果提供了起始行索引，则从该行开始进行往返处理
            TmpNumRowsStartIndex = InOptDoubleStarRowIndex
        else
            TmpNumRowsStartIndex = 1
        end if
        do i = 1, TmpNumRowsStartIndex-1
            ! 先添加前面的行，保持不变
            do j = 1, inPointTable(i)%size
                call outPointList%push_back(inPointTable(i)%data(:,j))
            end do
        end do
        do i = TmpNumRowsStartIndex, numRows
            ! 获取当前行的列数
            numCols = inPointTable(i)%size            
            if (mod(i - TmpNumRowsStartIndex + 1, 2) == 1) then
                ! 奇数行：正序
                do j = 1, numCols
                    call outPointList%push_back(inPointTable(i)%data(:,j))
                end do
            else
                ! 偶数行：倒序
                do j = numCols, 1, -1
                    call outPointList%push_back(inPointTable(i)%data(:,j))
                end do
            end if
        end do
        !call outPointList%shrink_to_fit()
    end subroutine FConvertOneWayPointToDoubleWayList_TAN

    ! FGenNCCodeByPointList函数 - 对应Mathematica中的同名函数 (模块内函数)
    subroutine FGenNCCodeByPointList3Axies_TAN(inPointList, inMoveAxisList, outNCCodeList)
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
        
    end subroutine FGenNCCodeByPointList3Axies_TAN

    ! FGenNCCodeByPoint6Aixes函数 - 对应Mathematica中的同名函数 (模块内函数)
    ! 输出单个点对应的6轴数控代码
    subroutine FGenNCCodeByPoint6Aixes_TAN(inPoint, inMoveAxisList,tmpString) 
        implicit none
        real, intent(in) :: inPoint(:)                      ! InPoint_ 输入点坐标(至少6个元素)
        integer, intent(in) :: inMoveAxisList(6)            ! InMoveAxisList_ 运动轴标志
        character(len=100) :: tmpString                      ! 返回的NC代码字符串
        
        character(len=20) :: xStr, yStr, zStr, aStr, bStr, cStr
        
        tmpString = "G01"
        
        ! X轴
        if (inMoveAxisList(1) == 1) then
            write(xStr, '(F10.3)') inPoint(1)
            tmpString = trim(tmpString) // " X" // trim(adjustl(xStr))
        end if
        
        ! Y轴  
        if (inMoveAxisList(2) == 1) then
            write(yStr, '(F10.3)') inPoint(2)
            tmpString = trim(tmpString) // " Y" // trim(adjustl(yStr))
        end if
        
        ! Z轴
        if (inMoveAxisList(3) == 1) then
            write(zStr, '(F10.3)') inPoint(3)
            tmpString = trim(tmpString) // " Z" // trim(adjustl(zStr))
        end if
        
        ! A轴 (弧度转度数，精度0.0001)
        if (inMoveAxisList(4) == 1) then
            write(aStr, '(F10.4)') inPoint(4) * Rad2Deg
            tmpString = trim(tmpString) // " A" // trim(adjustl(aStr))
        end if
        
        ! B轴 (弧度转度数，精度0.0001)
        if (inMoveAxisList(5) == 1) then
            write(bStr, '(F10.4)') inPoint(5) * Rad2Deg
            tmpString = trim(tmpString) // " B" // trim(adjustl(bStr))
        end if
        
        ! C轴 (弧度转度数，精度0.0001)
        if (inMoveAxisList(6) == 1) then
            write(cStr, '(F10.4)') inPoint(6) * Rad2Deg
            tmpString = trim(tmpString) // " C" // trim(adjustl(cStr))
        end if
        
    end subroutine FGenNCCodeByPoint6Aixes_TAN

    ! FGenNCCodeByPointList6Aixes函数 - 对应Mathematica中的同名函数 (模块内函数)
    ! 输出点列表对应的6轴数控代码文件
    subroutine FGenNCCodeByPointList6Aixes_TAN(inPointList, inMoveAxisList, outNCCodeList)
        implicit none
        type(vector_array_real), intent(in) :: inPointList      ! InPointList_ 输入点列表
        integer, intent(in) :: inMoveAxisList(6)                ! InMoveAxisList_ 运动轴标志(6轴)
        character(len=100), allocatable, intent(out) :: outNCCodeList(:)
        
        integer :: numPoints, i,j
        character(len=20) :: xStr, yStr, zStr, aStr, bStr, cStr
        real, allocatable :: tmpPoint(:)
        integer, allocatable :: tmpMoveAxis(:,:)        
        ! 获取点数
        numPoints = inPointList%size
        allocate(tmpMoveAxis(6,2))
        tmpMoveAxis=0
        ! 分配输出数组
        if (allocated(outNCCodeList)) then
            deallocate(outNCCodeList)
        end if
        allocate(outNCCodeList(numPoints))
        call FGenNCCodeByPoint6Aixes_TAN(inPointList%data(:,1), inMoveAxisList,outNCCodeList(1)) 
        do i= 2, numPoints
            !判断哪些轴需要输出            
            do j=1,inPointList%elem_len
                if (abs(inPointList%data(j,i)-inPointList%data(j,i-1)) > 1.0e-6) then
                    tmpMoveAxis(j,1) = 1!输出坐标有差异，需要输出
                else
                    tmpMoveAxis(j,1) = 0
                end if
                tmpMoveAxis(j,2) = inMoveAxisList(j)* tmpMoveAxis(j,1)
            end do
            
            
            call FGenNCCodeByPoint6Aixes_TAN(inPointList%data(:,i), tmpMoveAxis(:,2),outNCCodeList(i)) 
        end do
        deallocate(tmpMoveAxis)
        !
        !
        !do i = 1, numPoints
        !    outNCCodeList(i) = "G01"
        !    
        !    ! 获取当前点
        !    tmpPoint = inPointList%get(i)
        !    
        !    ! X轴
        !    if (inMoveAxisList(1) == 1) then
        !        write(xStr, '(F10.3)') tmpPoint(1)
        !        outNCCodeList(i) = trim(outNCCodeList(i)) // " X" // trim(adjustl(xStr))
        !    end if
        !    
        !    ! Y轴
        !    if (inMoveAxisList(2) == 1) then
        !        write(yStr, '(F10.3)') tmpPoint(2)
        !        outNCCodeList(i) = trim(outNCCodeList(i)) // " Y" // trim(adjustl(yStr))
        !    end if
        !    
        !    ! Z轴
        !    if (inMoveAxisList(3) == 1) then
        !        write(zStr, '(F10.3)') tmpPoint(3)
        !        outNCCodeList(i) = trim(outNCCodeList(i)) // " Z" // trim(adjustl(zStr))
        !    end if
        !    
        !    ! A轴 (弧度转度数，精度0.0001)
        !    if (inMoveAxisList(4) == 1) then
        !        write(aStr, '(F10.4)') tmpPoint(4) * Rad2Deg
        !        outNCCodeList(i) = trim(outNCCodeList(i)) // " A" // trim(adjustl(aStr))
        !    end if
        !    
        !    ! B轴 (弧度转度数，精度0.0001)
        !    if (inMoveAxisList(5) == 1) then
        !        write(bStr, '(F10.4)') tmpPoint(5) * Rad2Deg
        !        outNCCodeList(i) = trim(outNCCodeList(i)) // " B" // trim(adjustl(bStr))
        !    end if
        !    
        !    ! C轴 (弧度转度数，精度0.0001)
        !    if (inMoveAxisList(6) == 1) then
        !        write(cStr, '(F10.4)') tmpPoint(6) * Rad2Deg
        !        outNCCodeList(i) = trim(outNCCodeList(i)) // " C" // trim(adjustl(cStr))
        !    end if
        !end do
        return        
    end subroutine FGenNCCodeByPointList6Aixes_TAN

    ! mmwSmr函数 - 对应Mathematica中的mmwSmr函数
    ! 生成坐标变换矩阵，从蜗杆坐标系到滚轮坐标系
    subroutine MachineModify_mmwSmr_TAN(this, rotA, wormOAUX, wormOAUY, wormUZ, transformMatrix)
        implicit none
        class(MachineModify_TAN), intent(in) :: this
        real, intent(in) :: rotA              ! A轴转角(弧度)
        real, intent(in) :: wormOAUX          ! 加工坐标系Z向
        real, intent(in) :: wormOAUY          ! 加工坐标系X向
        real, intent(in) :: wormUZ            ! 加工坐标系Y向
        real, intent(out) :: transformMatrix(4,4) ! 输出4x4变换矩阵
        
        real :: cosRotA, sinRotA
        
        ! 计算三角函数值
        cosRotA = cos(rotA)
        sinRotA = sin(rotA)
        
        ! 对应Mathematica公式 mmwSmr:
        ! {{Cos[RotA],0,Sin[RotA],WormXFixOffset-WormOAUX Cos[RotA]-WormOAUZ Sin[RotA]},
        !  {0,1,0,-WormOAUY},
        !  {-Sin[RotA],0,Cos[RotA],-WormUZ-WormZFixOffset-WormOAUZ Cos[RotA]+WormOAUX Sin[RotA]},
        !  {0,0,0,1}}
        
        ! 第一行
        transformMatrix(1,1) = cosRotA
        transformMatrix(1,2) = 0d0
        transformMatrix(1,3) = sinRotA
        transformMatrix(1,4) = this%wormXFixOffset - wormOAUX * cosRotA - this%wormOAUZ * sinRotA        
        ! 第二行
        transformMatrix(2,1) = 0d0
        transformMatrix(2,2) = 1d0
        transformMatrix(2,3) = 0d0
        transformMatrix(2,4) = -wormOAUY        
        ! 第三行
        transformMatrix(3,1) = -sinRotA
        transformMatrix(3,2) = 0d0
        transformMatrix(3,3) = cosRotA
        transformMatrix(3,4) = -wormUZ - this%wormZFixOffset - this%wormOAUZ * cosRotA + wormOAUX * sinRotA        
        ! 第四行 (齐次坐标)
        transformMatrix(4,1) = 0d0
        transformMatrix(4,2) = 0d0
        transformMatrix(4,3) = 0d0
        transformMatrix(4,4) = 1d0
        
    end subroutine MachineModify_mmwSmr_TAN
    !基于加工坐标系点坐标获取变换矩阵的函数
    subroutine MachineModify_mmwSmrByMachineCoor_TAN(this,RotA,MUX,MUY,MUZ, transformMatrix)
        implicit none
        class(MachineModify_TAN), intent(in) :: this
        real, intent(in) :: RotA              ! A轴转角(弧度)
        real, intent(in) :: MUX          ! 加工坐标系X向
        real, intent(in) :: MUY          ! 加工坐标系Y向
        real, intent(in) :: MUZ          ! 加工坐标系Z向     
        real, intent(out) :: transformMatrix(4,4) ! 输出4x4变换矩阵
        ! 调用mmwSmr生成变换矩阵
        call this%mmwSmr(rotA, MUZ-this%machineUZOffset, MUX, MUY-this%machineUYOffset, transformMatrix)
        
    end subroutine MachineModify_mmwSmrByMachineCoor_TAN

    ! 辅助函数：根据所需向量求解A轴转角 (对应Mathematica中的FGetRotA函数)，已验证
    function FGetRotA(wtx, wtz, rtx, rtz) result(rotA)
    implicit none
    REAL(8), INTENT(IN) :: Rtx, Rtz, Wtx, Wtz
    REAL(8) :: rotA
    REAL(8) :: dot, cross
    
    dot = Rtx * Wtx + Rtz * Wtz
    cross = Rtz * Wtx - Rtx * Wtz
    
    ! 处理零向量情况
    IF (ABS(dot) < 1.0d-12 .AND. ABS(cross) < 1.0d-12) THEN
        rotA = 0.0d0
    ELSE
        rotA = ATAN2(cross, dot)
    END IF
    end function FGetRotA

    ! =================== NC代码输出函数 ===================
    
    !-----------------------------------------------------------------------
    ! 子程序: ExportNCCode3AxisToFile_TAN
    ! 作用: 将3轴NC代码输出到文件
    ! 参数:
    !   inPointList - 输入点列表
    !   inMoveAxisList - 运动轴标志(3轴)
    !   filePath - 输出文件路径
    !-----------------------------------------------------------------------
    subroutine ExportNCCode3AxisToFile_TAN(inPointList, inMoveAxisList, filePath)
        implicit none
        type(vector_array_real), intent(in) :: inPointList
        integer, intent(in) :: inMoveAxisList(3)
        character(len=*), intent(in) :: filePath
        
        character(len=100), allocatable :: ncCodeList(:)
        integer :: i
        
        ! 生成NC代码列表
        call FGenNCCodeByPointList3Axies_TAN(inPointList, inMoveAxisList, ncCodeList)
        
        ! 打开文件并写入
        open(unit=501, file=filePath)
        do i = 1, size(ncCodeList)
            write(501, '(A)') trim(ncCodeList(i))
        end do
        close(501)
        
        ! 释放内存
        deallocate(ncCodeList)
        
    end subroutine ExportNCCode3AxisToFile_TAN
    
    !-----------------------------------------------------------------------
    ! 子程序: ExportNCCode3AxisToDevice_TAN
    ! 作用: 将3轴NC代码输出到指定设备
    ! 参数:
    !   inPointList - 输入点列表
    !   inMoveAxisList - 运动轴标志(3轴)
    !   deviceNum - 输出设备编号
    !-----------------------------------------------------------------------
    subroutine ExportNCCode3AxisToDevice_TAN(inPointList, inMoveAxisList, deviceNum)
        implicit none
        type(vector_array_real), intent(in) :: inPointList
        integer, intent(in) :: inMoveAxisList(3)
        integer, intent(in) :: deviceNum
        
        character(len=100), allocatable :: ncCodeList(:)
        integer :: i
        
        ! 生成NC代码列表
        call FGenNCCodeByPointList3Axies_TAN(inPointList, inMoveAxisList, ncCodeList)
        
        ! 写入到设备
        do i = 1, size(ncCodeList)
            write(deviceNum, '(A)') trim(ncCodeList(i))
        end do
        
        ! 释放内存
        deallocate(ncCodeList)
        
    end subroutine ExportNCCode3AxisToDevice_TAN
    
    !-----------------------------------------------------------------------
    ! 子程序: ExportNCCode6AxisToFile_TAN
    ! 作用: 将6轴NC代码输出到文件
    ! 参数:
    !   inPointList - 输入点列表
    !   inMoveAxisList - 运动轴标志(6轴)
    !   filePath - 输出文件路径
    !-----------------------------------------------------------------------
    subroutine ExportNCCode6AxisToFile_TAN( inPointList, inMoveAxisList, filePath,IsAppend)
        implicit none
        type(vector_array_real), intent(in) :: inPointList
        integer, intent(in) :: inMoveAxisList(6)
        integer, intent(in), optional :: IsAppend!是否追加写入，默认0覆盖
        character(len=*), intent(in) :: filePath
        character(len=100), allocatable :: ncCodeList(:)
        integer :: i
        
        ! 生成NC代码列表
        call FGenNCCodeByPointList6Aixes_TAN(inPointList, inMoveAxisList, ncCodeList)
        
        ! 打开文件并写入
        if (present(IsAppend)) then
            open(unit=502, file=filePath,position='append')
        else
            open(unit=502, file=filePath)
        end if
        
        do i = 1, size(ncCodeList)
            write(502, '(A)') trim(ncCodeList(i))
        end do
        close(502)
        
        ! 释放内存
        deallocate(ncCodeList)
        
    end subroutine ExportNCCode6AxisToFile_TAN
    
    !-----------------------------------------------------------------------
    ! 子程序: ExportNCCode6AxisToDevice_TAN
    ! 作用: 将6轴NC代码输出到指定设备
    ! 参数:
    !   inPointList - 输入点列表
    !   inMoveAxisList - 运动轴标志(6轴)
    !   deviceNum - 输出设备编号
    !-----------------------------------------------------------------------
    subroutine ExportNCCode6AxisToDevice_TAN(inPointList, inMoveAxisList, deviceNum)
        implicit none
        type(vector_array_real), intent(in) :: inPointList
        integer, intent(in) :: inMoveAxisList(6)
        integer, intent(in) :: deviceNum
        
        character(len=100), allocatable :: ncCodeList(:)
        integer :: i
        
        ! 生成NC代码列表
        call FGenNCCodeByPointList6Aixes_TAN(inPointList, inMoveAxisList, ncCodeList)
        
        ! 写入到设备
        do i = 1, size(ncCodeList)
            write(deviceNum, '(A)') trim(ncCodeList(i))
        end do
        
        ! 释放内存
        deallocate(ncCodeList)
        
    end subroutine ExportNCCode6AxisToDevice_TAN

end module TAN_MachineModify