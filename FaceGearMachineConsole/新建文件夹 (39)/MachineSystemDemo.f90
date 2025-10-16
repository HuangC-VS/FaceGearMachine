program MachineSystemDemo
    use TAN_MachineSystem
    use TAN_MachineRoller
    use TAN_MachineWorm  
    use TAN_MachineModify
    use TAN_MachineModifyExCircle
    implicit none
    
    ! 声明变量 - 对应Mathematica中的对象
    type(MachineRoller_TAN) :: rollerGeometryObj           ! 对应RollerGeometryObj
    type(MachineWorm_TAN) :: wormObj                       ! 对应WormObj
    type(MachineBase_TAN) :: machineObj                    ! 对应MachineObj
    type(MachineModify_TAN) :: machineModifyExternalObj    ! 对应MachineModifyExternalObj
    type(MachineModifyExCircle_TAN) :: machineModifyExCircleObj  ! 外圆修整计算对象
    
    ! 加工滚轮对象
    type(MachineRoller_TAN) :: rollerObjForWorm            ! 对应RollerObjForWorm
    type(MachineRoller_TAN) :: rollerObjForExternal        ! 对应RollerObjForExternal
    
    ! 轨迹数据
    real, allocatable :: trajectoryTable(:,:,:)           ! 对应WormCylinderModifyCoorTable
    integer :: numCuts, numEdges
    
    ! NC代码
    character(len=100), allocatable :: ncCodeList(:)      ! 对应WormCylinderNCCodeList
    integer :: numNCCodes
    
    ! 其他参数
    real :: hf1Mmn
    integer :: i, j
    
    write(6,*) '=== 机床系统演示程序 ==='
    write(6,*) '对应Mathematica文档中的外圆轮廓加工'
    write(6,*)
    
    ! 设置参数
    hf1Mmn = 4d0  ! hf1*mmn/.par1 = 4
    
    ! 1. 创建机床系统 (对应Mathematica文档中的对象定义部分)
    write(6,*) '1. 创建机床系统对象...'
    call createMachineSystem(rollerGeometryObj, wormObj, machineObj, machineModifyExternalObj, machineModifyExCircleObj)
    
    ! 输出基本参数
    write(6,*) '   滚轮参数:'
    write(6,'(A,F8.3)') '     Sg = ', rollerGeometryObj%sg
    write(6,'(A,F8.1)') '     Dg = ', rollerGeometryObj%dg
    write(6,'(A,F8.4)') '     alphan = ', rollerGeometryObj%alphan, ' (弧度)'
    write(6,'(A,F8.1)') '     Tg = ', rollerGeometryObj%tg
    
    write(6,*) '   蜗杆参数:'
    write(6,'(A,F8.2)') '     Dwa0 = ', wormObj%dwa0
    write(6,'(A,F8.1)') '     Dwa = ', wormObj%dwa
    write(6,'(A,F8.1)') '     Tw = ', wormObj%tw
    write(6,'(A,F8.1)') '     TMeanToW = ', wormObj%tMeanToW
    
    write(6,*) '   外圆修整计算参数:'
    write(6,'(A,F8.1)') '     wormXOffset = ', machineModifyExCircleObj%wormXOffset
    write(6,'(A,F8.1)') '     wormYOffset = ', machineModifyExCircleObj%wormYOffset
    write(6,'(A,F8.1)') '     raHeightOffset = ', machineModifyExCircleObj%raHeightOffset
    write(6,'(A,F8.1)') '     uYFix = ', machineModifyExCircleObj%uYFix
    write(6,'(A,F8.1)') '     uZFix = ', machineModifyExCircleObj%uZFix
    write(6,*)
    
    ! 2. 生成滚轮对象 (对应Mathematica中的FGetRollerObj调用)
    write(6,*) '2. 生成实际加工滚轮对象...'
    call generateRollerObjects(rollerGeometryObj, hf1Mmn, rollerObjForWorm, rollerObjForExternal)
    
    write(6,*) '   蜗杆加工滚轮 (RollerObjForWorm):'
    write(6,'(A,F8.1)') '     Da = ', rollerObjForWorm%da
    write(6,'(A,F8.1)') '     Ra = ', rollerObjForWorm%ra
    write(6,'(A,F8.1)') '     Ha = ', rollerObjForWorm%ha
    write(6,'(A,F8.5)') '     Sa = ', rollerObjForWorm%sa
    write(6,'(A,F8.5)') '     Sm = ', rollerObjForWorm%sm
    write(6,'(A,F8.1)') '     Rm = ', rollerObjForWorm%rm
    
    write(6,*) '   外圆加工滚轮 (RollerObjForExternal):'
    write(6,'(A,F8.1)') '     Da = ', rollerObjForExternal%da
    write(6,'(A,F8.1)') '     Ra = ', rollerObjForExternal%ra
    write(6,'(A,F8.1)') '     Ha = ', rollerObjForExternal%ha
    write(6,'(A,F8.5)') '     Sa = ', rollerObjForExternal%sa
    write(6,'(A,F8.5)') '     Sm = ', rollerObjForExternal%sm
    write(6,'(A,F8.1)') '     Rm = ', rollerObjForExternal%rm
    write(6,*)
    
    ! 3. 生成外圆修整轨迹 (对应Mathematica中的轨迹生成部分)
    write(6,*) '3. 生成外圆修整轨迹...'
    call generateCylinderModifyTrajectory(wormObj, rollerObjForExternal, machineModifyExCircleObj, &
                                          trajectoryTable, numCuts, numEdges)
    
    write(6,'(A,I0)') '   切削次数: ', numCuts
    write(6,'(A,I0)') '   边界点数: ', numEdges
    
    ! 输出部分轨迹点
    write(6,*) '   前几个轨迹点 (X, Y, Z, W):'
    do i = 1, min(3, numCuts)
        do j = 1, numEdges
            write(6,'(A,I0,A,I0,A,4F10.3)') '     [', i, ',', j, '] = ', trajectoryTable(:, i, j)
        end do
    end do
    write(6,*)
    
    ! 4. 生成NC代码 (对应Mathematica中的数控代码生成)
    write(6,*) '4. 生成NC代码...'
    call generateNCCode(trajectoryTable, numCuts, numEdges, machineModifyExternalObj, ncCodeList, numNCCodes)
    
    write(6,'(A,I0)') '   生成NC代码行数: ', numNCCodes
    write(6,*) '   前几行NC代码:'
    do i = 1, min(10, numNCCodes)
        write(6,'(A,I3,A,A)') '     [', i, '] ', trim(ncCodeList(i))
    end do
    write(6,*)
    
    ! 5. 输出总结信息
    write(6,*) '=== 加工轨迹生成完成 ==='
    write(6,'(A,I0,A)') '共生成 ', numNCCodes, ' 行NC代码'
    write(6,'(A,I0,A,I0,A)') '轨迹包含 ', numCuts, ' 个切削层，每层 ', numEdges, ' 个边界点'
    
    ! 清理内存
    if (allocated(trajectoryTable)) deallocate(trajectoryTable)
    if (allocated(ncCodeList)) deallocate(ncCodeList)
    
    write(6,*) '程序执行完成。'

end program MachineSystemDemo