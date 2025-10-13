module TAN_MachineSystem
    use TAN_MachineRoller
    use TAN_MachineWorm
    use TAN_MachineModify
    implicit none
    
contains
    
    ! 创建完整的机床系统 - 对应Mathematica文档中的对象创建过程
    subroutine createMachineSystem(rollerGeometryObj, wormObj, machineObj, machineModifyExternalObj)
        implicit none
        type(MachineRoller_TAN), intent(out) :: rollerGeometryObj
        type(MachineWorm_TAN), intent(out) :: wormObj
        type(MachineBase_TAN), intent(out) :: machineObj
        type(MachineModify_TAN), intent(out) :: machineModifyExternalObj
        
        real :: alphanRad
        
        ! 20度转换为弧度 (alphanTooth/.par2)
        alphanRad = 20d0 * 3.14159265359d0 / 180d0
        
        ! 初始化滚轮几何参数 (对应Mathematica中的RollerGeometryObj)
        ! RollerGeometryObj=<|"Sg"->1.3,"Dg"->(160),"alphan"->(alphanTooth/.par2),
        ! "HgForWormTooth"->1,"HgForRootClear"->1.2,"Tg"->45,"Ypw"->-247.5,"zbd"->1068.443|>
        call rollerGeometryObj%init(1.3d0, 160d0, alphanRad, 1d0, 1.2d0, 45d0, -247.5d0)
        
        ! 初始化蜗杆参数 (对应Mathematica中的WormObj)
        ! WormObj=<|"Dwa0"->250.16,"Dwa"->250,"Tw"->42,"S"->41,"TMeanToW"->0,
        ! "DeltaDepthForCylinda"->0.02,"OverCutLengthForCylinda"->2,"InvExternalOffsetBase"->{0,0}|>
        call wormObj%init(250.16d0, 250d0, 42d0, 41d0, 0.02d0, 2d0)
        
        ! 初始化机床基本参数 (对应Mathematica中的MachineObj)
        ! MachineObj=<|"Ypw"->-247.5,"Ycw"->-196.165,"zbd"->1068.443,"TRANSSP"->0,
        ! "Xbc"->0.068,"T"->60,"Tf"->57,"deltaac"->0.48,"deltaab"->-0.5|>
        call machineObj%init(-247.5d0, -196.165d0, 1068.443d0, 0d0, 0.068d0, 60d0, 57d0, 0.48d0, -0.5d0)
        
        ! 计算蜗杆中心距离: WormObj["TMeanToW"]=MachineObj["Tf"]+MachineObj["T"]+WormObj["Tw"]/2
        call wormObj%calculateTMeanToW(machineObj%tf, machineObj%t)
        
        ! 初始化外圆修整参数 (对应Mathematica中的MachineModifyExternalObj)
        ! 初始化时Ra取da1/2/.par2，UYFix和UZFix后续设置
        call machineModifyExternalObj%init(51d0, 0d0, 0d0)
        
        ! 设置UYFix和UZFix
        ! MachineModifyExternalObj["UYFix"]=MachineObj["Ypw"]+RollerObjForExternal["Tg"]/2
        ! MachineModifyExternalObj["UZFix"]=MachineObj["zbd"]
        machineModifyExternalObj%uYFix = machineObj%ypw + rollerGeometryObj%tg/2d0
        machineModifyExternalObj%uZFix = machineObj%zbd
        
    end subroutine createMachineSystem
    
    ! 生成滚轮对象 - 对应Mathematica中的FGetRollerObj调用
    subroutine generateRollerObjects(rollerGeometryObj, hf1Mmn, rollerObjForWorm, rollerObjForExternal)
        implicit none
        type(MachineRoller_TAN), intent(in) :: rollerGeometryObj
        real, intent(in) :: hf1Mmn  ! hf1*mmn/.par1
        type(MachineRoller_TAN), intent(out) :: rollerObjForWorm, rollerObjForExternal
        
        ! RollerObjForWorm=FGetRollerObj[RollerGeometryObj,RollerGeometryObj["HgForWormTooth"],hf1*mmn/.par1]
        call rollerGeometryObj%FGetRollerObj(rollerGeometryObj%hgForWormTooth, hf1Mmn, rollerObjForWorm)
        
        ! RollerObjForExternal=FGetRollerObj[RollerGeometryObj,0,hf1*mmn/.par1]
        call rollerGeometryObj%FGetRollerObj(0d0, hf1Mmn, rollerObjForExternal)
        
    end subroutine generateRollerObjects
    
    ! 生成外圆修整轨迹 - 对应Mathematica中的轨迹生成部分
    subroutine generateCylinderModifyTrajectory(wormObj, rollerObjForExternal, machineModifyExternalObj, &
                                                 trajectoryTable, numCuts, numEdges)
        implicit none
        type(MachineWorm_TAN), intent(in) :: wormObj
        type(MachineRoller_TAN), intent(in) :: rollerObjForExternal
        type(MachineModify_TAN), intent(in) :: machineModifyExternalObj
        integer, intent(out) :: numCuts, numEdges
        real, allocatable, intent(out) :: trajectoryTable(:,:,:)
        
        integer :: cutNumber, i, j
        real, allocatable :: daList(:), cutSwZEdgeLim(:)
        real, allocatable :: machineCoords(:)
        
        ! CutNumber=Round[(WormObj["Dwa0"]-2*WormObj["DeltaDepthForCylinda"]-WormObj["Dwa"])/2/WormObj["DeltaDepthForCylinda"]]+1
        cutNumber = nint((wormObj%dwa0 - 2*wormObj%deltaDepthForCylinda - wormObj%dwa) / &
                         (2*wormObj%deltaDepthForCylinda)) + 1
        
        ! CutSwZEdgeLim={-WormObj["Tw"]/2-WormObj["OverCutLengthForCylinda"]-RollerGeometryObj["Sg"]/2,
        !                WormObj["Tw"]/2+WormObj["OverCutLengthForCylinda"]+RollerGeometryObj["Sg"]/2}
        allocate(cutSwZEdgeLim(2))
        cutSwZEdgeLim(1) = -wormObj%tw/2d0 - wormObj%overCutLengthForCylinda - rollerObjForExternal%sg/2d0
        cutSwZEdgeLim(2) = wormObj%tw/2d0 + wormObj%overCutLengthForCylinda + rollerObjForExternal%sg/2d0
        
        ! DaList=GenValueList[WormObj["Dwa0"]-2*WormObj["DeltaDepthForCylinda"],WormObj["Dwa"],CutNumber]
        allocate(daList(cutNumber))
        do i = 1, cutNumber
            daList(i) = wormObj%dwa0 - 2*wormObj%deltaDepthForCylinda - &
                       (i-1) * ((wormObj%dwa0 - 2*wormObj%deltaDepthForCylinda) - wormObj%dwa) / (cutNumber - 1)
        end do
        
        ! 分配输出数组
        numCuts = cutNumber
        numEdges = 2
        allocate(trajectoryTable(4, numCuts, numEdges))
        allocate(machineCoords(4))
        
        ! WormCylinderModifyCoorTable=Table[FGetWormMachineCoor[DaList[[i]],CutSwZEdgeLim[[j]],
        ! MachineModifyExternalObj,WormObj,RollerObjForExternal],{i,Length[DaList]},{j,Length[CutSwZEdgeLim]}]
        do i = 1, numCuts
            do j = 1, numEdges
                call machineModifyExternalObj%FGetWormMachineCoor(daList(i), cutSwZEdgeLim(j), &
                                                                  wormObj%tMeanToW, rollerObjForExternal%da, &
                                                                  machineCoords)
                trajectoryTable(:, i, j) = machineCoords
            end do
        end do
        
        deallocate(daList, cutSwZEdgeLim, machineCoords)
        
    end subroutine generateCylinderModifyTrajectory
    
    ! 生成NC代码 - 对应Mathematica中的数控代码生成
    subroutine generateNCCode(trajectoryTable, numCuts, numEdges, machineModifyExternalObj, ncCodeList, numNCCodes)
        implicit none
        real, intent(in) :: trajectoryTable(:,:,:)
        integer, intent(in) :: numCuts, numEdges
        type(MachineModify_TAN), intent(in) :: machineModifyExternalObj
        character(len=100), allocatable, intent(out) :: ncCodeList(:)
        integer, intent(out) :: numNCCodes
        
        real, allocatable :: cylinderModifyCoorList(:,:)
        integer :: totalPoints, moveAxisList(3)
        
        ! 将二维表转换为一维列表 (对应FConvertOneWayPointToDoubleWayList)
        call machineModifyExternalObj%FConvertOneWayPointToDoubleWayList(trajectoryTable, numCuts, numEdges, &
                                                                          cylinderModifyCoorList, totalPoints)
        
        ! 分配NC代码数组 (包括安全点)
        numNCCodes = totalPoints + 2  ! 加上安全点指令
        allocate(ncCodeList(numNCCodes))
        
        ! 返回安全点文本
        ! ReturnSafeNegativePointTextList={"G00 Z"<>ToString[MachineModifyExternalObj["SafeUZ"]],
        !                                  "G00 Y"<>ToString[MachineModifyExternalObj["SafeUYNegative"]]}
        write(ncCodeList(1), '("G00 Z", F10.3)') machineModifyExternalObj%safeUZ
        write(ncCodeList(2), '("G00 Y", F10.3)') machineModifyExternalObj%safeUYNegative
        
        ! 生成轨迹NC代码
        moveAxisList = [0, 1, 1]  ! 只移动Y和Z轴
        call machineModifyExternalObj%FGenNCCodeByPointList(cylinderModifyCoorList, totalPoints, moveAxisList, &
                                                            ncCodeList(3:numNCCodes))
        
        deallocate(cylinderModifyCoorList)
        
    end subroutine generateNCCode

end module TAN_MachineSystem