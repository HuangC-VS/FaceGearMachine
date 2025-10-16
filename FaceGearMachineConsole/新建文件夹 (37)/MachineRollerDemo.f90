program MachineRollerDemo
    use TAN_MachineRoller
    use TAN_FaceRoller
    implicit none
    
    type(MachineRoller_TAN) :: roller1, roller2, roller3
    type(FaceRoller_Tan) :: faceRoller
    real, parameter :: PI = 3.14159265359d0
    
    write(*,*) '=== MachineRoller_TAN 新初始化函数演示 ==='
    write(*,*)
    
    ! ============================================
    ! 方法1：直接初始化并完成所有计算
    ! ============================================
    write(*,*) '方法1：直接初始化计算'
    write(*,*) '参数：sg=1.3, dg=160, alphan=20度, inHg=1.0, inHa=4.0'
    
    call roller1%init( &
        1.3d0,                        & ! sg - 齿顶厚
        160d0,                        & ! dg - 外径  
        20d0 * PI / 180d0,            & ! alphan - 压力角（弧度）
        1d0,                          & ! hgForWormTooth - 齿形修整偏移量
        1.2d0,                        & ! hgForRootClear - 清根修整偏移量
        45d0,                         & ! tg - 滚轮厚度
        -247.5d0,                     & ! ypw - Y方向位置
        1d0,                          & ! inHg - FGetRollerObj参数
        4d0                           ) ! inHa - FGetRollerObj参数
    
    write(*,*) '  计算结果：'
    write(*,*) '    da (修整齿时直径) =', roller1%da
    write(*,*) '    ra (修整齿时半径) =', roller1%ra  
    write(*,*) '    ha (齿顶高) =', roller1%ha
    write(*,*) '    sa (顶高齿厚) =', roller1%sa
    write(*,*) '    sm (节点齿厚) =', roller1%sm
    write(*,*) '    dm (节点直径) =', roller1%dm
    write(*,*) '    rm (节点半径) =', roller1%rm
    
    if (allocated(roller1%CutterPT)) then
        write(*,*) '  CutterPT计算结果：'
        write(*,*) '    位置向量：', roller1%CutterPT(:,1)
        write(*,*) '    切向量  ：', roller1%CutterPT(:,2)
    end if
    write(*,*)
    
    ! ============================================
    ! 方法2：基于现有MachineRoller创建
    ! ============================================
    write(*,*) '方法2：基于现有MachineRoller创建新对象'
    write(*,*) '参数：基于roller1, inHg=0.5, inHa=3.0'
    
    call roller2%initFromMachineRoller(roller1, 0.5d0, 3d0)
    
    write(*,*) '  计算结果：'
    write(*,*) '    da (修整齿时直径) =', roller2%da
    write(*,*) '    ra (修整齿时半径) =', roller2%ra
    write(*,*) '    ha (齿顶高) =', roller2%ha  
    write(*,*) '    sa (顶高齿厚) =', roller2%sa
    write(*,*) '    sm (节点齿厚) =', roller2%sm
    write(*,*)
    
    ! ============================================
    ! 方法3：基于FaceRoller创建（演示）
    ! ============================================
    write(*,*) '方法3：基于FaceRoller创建MachineRoller（演示）'
    
    ! 模拟创建一个FaceRoller对象
    call faceRoller%DefinePara(160d0, 20d0 * PI / 180d0, 1.3d0, 1d0, 45d0)
    
    call roller3%initFromFaceRoller( &
        faceRoller,                   & ! FaceRoller对象
        1.5d0,                        & ! inHg
        2.5d0,                        & ! inHa  
        1d0,                          & ! hgForWormTooth
        1.2d0,                        & ! hgForRootClear
        -247.5d0                      ) ! ypw
    
    write(*,*) '  从FaceRoller映射的基础参数：'
    write(*,*) '    sg (齿顶厚) =', roller3%sg, '(来自FaceRoller%Sg)'
    write(*,*) '    dg (外径) =', roller3%dg, '(来自FaceRoller%Dg)'
    write(*,*) '    alphan (压力角) =', roller3%alphan * 180d0 / PI, '度 (来自FaceRoller%alphan)'
    write(*,*) '  计算结果：'
    write(*,*) '    da (修整齿时直径) =', roller3%da
    write(*,*) '    ra (修整齿时半径) =', roller3%ra
    write(*,*) '    ha (齿顶高) =', roller3%ha
    write(*,*)
    
    ! ============================================
    ! 清理资源
    ! ============================================
    write(*,*) '清理资源...'
    call roller1%destroy()
    call roller2%destroy() 
    call roller3%destroy()
    
    write(*,*) '演示完成！'

end program MachineRollerDemo