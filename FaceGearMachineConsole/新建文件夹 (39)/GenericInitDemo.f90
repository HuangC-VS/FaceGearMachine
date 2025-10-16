program GenericInitDemo
    use TAN_MachineRoller
    use TAN_FaceRoller
    implicit none
    
    type(MachineRoller_TAN) :: roller1, roller2, roller3
    type(FaceRoller_Tan) :: faceRoller
    real, parameter :: PI = 3.14159265359d0
    
    write(*,*) '=========================================='
    write(*,*) '   MachineRoller_TAN 泛型 init 接口演示'
    write(*,*) '=========================================='
    write(*,*)
    
    ! ============================================
    ! 方法1：完整参数初始化
    ! 编译器自动选择 machineRollerInitComplete
    ! ============================================
    write(*,*) '方法1：完整参数初始化'
    write(*,*) '调用：call roller1%init(sg, dg, alphan, hgForWormTooth, hgForRootClear, tg, ypw, inHg, inHa)'
    write(*,*) '参数：9个参数 - 自动选择 machineRollerInitComplete'
    write(*,*)
    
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
    
    write(*,*) '  ? 初始化成功！'
    write(*,*) '  计算结果：'
    write(*,*) '    da (修整齿时直径) =', roller1%da
    write(*,*) '    ra (修整齿时半径) =', roller1%ra  
    write(*,*) '    ha (齿顶高) =', roller1%ha
    write(*,*) '    sa (顶高齿厚) =', roller1%sa
    
    if (allocated(roller1%CutterPT)) then
        write(*,*) '  CutterPT 自动计算：'
        write(*,*) '    位置向量：[', roller1%CutterPT(1,1), ',', roller1%CutterPT(2,1), ',', roller1%CutterPT(3,1), ',', roller1%CutterPT(4,1), ']'
        write(*,*) '    切向量  ：[', roller1%CutterPT(1,2), ',', roller1%CutterPT(2,2), ',', roller1%CutterPT(3,2), ',', roller1%CutterPT(4,2), ']'
    end if
    write(*,*)
    
    ! ============================================
    ! 方法2：基于现有MachineRoller初始化
    ! 编译器自动选择 machineRollerInitFromMachineRoller
    ! ============================================
    write(*,*) '方法2：基于现有MachineRoller初始化'
    write(*,*) '调用：call roller2%init(existingRoller, inHg, inHa)'
    write(*,*) '参数：3个参数 - 自动选择 machineRollerInitFromMachineRoller'
    write(*,*)
    
    call roller2%init(roller1, 0.5d0, 3d0)
    
    write(*,*) '  ? 基于 roller1 创建成功！'
    write(*,*) '  计算结果（使用不同的 inHg=0.5, inHa=3.0）：'
    write(*,*) '    da (修整齿时直径) =', roller2%da
    write(*,*) '    ra (修整齿时半径) =', roller2%ra
    write(*,*) '    ha (齿顶高) =', roller2%ha  
    write(*,*) '    sa (顶高齿厚) =', roller2%sa
    write(*,*) '  基础参数继承验证：'
    write(*,*) '    sg (齿顶厚) =', roller2%sg, '(应等于', roller1%sg, ')'
    write(*,*) '    dg (外径) =', roller2%dg, '(应等于', roller1%dg, ')'
    write(*,*)
    
    ! ============================================
    ! 方法3：基于FaceRoller初始化
    ! 编译器自动选择 machineRollerInitFromFaceRoller
    ! ============================================
    write(*,*) '方法3：基于FaceRoller初始化'
    write(*,*) '调用：call roller3%init(faceRoller, inHg, inHa, hgForWormTooth, hgForRootClear, ypw)'
    write(*,*) '参数：6个参数 - 自动选择 machineRollerInitFromFaceRoller'
    write(*,*)
    
    ! 创建FaceRoller对象
    call faceRoller%DefinePara(150d0, 25d0 * PI / 180d0, 1.5d0, 1.2d0, 40d0)
    
    call roller3%init( &
        faceRoller,                   & ! FaceRoller对象 
        1.5d0,                        & ! inHg
        2.5d0,                        & ! inHa  
        1.1d0,                        & ! hgForWormTooth
        1.3d0,                        & ! hgForRootClear
        -250d0                        ) ! ypw
    
    write(*,*) '  ? 从 FaceRoller 转换成功！'
    write(*,*) '  从FaceRoller映射的参数：'
    write(*,*) '    sg (齿顶厚) =', roller3%sg, '← FaceRoller%Sg =', faceRoller%Sg
    write(*,*) '    dg (外径) =', roller3%dg, '← FaceRoller%Dg =', faceRoller%Dg
    write(*,*) '    alphan (压力角) =', roller3%alphan * 180d0 / PI, '度 ← FaceRoller%alphan =', faceRoller%alphan * 180d0 / PI, '度'
    write(*,*) '  计算结果：'
    write(*,*) '    da (修整齿时直径) =', roller3%da
    write(*,*) '    ra (修整齿时半径) =', roller3%ra
    write(*,*)
    
    ! ============================================
    ! 兼容性测试：旧的 FGetRollerObj 接口
    ! ============================================
    write(*,*) '兼容性测试：FGetRollerObj 接口'
    write(*,*) '（内部使用泛型 init 接口）'
    write(*,*)
    
    block
        type(MachineRoller_TAN) :: compatRoller
        call roller1%FGetRollerObj(2d0, 1.5d0, compatRoller)
        write(*,*) '  ? FGetRollerObj 调用成功！'
        write(*,*) '    da =', compatRoller%da, '(inHg=2.0, inHa=1.5)'
        call compatRoller%destroy()
    end block
    
    ! ============================================
    ! 接口总结
    ! ============================================
    write(*,*)
    write(*,*) '=========================================='
    write(*,*) '           泛型 init 接口总结'
    write(*,*) '=========================================='
    write(*,*) '统一接口：call object%init(...)'
    write(*,*)
    write(*,*) '1. 完整初始化：init(9个参数)'
    write(*,*) '   → 自动选择 machineRollerInitComplete'
    write(*,*)
    write(*,*) '2. 基于MachineRoller：init(3个参数)' 
    write(*,*) '   → 自动选择 machineRollerInitFromMachineRoller'
    write(*,*)
    write(*,*) '3. 基于FaceRoller：init(6个参数)'
    write(*,*) '   → 自动选择 machineRollerInitFromFaceRoller'
    write(*,*)
    write(*,*) '编译器根据参数数量和类型自动选择正确的实现！'
    write(*,*)
    
    ! ============================================
    ! 清理资源
    ! ============================================
    write(*,*) '清理资源...'
    call roller1%destroy()
    call roller2%destroy() 
    call roller3%destroy()
    
    write(*,*) '? 演示完成！'

end program GenericInitDemo