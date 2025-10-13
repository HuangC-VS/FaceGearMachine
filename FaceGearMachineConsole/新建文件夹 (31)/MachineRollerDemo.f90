program MachineRollerDemo
    use TAN_MachineRoller
    use TAN_FaceRoller
    use TAN_BasicCoef, only: PI  ! 明确导入PI，避免冲突
    implicit none
    
    type(MachineRoller_TAN) :: roller1, roller2, roller3
    type(FaceRoller_Tan) :: faceRoller
    ! real, parameter :: PI = 3.14159265359d0  ! 删除这行，使用模块中的PI
    
    write(*,*) '=== MachineRoller_TAN 统一初始化接口演示 ==='
    write(*,*)
    
    ! ============================================
    ! 方式1：直接初始化并完成所有计算
    ! ============================================
    write(*,*) '方式1：直接初始化计算（提供所有基础参数）'
    write(*,*) '调用：call roller1%init(sg, dg, alphan, hgForWormTooth, hgForRootClear, tg, ypw, inHg, inHa)'
    write(*,*) '参数：sg=1.3, dg=160, alphan=20度, inHg=1.0, inHa=4.0'
    
    call roller1%init( &
        inSg=1.3d0,                       & ! sg - 齿顶厚
        inDg=160d0,                       & ! dg - 外径  
        inAlphan=20d0 * PI / 180d0,       & ! alphan - 压力角（弧度）
        inHgForWormTooth=1d0,             & ! hgForWormTooth - 齿形修整偏移量
        inHgForRootClear=1.2d0,           & ! hgForRootClear - 清根修整偏移量
        inTg=45d0,                        & ! tg - 滚轮厚度
        inYpw=-247.5d0,                   & ! ypw - Y方向位置
        inHg=1d0,                         & ! inHg - FGetRollerObj参数
        inHa=4d0                          ) ! inHa - FGetRollerObj参数
    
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
    ! 方式2：基于现有MachineRoller创建
    ! ============================================
    write(*,*) '方式2：基于现有MachineRoller创建新对象'
    write(*,*) '调用：call roller2%init(baseMachineRoller=roller1, inHg=0.5, inHa=3.0)'
    write(*,*) '参数：基于roller1, inHg=0.5, inHa=3.0'
    
    call roller2%init(baseMachineRoller=roller1, inHg=0.5d0, inHa=3d0)
    
    write(*,*) '  计算结果：'
    write(*,*) '    da (修整齿时直径) =', roller2%da
    write(*,*) '    ra (修整齿时半径) =', roller2%ra
    write(*,*) '    ha (齿顶高) =', roller2%ha  
    write(*,*) '    sa (顶高齿厚) =', roller2%sa
    write(*,*) '    sm (节点齿厚) =', roller2%sm
    write(*,*)
    
    ! ============================================
    ! 方式3：基于FaceRoller创建（演示）
    ! ============================================
    write(*,*) '方式3：基于FaceRoller创建MachineRoller'
    write(*,*) '调用：call roller3%init(faceRoller=faceRoller, inHg=1.5, inHa=2.5, inHgForWormTooth=1.0, inHgForRootClear=1.2, inYpw=-247.5)'
    
    ! 模拟创建一个FaceRoller对象
    call faceRoller%DefinePara(160d0, 20d0 * PI / 180d0, 1.3d0, 1d0, 45d0)
    
    call roller3%init( &
        faceRoller=faceRoller,            & ! FaceRoller对象
        inHg=1.5d0,                       & ! inHg
        inHa=2.5d0,                       & ! inHa  
        inHgForWormTooth=1d0,             & ! hgForWormTooth
        inHgForRootClear=1.2d0,           & ! hgForRootClear
        inYpw=-247.5d0                    ) ! ypw
    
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
    ! 兼容性测试：使用FGetRollerObj函数
    ! ============================================
    write(*,*) '兼容性测试：使用原有FGetRollerObj函数接口'
    write(*,*) '调用：call roller1%FGetRollerObj(0.8, 2.0, roller4)'
    
    ! 这里我们直接重用roller2来演示
    call roller1%FGetRollerObj(0.8d0, 2.0d0, roller2)  ! 重用roller2
    
    write(*,*) '  计算结果：'
    write(*,*) '    da (修整齿时直径) =', roller2%da
    write(*,*) '    ra (修整齿时半径) =', roller2%ra
    write(*,*) '    ha (齿顶高) =', roller2%ha
    write(*,*)
    
    ! ============================================
    ! 总结
    ! ============================================
    write(*,*) '=== 统一接口总结 ==='
    write(*,*) '现在所有三种初始化方式都使用同一个 init() 函数：'
    write(*,*) '1. 直接初始化：提供所有基础参数'
    write(*,*) '2. 基于MachineRoller：使用 baseMachineRoller 可选参数'
    write(*,*) '3. 基于FaceRoller：使用 faceRoller 可选参数'
    write(*,*) '4. 原有接口保持兼容：FGetRollerObj() 内部调用统一的 init()'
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