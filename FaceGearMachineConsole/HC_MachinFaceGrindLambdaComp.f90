    module HC_MachinFaceGrindLambdaComp
        ! 面齿轮磨削（FaceGrind）λ 偏置补偿模块。
        ! 职责：独立承载 λ（绕 X 轴偏置角）对磨齿坐标的线性偏心补偿，
        !       不参与蜗杆砂轮修整（TAN_MachineWormModify），也不修改刀具姿态角。
        use TAN_BasicCoef    ! 取 degree 常量（角度转弧度）
        implicit none
    contains

        ! 计算 λ 偏置引起的蜗杆砂轮中心线性平移补偿量。
        ! 补偿语义（用户确认）：
        !   - 刀具姿态角与 λ=0 时完全相同（不做任何姿态旋转）；
        !   - 仅对位置做线性偏心，偏移到「绕 X 轴旋转 λ 后的砂轮中心位置」；
        !   - 偏移量 = RotX(λ)·P0 − P0，其中 P0 为 λ=0 时蜗杆砂轮中心在面齿轮坐标系中的位置。
        !
        ! InLambda : λ 绕 X 轴偏置角（degree），与 HC_NewParam_Tan%lambda 语义一致。
        ! InP0     : λ=0 时蜗杆砂轮中心位置（3 维），由磨齿模块 mpfSw0Fine 的平移列提供。
        ! OutOffset: 施加到磨齿坐标上的平移补偿量（3 维）。
        subroutine CalFaceGrindLambdaOffset_TAN(InLambda, InP0, OutOffset)
            implicit none
            real,intent(in)::InLambda
            real,intent(in)::InP0(3)
            real,intent(out)::OutOffset(3)
            real::lambdaRad, c, s
            ! λ 转弧度
            lambdaRad = InLambda * degree
            c = cos(lambdaRad)
            s = sin(lambdaRad)
            ! Rotate about +Z axis (right-hand rule): RotZ(lambda)
            !   [ c  -s  0 ]
            !   [ s   c  0 ]
            !   [ 0   0  1 ]
            ! Offset = RotZ(lambda)*P0 - P0: X/Y components change, Z unchanged
            OutOffset(1) = (c - 1d0) * InP0(1) - s * InP0(2)
            OutOffset(2) = s * InP0(1) + (c - 1d0) * InP0(2)
            OutOffset(3) = 0d0
            return
        end subroutine CalFaceGrindLambdaOffset_TAN

    end module HC_MachinFaceGrindLambdaComp
