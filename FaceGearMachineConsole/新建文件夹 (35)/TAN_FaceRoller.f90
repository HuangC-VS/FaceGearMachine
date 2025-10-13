module TAN_FaceRoller
    implicit none
    
    type::FaceRoller_Tan
        real::Dg=0d0,alphan=0d0, CorrectAngle=0d0,Sg=0d0,Hg=0d0,Tg=0d0
        real::Rm=75d0!鼓轮节半径
        real::Rca,Rcm=0d0!修磨轮半径
        real::hca=0d0!新增：修磨轮高度修正量
    contains
        procedure DefinePara=>FaceRoller_DefinePara_Tan
        procedure CalcPara=>FaceRoller_CalcPara_Tan
        procedure GetRcm=>FGetRcmClass_Tan
        procedure FGetHaAfterAngleCorrect=>FaceRoller_FGetHaAfterAngleCorrect_Tan  ! 新增：角度修正后的高度计算
    end type

contains
    !定义修磨鼓轮参数
    subroutine FaceRoller_DefinePara_Tan(this,InDg,InAlphan,InSg,InHg,InTg)
    implicit none
    class(FaceRoller_Tan)::this
    real::InDg,InAlphan,InSg,InHg,InTg
    this%Dg=InDg    
    this%alphan=InAlphan
    this%Sg=InSg
    this%Hg=InHg
    this%Tg=InTg
    return
    end subroutine FaceRoller_DefinePara_Tan

    !计算修磨鼓轮参数
    subroutine FaceRoller_CalcPara_Tan(this,InvGear)
    use TAN_InvGear
    implicit none
    class(FaceRoller_Tan)::this
    type(InvGear_Tan)::InvGear
    
    this%CorrectAngle=InvGear%SideNotation*(abs(InvGear%alphan)-abs(this%alphan))
    this%rca=this%Dg/2-this%Hg
    
    ! 使用新的封装函数计算hca和rcm
    this%hca = this%FGetHaAfterAngleCorrect(InvGear%hf1)
    this%rcm = this%rca - this%hca
    
    return
    end subroutine FaceRoller_CalcPara_Tan

    !计算得实际修磨轮半径
    function FGetRcm_Tan(RollerRa, TheoryH, Rollalphan, CorrectAngle) result(val)
    implicit none
    real:: RollerRa, TheoryH, Rollalphan, CorrectAngle
    real :: val
    real :: denominator  
    ! 计算分母
    denominator = cos(CorrectAngle + Rollalphan)  
    ! 计算表达式
    val = RollerRa - TheoryH * cos(Rollalphan) / denominator
    end function FGetRcm_Tan    
    
    function FGetRcmClass_Tan(this,TheoryH) result(val)
    implicit none
    class(FaceRoller_Tan)::this
    real:: TheoryH
    real:: val
    
    ! 使用新的封装函数计算并更新hca
    this%hca = this%FGetHaAfterAngleCorrect(TheoryH)
    
    ! 使用更新后的hca计算rcm
    this%rcm = this%rca - this%hca
    val = this%rcm
    
    return
    end function FGetRcmClass_Tan

    ! 新增：角度修正后的高度计算函数
    ! 计算公式：hca = TheoryH * cos(Rollalphan) / cos(CorrectAngle + Rollalphan)
    ! 该函数计算结果与TAN_MachineWormModify中FGetHByThoeryLineHightInSt计算结果一致
    real function FaceRoller_FGetHaAfterAngleCorrect_Tan(this, TheoryH) result(val)
    implicit none
    class(FaceRoller_Tan), intent(in) :: this
    real, intent(in) :: TheoryH
    real :: denominator
    
    ! 检查分母是否为零
    denominator = cos(this%CorrectAngle + this%alphan)
    if (abs(denominator) > 1e-12) then
        val = TheoryH * cos(this%alphan) / denominator
    else
        val = TheoryH  ! 如果分母接近零，返回原始高度
    end if
    
    end function FaceRoller_FGetHaAfterAngleCorrect_Tan

end module TAN_FaceRoller