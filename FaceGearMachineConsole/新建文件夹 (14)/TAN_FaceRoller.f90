module TAN_FaceRoller
    implicit none
    
    type::FaceRoller_Tan
        real::Dg=0d0,alphan=0d0, CorrectAngle=0d0,Sg=0d0,Hg=0d0,Tg=0d0
        real::Rm=75d0!鼓轮节半径
        real::Rca,Rcm=0d0!修磨轮半径
    contains
        procedure DefinePara=>FaceRoller_DefinePara_Tan
        procedure CalcPara=>FaceRoller_CalcPara_Tan
        procedure CalcParaInv=>FaceRoller_CalcParaInv_Tan  ! For backward compatibility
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

    !计算修磨鼓轮参数 (new method for InvGear_Tan)
    subroutine FaceRoller_CalcPara_Tan(this,InvGear)
    use TAN_TheoryInvGear
    implicit none
    class(FaceRoller_Tan)::this
    type(InvGear_Tan)::InvGear
    
    this%CorrectAngle=InvGear%SideNotation*(abs(InvGear%alphan)-abs(this%alphan))
    this%rca=this%Dg/2-this%Hg
    this%rcm=FGetRcm_Tan(this%rca, InvGear%hf1, this%alphan, this%CorrectAngle)
    
    return
    end subroutine FaceRoller_CalcPara_Tan

    !计算修磨鼓轮参数 (backward compatibility for Inv_Tan)
    subroutine FaceRoller_CalcParaInv_Tan(this,StandardInv)
    use TAN_TheoryInvGear
    implicit none
    class(FaceRoller_Tan)::this
    type(Inv_Tan)::StandardInv
    
    this%CorrectAngle=StandardInv%SideNotation*(abs(StandardInv%alphan)-abs(this%alphan))
    this%rca=this%Dg/2-this%Hg
    this%rcm=FGetRcm_Tan(this%rca, StandardInv%hf1, this%alphan, this%CorrectAngle)
    
    return
    end subroutine FaceRoller_CalcParaInv_Tan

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

end module TAN_FaceRoller