module TAN_FaceRoller
    implicit none
    
    type::FaceRoller_Tan
        real::Dg=0d0,alphan=0d0, CorrectAngle=0d0,Sg=0d0,Hg=0d0,Tg=0d0
        real::Rm=75d0!理论节半径
        real::Rca,Rcm=0d0!加工节半径
    contains
        procedure DefinePara=>FaceRoller_DefinePara_Tan
        procedure CalcPara=>FaceRoller_CalcPara_Tan
    end type

contains
    !定义面齿轮滚刀参数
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

    !计算面齿轮滚刀参数
    subroutine FaceRoller_CalcPara_Tan(this,StandardInv)
    use TAN_TheoryInvGear
    implicit none
    class(FaceRoller_Tan)::this
    type(Inv_Tan)::StandardInv
    
    this%CorrectAngle=StandardInv%SideNotation*(abs(StandardInv%alphan)-abs(this%alphan))
    this%rca=this%Dg/2-this%Hg
    this%rcm=FGetRcm_Tan(this%rca, StandardInv%hf1, this%alphan, this%CorrectAngle)
    
    return
    end subroutine FaceRoller_CalcPara_Tan

    !刀倾后实际节圆半径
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