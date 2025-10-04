module TAN_FaceRoller
    implicit none
    
    type::FaceRoller_Tan
        real::Dg=0d0,alphan=0d0, CorrectAngle=0d0,Sg=0d0,Hg=0d0,Tg=0d0
        real::Rm=75d0!理论节半径
        real::Rca,Rcm=0d0!加工节半径
    end type

contains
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