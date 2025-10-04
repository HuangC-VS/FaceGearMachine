module TAN_FaceRoller
implicit none

type :: FaceRoller_Tan
    real :: Dg=0d0, alphan=0d0, CorrectAngle=0d0, Sg=0d0, Hg=0d0, Tg=0d0
    real :: Rm=75d0
    real :: Rca=0d0, Rcm=0d0
end type FaceRoller_Tan

contains

subroutine DefineFaceRollerPara_Tan(InDg,InAlphan,InSg,InHg,InTg,InToothAlphan,Roller)
implicit none
real,intent(in)::InDg,InAlphan,InSg,InHg,InTg,InToothAlphan
type(FaceRoller_Tan),intent(inout)::Roller
Roller%Dg=InDg
Roller%alphan=InAlphan
Roller%Sg=InSg
Roller%Hg=InHg
Roller%Tg=InTg
Roller%CorrectAngle=SIGN(abs(InToothAlphan)-abs(Roller%alphan),InToothAlphan)
Roller%Rca=Roller%Dg/2-Roller%Hg
return
end subroutine DefineFaceRollerPara_Tan

function FGetRcm_Tan(RollerRa, TheoryH, Rollalphan, CorrectAngle) result(val)
implicit none
real,intent(in)::RollerRa,TheoryH,Rollalphan,CorrectAngle
real::val,denominator
denominator=cos(CorrectAngle+Rollalphan)
if(abs(denominator)<tiny(1d0)) then
    val=RollerRa
else
    val=RollerRa-TheoryH*cos(Rollalphan)/denominator
end if
end function FGetRcm_Tan

subroutine CompleteFaceRollerPara_Tan(Roller,TheoryH)
implicit none
type(FaceRoller_Tan),intent(inout)::Roller
real,intent(in)::TheoryH
Roller%Rcm=FGetRcm_Tan(Roller%Rca,TheoryH,Roller%alphan,Roller%CorrectAngle)
end subroutine CompleteFaceRollerPara_Tan

end module TAN_FaceRoller