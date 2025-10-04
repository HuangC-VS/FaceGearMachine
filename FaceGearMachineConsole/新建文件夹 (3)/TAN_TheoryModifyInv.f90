module TAN_TheoryModifyInv
use TAN_CubicSpline
implicit none

type :: TheoryModifyInv_Tan
    type(Spline_Tan) :: Curve
    real, pointer :: Surf(:,:,:) => null()
    integer :: NormalPlus=1
    integer :: CreatMethod=0
end type TheoryModifyInv_Tan

contains

subroutine DeleteTheoryModifyInvGearSpace_Tan(Obj)
    implicit none
    type(TheoryModifyInv_Tan) :: Obj
    call DeleteCubicSplineSpace(Obj%Curve)
    if(Obj%CreatMethod==1) then
        if(associated(Obj%Surf)) deallocate(Obj%Surf)
    end if
    Obj%CreatMethod=0
end subroutine

subroutine CreateTheoryModifyInvGearSpace_Tan(InToothHightCount,InToothWidthCount,Obj)
    implicit none
    integer, intent(in) :: InToothHightCount,InToothWidthCount
    type(TheoryModifyInv_Tan) :: Obj
    call DeleteTheoryModifyInvGearSpace_Tan(Obj)
    allocate(Obj%Surf(3,InToothHightCount,InToothWidthCount))
    call CreatCubicSplineSpace_Tan(2,InToothHightCount,Obj%Curve)
    Obj%CreatMethod=1
end subroutine

end module TAN_TheoryModifyInv