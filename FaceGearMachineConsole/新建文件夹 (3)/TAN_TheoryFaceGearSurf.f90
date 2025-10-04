module TAN_TheoryFaceGearSurf
use TAN_CubicSurf
implicit none

type :: TheoryFaceGearSurf_Tan
    type(CubicSurf_Tan) :: Surf
    real, pointer :: Theta1Table(:,:) => null()
    real, pointer :: TTable(:,:) => null()
    integer :: CreatMethod=0
end type TheoryFaceGearSurf_Tan

contains

subroutine DeleteTheoryFaceGearSurfSpace_Tan(Obj)
    implicit none
    type(TheoryFaceGearSurf_Tan) :: Obj
    call DeleteCubicSurfSpace(Obj%Surf)
    if(Obj%CreatMethod==1) then
        if(associated(Obj%Theta1Table)) deallocate(Obj%Theta1Table)
        if(associated(Obj%TTable)) deallocate(Obj%TTable)
    end if
    Obj%CreatMethod=0
end subroutine

subroutine CreateTheoryFaceGearSurfSpace_Tan(InRCount,InHCount,Obj)
    implicit none
    integer, intent(in) :: InRCount,InHCount
    type(TheoryFaceGearSurf_Tan) :: Obj
    call DeleteTheoryFaceGearSurfSpace_Tan(Obj)
    allocate(Obj%Theta1Table(InRCount,InHCount))
    allocate(Obj%TTable(InRCount,InHCount))
    call CreatCubicSurfSpace(3,InRCount,InHCount,Obj%Surf)
    Obj%CreatMethod=1
end subroutine

end module TAN_TheoryFaceGearSurf