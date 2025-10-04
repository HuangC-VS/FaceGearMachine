module TAN_FaceWorm
use TAN_CubicSurf
use vector_array_module
implicit none

type :: FaceWorm_Tan
    real :: Da=0d0,Dm=0d0,Rm=0d0, XOffset=0d0
    real :: LeadAngle=0d0
    integer :: SpiralNotation=-1
    type(CubicSurf_Tan) :: Surf
    real, pointer :: CoorTable(:,:,:) => null()
    type(vector_array_real) :: InvProfile
    integer :: CreatMethod=0
end type FaceWorm_Tan

contains

subroutine DeleteWormSpace_Tan(Obj)
    implicit none
    type(FaceWorm_Tan) :: Obj
    call DeleteCubicSurfSpace(Obj%Surf)
    if(Obj%CreatMethod==1) then
        if(associated(Obj%CoorTable)) deallocate(Obj%CoorTable)
    end if
    call Obj%InvProfile%destroy()
    Obj%CreatMethod=0
end subroutine

subroutine CreateWormSpace_Tan(InThetaG2Count,InHCount,Obj)
    implicit none
    integer, intent(in) :: InThetaG2Count,InHCount
    type(FaceWorm_Tan) :: Obj
    call DeleteWormSpace_Tan(Obj)
    call CreatCubicSurfSpace(3,InThetaG2Count,InHCount,Obj%Surf)
    allocate(Obj%CoorTable(4,InThetaG2Count,InHCount))
    call Obj%InvProfile%init(4,100)
    Obj%CreatMethod=1
end subroutine

end module TAN_FaceWorm