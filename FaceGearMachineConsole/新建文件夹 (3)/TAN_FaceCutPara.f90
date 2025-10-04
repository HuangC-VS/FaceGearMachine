module TAN_FaceCutPara
implicit none

type :: FaceCutPara_Tan
    real :: cc=0d0, itg=0d0, aa=0d0, ToothAngleAxisOffset=0d0, ToothHeightAxisOffset=0d0
    real, allocatable :: ItgCoef(:)
contains
    procedure :: GetUz => FaceCutPara_GetUz_Tan
    procedure :: GetUzD1 => FaceCutPara_GetUzD1_Tan
    procedure :: init => FaceCutPara_Init_Tan
    procedure :: destroy => FaceCutPara_Destroy_Tan
    final :: FaceCutPara_Final_Tan
end type FaceCutPara_Tan

contains

subroutine FaceCutPara_Destroy_Tan(this)
    implicit none
    class(FaceCutPara_Tan) :: this
    if(allocated(this%ItgCoef)) deallocate(this%ItgCoef)
end subroutine

subroutine FaceCutPara_Final_Tan(this)
    implicit none
    type(FaceCutPara_Tan) :: this
    call this%destroy()
end subroutine

subroutine FaceCutPara_Init_Tan(this, InItg)
    implicit none
    class(FaceCutPara_Tan) :: this
    real, intent(in) :: InItg
    call this%destroy()
    allocate(this%ItgCoef(3))
    this%ItgCoef = 0d0
    this%ItgCoef(2) = InItg
    this%itg = InItg
    this%ToothHeightAxisOffset = InItg
end subroutine

real function FaceCutPara_GetUz_Tan(this, InThetaG) result(ans)
    implicit none
    class(FaceCutPara_Tan) :: this
    real, intent(in) :: InThetaG
    ans = this%ItgCoef(1) + this%ItgCoef(2)*InThetaG + this%ItgCoef(3)*InThetaG**2
end function

real function FaceCutPara_GetUzD1_Tan(this, InThetaG) result(ans)
    implicit none
    class(FaceCutPara_Tan) :: this
    real, intent(in) :: InThetaG
    ans = this%ItgCoef(2) + 2d0*this%ItgCoef(3)*InThetaG
end function

end module TAN_FaceCutPara