module TAN_FaceCutPara
    implicit none
    
    type::FaceCutPara_Tan
        !real::cc=0d0, itg, aa=0d0
        real::ToothAngleAxisOffset=0d0, ToothHeightAxisOffset
        real,allocatable::ItgCoef(:)!传动比插值系数
    contains
        procedure::GetUz!传动比函数
        procedure::GetUzD1!传动比函数导数
        procedure::init=>FaceCutPara_Init_Tan
        procedure::destroy=>FaceCutPara_Destroy_Tan
        final::FaceCutPara_AutoDestroy_Tan
    end type

contains
    !类函数定义
    subroutine FaceCutPara_Destroy_Tan(this)
    implicit none
    class(FaceCutPara_Tan)::this
    if (allocated(this%ItgCoef)) then
        deallocate(this%ItgCoef)        
    end if
    return
    end subroutine FaceCutPara_Destroy_Tan
    
    subroutine FaceCutPara_AutoDestroy_Tan(this)
    implicit none
    type(FaceCutPara_Tan)::this
    call this%destroy()
    return
    end subroutine FaceCutPara_AutoDestroy_Tan
    
    subroutine FaceCutPara_Init_Tan(this,InItg)
    implicit none
    class(FaceCutPara_Tan)::this
    real::InItg
    call this%destroy() 
    allocate(this%ItgCoef(3))
    this%ItgCoef=0d0   
    this%ItgCoef(2)=InItg
    this%ToothHeightAxisOffset=InItg
    return
    end subroutine FaceCutPara_Init_Tan
    
    real function GetUz(this,InThetaG) result(ans)  
    implicit none
    class(FaceCutPara_Tan)::this
    real::InThetaG
    ans=this%ItgCoef(1)+this%ItgCoef(2)*InThetaG+this%ItgCoef(3)*InThetaG**2
    end function GetUz
    
    real function GetUzD1(this,InThetaG) result(ans)  
    implicit none
    class(FaceCutPara_Tan)::this
    real::InThetaG
    ans=this%ItgCoef(2)+this%ItgCoef(3)*InThetaG*2
    end function GetUzD1

end module TAN_FaceCutPara