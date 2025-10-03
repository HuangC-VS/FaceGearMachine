module TAN_FaceCutPara
    implicit none
    
    type::FaceCutPara_Tan
        real::cc=0d0, itg, aa=0d0, ToothAngleAxisOffset=0d0, ToothHeightAxisOffset
        real,allocatable::ItgCoef(:)!插值系数
    contains
        procedure::GetUz!插值函数
        procedure::GetUzD1!插值函数导数
        procedure::init=>FaceCutPara_Init_Tan
        procedure::destroy=>FaceCutPara_Destroy_Tan
        procedure::setParameters=>FaceCutPara_SetParameters_Tan
        final::FaceCutPara_AutoDestroy_Tan
    end type
    
    contains
    
    ! 初始化方法
    subroutine FaceCutPara_Init_Tan(this, InItg)
        implicit none
        class(FaceCutPara_Tan)::this
        real::InItg
        call this%destroy() 
        allocate(this%ItgCoef(3))
        this%ItgCoef(3)=0d0   
        this%ItgCoef(2)=InItg
        this%itg=InItg
    end subroutine FaceCutPara_Init_Tan
    
    ! 销毁方法
    subroutine FaceCutPara_Destroy_Tan(this)
        implicit none
        class(FaceCutPara_Tan)::this
        if (allocated(this%ItgCoef)) then
            deallocate(this%ItgCoef)        
        end if
        return
    end subroutine FaceCutPara_Destroy_Tan
    
    ! 自动销毁方法
    subroutine FaceCutPara_AutoDestroy_Tan(this)
        implicit none
        type(FaceCutPara_Tan)::this
        call this%destroy()
        return
    end subroutine FaceCutPara_AutoDestroy_Tan
    
    ! 插值函数
    function GetUz(this, InThetaG) result(ans)  
        implicit none
        class(FaceCutPara_Tan)::this
        real::InThetaG
        real::ans
        ans=this%ItgCoef(1)+this%ItgCoef(2)*InThetaG+this%ItgCoef(3)*InThetaG**2
    end function GetUz
    
    ! 插值函数导数
    function GetUzD1(this, InThetaG) result(ans)  
        implicit none
        class(FaceCutPara_Tan)::this
        real::InThetaG
        real::ans
        ans=this%ItgCoef(2)*InThetaG+this%ItgCoef(3)*InThetaG*2
    end function GetUzD1
    
    ! 设置参数方法
    subroutine FaceCutPara_SetParameters_Tan(this, InCc, InItg, InAa, InToothAngleAxisOffset, InToothHeightAxisOffset)
        implicit none
        class(FaceCutPara_Tan)::this
        real::InCc, InItg, InAa, InToothAngleAxisOffset, InToothHeightAxisOffset
        
        this%cc = InCc
        this%itg = InItg
        this%aa = InAa
        this%ToothAngleAxisOffset = InToothAngleAxisOffset
        this%ToothHeightAxisOffset = InToothHeightAxisOffset
        
        ! 重新初始化插值系数
        call this%init(InItg)
    end subroutine FaceCutPara_SetParameters_Tan
    
end module TAN_FaceCutPara
