module TAN_TheoryModifyInv
    use TAN_CubicSpline
    implicit none
    
    type::TheoryModifyInv_Tan
        type(Spline_Tan)::Curve!2维样条
        real,pointer::Surf(:,:,:)
        integer::NormalPlus=1
        integer::CreatMethod=0
    contains
        procedure::init=>TheoryModifyInv_Init_Tan
        procedure::destroy=>TheoryModifyInv_Destroy_Tan
        procedure::createSpace=>TheoryModifyInv_CreateSpace_Tan
        procedure::deleteSpace=>TheoryModifyInv_DeleteSpace_Tan
        procedure::setNormalPlus=>TheoryModifyInv_SetNormalPlus_Tan
        final::TheoryModifyInv_AutoDestroy_Tan
    end type
    
    contains
    
    ! 初始化方法
    subroutine TheoryModifyInv_Init_Tan(this, InNormalPlus)
        implicit none
        class(TheoryModifyInv_Tan)::this
        integer::InNormalPlus
        
        call this%destroy()
        this%NormalPlus = InNormalPlus
        this%CreatMethod = 0
    end subroutine TheoryModifyInv_Init_Tan
    
    ! 销毁方法
    subroutine TheoryModifyInv_Destroy_Tan(this)
        implicit none
        class(TheoryModifyInv_Tan)::this
        call this%deleteSpace()
    end subroutine TheoryModifyInv_Destroy_Tan
    
    ! 自动销毁方法
    subroutine TheoryModifyInv_AutoDestroy_Tan(this)
        implicit none
        type(TheoryModifyInv_Tan)::this
        call this%destroy()
        return
    end subroutine TheoryModifyInv_AutoDestroy_Tan
    
    ! 创建空间方法
    subroutine TheoryModifyInv_CreateSpace_Tan(this, InToothHightCount, InToothWidthCount)
        implicit none
        class(TheoryModifyInv_Tan)::this
        integer::InToothHightCount,InToothWidthCount
        
        call this%deleteSpace()   
        allocate(this%Surf(3,InToothHightCount,InToothWidthCount))
        call CreatCubicSplineSpace_Tan(2,InToothHightCount,this%Curve)
        this%CreatMethod=1
    end subroutine TheoryModifyInv_CreateSpace_Tan
    
    ! 删除空间方法
    subroutine TheoryModifyInv_DeleteSpace_Tan(this)
        implicit none
        class(TheoryModifyInv_Tan)::this
        call DeleteCubicSplineSpace(this%Curve)   
        if (this%CreatMethod .EQ. 1) then
            deallocate (this%Surf)
        end if
        this%CreatMethod=0
    end subroutine TheoryModifyInv_DeleteSpace_Tan
    
    ! 设置法向标识方法
    subroutine TheoryModifyInv_SetNormalPlus_Tan(this, InNormalPlus)
        implicit none
        class(TheoryModifyInv_Tan)::this
        integer::InNormalPlus
        
        this%NormalPlus = InNormalPlus
    end subroutine TheoryModifyInv_SetNormalPlus_Tan
    
    ! 兼容性函数 - 删除理论修正渐开线齿轮空间
    subroutine DeleteTheoryModifyInvGearSpace_Tan(ObjName)  
        implicit none
        type(TheoryModifyInv_Tan)::ObjName
        call ObjName%deleteSpace()
        return
    end subroutine DeleteTheoryModifyInvGearSpace_Tan
    
    ! 兼容性函数 - 创建理论修正渐开线齿轮空间
    subroutine CreateTheoryModifyInvGearSpace_Tan(InToothHightCount,InToothWidthCount,ObjName)  
        implicit none
        integer::InToothHightCount,InToothWidthCount
        type(TheoryModifyInv_Tan)::ObjName
        call ObjName%createSpace(InToothHightCount, InToothWidthCount)
        return
    end subroutine CreateTheoryModifyInvGearSpace_Tan
    
end module TAN_TheoryModifyInv
