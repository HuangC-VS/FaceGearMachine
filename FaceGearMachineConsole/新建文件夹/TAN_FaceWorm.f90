module TAN_FaceWorm
    use TAN_CubicSurf
    use vector_array_module
    implicit none
    
    type::FaceWorm_Tan        
        real::Da=0d0,Dm=0d0,Rm=0d0, XOffset=0d0
        real::LeadAngle=0d0!螺旋角
        integer::SpiralNotation=-1!螺旋标识，-1左旋，1右旋
        type(CubicSurf_Tan)::Surf
        real,pointer::CoorTable(:,:,:)!前三维坐标点，4-ThetaG1
        type(vector_array_real)::InvProfile
        integer::CreatMethod=0
    contains
        procedure::init=>FaceWorm_Init_Tan
        procedure::destroy=>FaceWorm_Destroy_Tan
        procedure::createSpace=>FaceWorm_CreateSpace_Tan
        procedure::deleteSpace=>FaceWorm_DeleteSpace_Tan
        procedure::define=>FaceWorm_Define_Tan
        final::FaceWorm_AutoDestroy_Tan
    end type FaceWorm_Tan
    
    contains
    
    ! 初始化方法
    subroutine FaceWorm_Init_Tan(this, InDaWorm, InSpiralNotation, ha1, rm1, i1w)
        implicit none
        class(FaceWorm_Tan)::this
        real::InDaWorm, ha1, rm1, i1w
        integer::InSpiralNotation
        
        call this%destroy()
        this%Da=InDaWorm
        this%SpiralNotation=InSpiralNotation
        this%Dm=this%Da-2*ha1
        this%Rm=this%Dm/2
        this%XOffset=rm1-this%Rm
        this%LeadAngle=-this%SpiralNotation*atan(rm1/(this%Rm)*i1w)
    end subroutine FaceWorm_Init_Tan
    
    ! 销毁方法
    subroutine FaceWorm_Destroy_Tan(this)
        implicit none
        class(FaceWorm_Tan)::this
        call this%deleteSpace()
    end subroutine FaceWorm_Destroy_Tan
    
    ! 自动销毁方法
    subroutine FaceWorm_AutoDestroy_Tan(this)
        implicit none
        type(FaceWorm_Tan)::this
        call this%destroy()
        return
    end subroutine FaceWorm_AutoDestroy_Tan
    
    ! 创建空间方法
    subroutine FaceWorm_CreateSpace_Tan(this, InThetaG2Count, InHCount)
        implicit none
        class(FaceWorm_Tan)::this
        integer::InThetaG2Count,InHCount
        
        call this%deleteSpace()  
        call CreatCubicSurfSpace(3,InThetaG2Count,InHCount,this%Surf)
        allocate (this%CoorTable(4,InThetaG2Count,InHCount))
        call this%InvProfile%init(4,100)
        this%CreatMethod=1
    end subroutine FaceWorm_CreateSpace_Tan
    
    ! 删除空间方法
    subroutine FaceWorm_DeleteSpace_Tan(this)
        implicit none
        class(FaceWorm_Tan)::this
        call DeleteCubicSurfSpace(this%Surf)   
        if (this%CreatMethod .EQ. 1) then
            deallocate (this%CoorTable)
        end if
        call this%InvProfile%destroy()
        this%CreatMethod=0
    end subroutine FaceWorm_DeleteSpace_Tan
    
    ! 定义参数方法
    subroutine FaceWorm_Define_Tan(this, InDaWorm, InSpiralNotation, ha1, rm1, i1w)
        implicit none
        class(FaceWorm_Tan)::this
        real::InDaWorm, ha1, rm1, i1w
        integer::InSpiralNotation
        
        call this%init(InDaWorm, InSpiralNotation, ha1, rm1, i1w)
    end subroutine FaceWorm_Define_Tan
    
    ! 兼容性函数 - 删除蜗杆空间
    subroutine DeleteWormSpace_Tan(ObjName)  
        implicit none
        type(FaceWorm_Tan)::ObjName
        call ObjName%deleteSpace()
        return
    end subroutine DeleteWormSpace_Tan
    
    ! 兼容性函数 - 创建蜗杆空间
    subroutine CreateWormSpace_Tan(InThetaG2Count,InHCount,ObjName)  
        implicit none
        type(FaceWorm_Tan)::ObjName
        integer::InThetaG2Count,InHCount
        call ObjName%createSpace(InThetaG2Count, InHCount)
        return
    end subroutine CreateWormSpace_Tan
    
    ! 兼容性函数 - 定义蜗杆参数
    subroutine DefineFaceWormPara_Tan(InDaWorm,InSpiralNotation,OutFaceGear)
        implicit none
        real::InDaWorm
        integer::InSpiralNotation
        ! 注意：这里需要前向声明或者移除这个函数，因为FaceGear_Tan类型在另一个模块中
        ! 这个函数应该移到主模块中
        return
    end subroutine DefineFaceWormPara_Tan
    
end module TAN_FaceWorm
