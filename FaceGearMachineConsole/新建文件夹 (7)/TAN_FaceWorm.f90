module TAN_FaceWorm
    use TAN_CubicSurf
    use vector_array_module
    implicit none
    
    type::FaceWorm_Tan        
        real::Da=0d0,Dm=0d0,Rm=0d0, XOffset=0d0  ! XOffset will be used for WormXOffset
        real::LeadAngle=0d0!导程角
        integer::SpiralNotation=-1!旋向标识，-1右旋，1左旋
        real::N=1  ! WormN -> N (moved from FaceGear_Tan)
        type(CubicSurf_Tan)::Surf
        real,pointer::CoorTable(:,:,:)!前三维坐标点，4-ThetaG1
        type(vector_array_real)::InvProfile
        integer::CreatMethod=0
    contains
        procedure DefinePara=>FaceWorm_DefinePara_Tan
    end type FaceWorm_Tan

contains
    !定义蜗杆参数
    subroutine FaceWorm_DefinePara_Tan(this,InWormN)
    implicit none
    class(FaceWorm_Tan)::this
    real::InWormN
    this%N=InWormN
    return
    end subroutine FaceWorm_DefinePara_Tan

    !理论面齿轮空间创建
    subroutine DeleteWormSpace_Tan(ObjName)  
    implicit none
    type(FaceWorm_Tan)::ObjName
    call DeleteCubicSurfSpace(ObjName%Surf)   
    if (ObjName%CreatMethod .EQ. 1) then
        deallocate (ObjName%CoorTable)
    end if
    call ObjName%InvProfile%destroy()
    ObjName%CreatMethod=0
    return
    end subroutine DeleteWormSpace_Tan
    
    subroutine CreateWormSpace_Tan(InThetaG2Count,InHCount,ObjName)  
    implicit none
    type(FaceWorm_Tan)::ObjName
    integer::InThetaG2Count,InHCount
    call DeleteWormSpace_Tan(ObjName)  
    call CreatCubicSurfSpace(3,InThetaG2Count,InHCount,ObjName%Surf)
    allocate (ObjName%CoorTable(4,InThetaG2Count,InHCount))
    call ObjName%InvProfile%init(4,100)
    ObjName%CreatMethod=1
    return
    end subroutine CreateWormSpace_Tan

end module TAN_FaceWorm