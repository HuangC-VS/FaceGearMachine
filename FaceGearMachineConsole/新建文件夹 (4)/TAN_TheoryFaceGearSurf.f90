module TAN_TheoryFaceGearSurf
    use TAN_CubicSurf
    implicit none
    
    type::TheoryFaceGearSurf_Tan
        type(CubicSurf_Tan)::Surf
        real,pointer::Theta1Table(:,:),TTable(:,:)
        integer::CreatMethod=0
    end type

contains
    !理论面齿轮空间创建
    subroutine DeleteTheoryFaceGearSurfSpace_Tan(ObjName)  
    implicit none
    type(TheoryFaceGearSurf_Tan)::ObjName
    call DeleteCubicSurfSpace(ObjName%Surf)   
    if (ObjName%CreatMethod .EQ. 1) then
        deallocate (ObjName%Theta1Table)
        deallocate (ObjName%TTable)
    end if
    ObjName%CreatMethod=0
    return
    end subroutine DeleteTheoryFaceGearSurfSpace_Tan
    
    subroutine CreateTheoryFaceGearSurfSpace_Tan(InRCount,InHCount,ObjName)  
    implicit none
    integer::InRCount,InHCount
    type(TheoryFaceGearSurf_Tan)::ObjName
    call DeleteTheoryFaceGearSurfSpace_Tan(ObjName)   
    allocate(ObjName%Theta1Table(InRCount,InHCount))
    allocate(ObjName%TTable(InRCount,InHCount))
    call CreatCubicSurfSpace(3,InRCount,InHCount,ObjName%Surf)
    ObjName%CreatMethod=1
    return
    end subroutine CreateTheoryFaceGearSurfSpace_Tan

end module TAN_TheoryFaceGearSurf