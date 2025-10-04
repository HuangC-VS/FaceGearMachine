module TAN_TheoryModifyInv
    use TAN_CubicSpline
    implicit none
    
    type::TheoryModifyInv_Tan
        type(Spline_Tan)::Curve!2维曲线
        real,pointer::Surf(:,:,:)
        integer::NormalPlus=1
        integer::CreatMethod=0
    end type

contains
    !理论修整渐开线齿轮空间创建
    subroutine DeleteTheoryModifyInvGearSpace_Tan(ObjName)  
    implicit none
    type(TheoryModifyInv_Tan)::ObjName
    call DeleteCubicSplineSpace(ObjName%Curve)   
    if (ObjName%CreatMethod .EQ. 1) then
        deallocate (ObjName%Surf)
    end if
    ObjName%CreatMethod=0
    return
    end subroutine DeleteTheoryModifyInvGearSpace_Tan
    
    subroutine CreateTheoryModifyInvGearSpace_Tan(InToothHightCount,InToothWidthCount,ObjName)  
    implicit none
    integer::InToothHightCount,InToothWidthCount
    type(TheoryModifyInv_Tan)::ObjName
    call DeleteTheoryModifyInvGearSpace_Tan(ObjName)   
    allocate(ObjName%Surf(3,InToothHightCount,InToothWidthCount))
    call CreatCubicSplineSpace_Tan(2,InToothHightCount,ObjName%Curve)
    ObjName%CreatMethod=1
    return
    end subroutine CreateTheoryModifyInvGearSpace_Tan

end module TAN_TheoryModifyInv