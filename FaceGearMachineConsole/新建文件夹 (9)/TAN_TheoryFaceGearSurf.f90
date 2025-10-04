module TAN_TheoryFaceGearSurf
    use TAN_CubicSurf
    use TAN_BasicCoef
    implicit none
    
    type::TheoryFaceGearSurf_Tan
        type(CubicSurf_Tan)::Surf
        real,pointer::Theta1Table(:,:),TTable(:,:)
        integer::CreatMethod=0
        ! Properties moved from FaceGear_Tan with name changes
        real::ZZ=86                     ! z2 -> ZZ
        real::FaceGearRMin=162, FaceGearRMax=182, FaceGearRMean
        real::InitialAngle=0           ! ThoeryFaceRotAng -> InitialAngle
        real::delta=0                  ! delta2 -> delta
        real::TransDistance            ! TransDistance (moved from FaceGear_Tan)
        ! New properties moved from FaceGear_Tan
        real::BB=25!齿宽
        real::beta=-90*Degree!螺旋角
        integer::SideNotation=1!面标识,1对应正向加工面，-1对应负向加工面
        ! Parameters consistent with Inv_Tan
        real::mmn=4!模数
        real::alphan=25*Degree!压力角
    contains
        procedure DefinePara=>TheoryFaceGearSurf_DefinePara_Tan
        procedure CalcPara=>TheoryFaceGearSurf_CalcPara_Tan
    end type

contains
    !定义面齿轮曲面参数
    subroutine TheoryFaceGearSurf_DefinePara_Tan(this,InSideNotation,Inalphan,InMmn,InZ2,Inbeta,InBB)
    implicit none
    class(TheoryFaceGearSurf_Tan)::this
    integer::InSideNotation
    real::Inalphan,InMmn,InZ2,Inbeta,InBB
    this%SideNotation=InSideNotation
    this%alphan=Inalphan
    this%mmn=InMmn
    this%ZZ=InZ2
    this%beta=Inbeta
    this%BB=InBB
    return
    end subroutine TheoryFaceGearSurf_DefinePara_Tan

    !计算面齿轮曲面参数
    subroutine TheoryFaceGearSurf_CalcPara_Tan(this,InZ1,InStandardInvInitialAngle,InI21)
    implicit none
    class(TheoryFaceGearSurf_Tan)::this
    real::InZ1,InStandardInvInitialAngle,InI21
    
    ! 计算面齿轮相关参数
    this%delta=ATAN(this%ZZ/InZ1)
    this%FaceGearRMean=this%ZZ*this%mmn/2
    this%FaceGearRMin=this%FaceGearRMean-this%BB/2
    this%FaceGearRMax=this%FaceGearRMean+this%BB/2
    this%InitialAngle=InStandardInvInitialAngle*InI21
    
    return
    end subroutine TheoryFaceGearSurf_CalcPara_Tan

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