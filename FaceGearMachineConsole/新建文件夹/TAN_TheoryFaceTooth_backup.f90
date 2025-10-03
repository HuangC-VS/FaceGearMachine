    module TAN_FaceGearRoller
    implicit none
    type::FaceRoller_Tan
        real::Dg=0d0,alphan=0d0, CorrectAngle=0d0,Sg=0d0,Hg=0d0,Tg=0d0
        real::Rm=75d0!理论节半径
        real::Rca,Rcm=0d0!加工节半径
    contains
    end type
    contains
    subroutine DefineFaceRollerPara_Tan(InDg,InAlphan,InSg,InHg,InTg,InToothAlphan,Roller)
    implicit none
    real::InDg,InAlphan,InSg,InHg,InTg 
    real::InToothAlphan!要加工的齿形压力角,有正负，根据正负确定了加工边和倾角
    type(FaceRoller_Tan)::Roller
    Roller%Dg=InDg    
    Roller%alphan=InAlphan
    Roller%Sg=InSg
    Roller%Hg=InHg
    Roller%Tg=InTg
    Roller%CorrectAngle=SIGN(abs(InToothAlphan)-abs(Roller%alphan),InToothAlphan)
    Roller%rca=Roller%Dg/2-Roller%Hg
    !Roller%rcm=FGetRcm_Tan(Roller%rca,hf1, Roller%alphan, Roller%CorrectAngle)    
    return
    end subroutine
    
    !刀倾后实际节圆半径
    function FGetRcm_Tan(RollerRa, TheoryH, Rollalphan, CorrectAngle) result(val)
    implicit none
    real:: RollerRa, TheoryH, Rollalphan, CorrectAngle
    real :: val
    real :: denominator  
    ! 计算分母
    denominator = cos(CorrectAngle + Rollalphan)  
    ! 计算表达式
    val = RollerRa - TheoryH * cos(Rollalphan) / denominator
    end function FGetRcm_Tan    
    end module

    module TAN_TheoryFaceTooth
    !use iso_c_binding, only: c_ptr, c_f_pointer,c_loc
    use iso_c_binding, only: c_ptr, c_f_pointer,c_loc
    use vector_array_module
    use TAN_BasicCoef
    use TAN_CubicSurf
    use TAN_CubicSpline
    use TAN_TheoryInvGear
    implicit none
    type::FaceCutPara_Tan
        real::cc=0d0, itg, aa=0d0, ToothAngleAxisOffset=0d0, ToothHeightAxisOffset
        real,allocatable::ItgCoef(:)!传动比插值系数
    contains
        procedure::GetUz!传动比函数
        procedure::GetUzD1!传动比函数导数
        procedure::init=>FaceCutPara_Init_Tan
        procedure::destroy=>FaceCutPara_Destroy_Tan
        final::FaceCutPara_AutoDestroy_Tan
    end type
    
    type::FaceRoller_Tan
        real::Dg=0d0,alphan=0d0, CorrectAngle=0d0,Sg=0d0,Hg=0d0,Tg=0d0
        real::Rm=75d0!理论节半径
        real::Rca,Rcm=0d0!加工节半径
    end type
    type::FaceWorm_Tan        
        real::Da=0d0,Dm=0d0,Rm=0d0, XOffset=0d0
        real::LeadAngle=0d0!导程角
        integer::SpiralNotation=-1!旋向标识，-1右旋，1左旋
        type(CubicSurf_Tan)::Surf
        real,pointer::CoorTable(:,:,:)!前三维坐标点，4-ThetaG1
        type(vector_array_real)::InvProfile
        integer::CreatMethod=0
    end type FaceWorm_Tan
    type::TheoryFaceGearSurf_Tan
        type(CubicSurf_Tan)::Surf
        real,pointer::Theta1Table(:,:),TTable(:,:)
        integer::CreatMethod=0
    end type
    type::TheoryModifyInv_Tan
        type(Spline_Tan)::Curve!2维曲线
        real,pointer::Surf(:,:,:)
        integer::NormalPlus=1
        integer::CreatMethod=0
    end type
    type::FaceGear_Tan
        real::beta=-90*Degree
        real::alphan=25*Degree
        real::mmn=4
        real::z1=23
        real::z2=86
        real::BB=25
        real::haX=1.25
        real::hfX=1
        real::WormN=1
        real::TransDistance
        real::i21
        real::i1w
        real::i2w
        real::iw1
        real::iw2
        real::iwg2!第六步加工时虚拟齿轮与蜗杆传动比
        real::delta1,delta2!面齿轮节锥角
        real::ha1,hf1,dm1,da1,df1,rm1,ra1,rf1
        real::tInDf1,tInDm1,tInDa1
        !real::rb
        real::SemiToothThickness
        real::FaceGearRMin=162, FaceGearRMax=182, FaceGearRMean
        !real::InvRotAngle=0!保证面齿轮齿面在节点位置啮合时的初始转角
        real::ThoeryFaceRotAng=0!保证面齿轮齿面在节点位置啮合时的面齿轮初始转角
        integer::SideNotation=1!面标识,1对应正向加工面，-1对应负向加工面        
        real::WormXOffset=0
        type(Inv_Tan)::StandardInv
        type(TheoryFaceGearSurf_Tan)::ThoeryFaceGear
        type(TheoryModifyInv_Tan)::ThoeryModifyInvGear
        type(FaceCutPara_Tan)::CutPara
        type(FaceRoller_Tan)::Roller
        type(FaceWorm_Tan)::Worm
        !辅助计算项
        real::cos_a
        real::sin_a
        real::cos2_a
        real::sin2_a
        real::cos_sin_a
        integer::CreatMethod=0
    contains 
    procedure M1SwForMachinePlusCoor
    end type FaceGear_Tan
    

    !real,pointer::m01(:,:)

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
    this%ItgCoef(3)=0d0   
    this%ItgCoef(2)=InItg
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
    ans=this%ItgCoef(2)*InThetaG+this%ItgCoef(3)*InThetaG*2
    end function GetUzD1
    
    !region === 参数定义 ===    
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
    
    
    
    
    !删除齿轮空间
    subroutine DeleteTheorySurfSpace_Tan(FaceSurfName)    
    implicit none
    type(FaceGear_Tan)::FaceSurfName
    call DeleteTheoryFaceGearSurfSpace_Tan(FaceSurfName%ThoeryFaceGear)    
    call DeleteTheoryModifyInvGearSpace_Tan(FaceSurfName%ThoeryModifyInvGear)   
    call DeleteWormSpace_Tan(FaceSurfName%Worm) 
    FaceSurfName%CreatMethod=0
    return
    end subroutine
    !
    !subroutine CreateTheorySurfSpace_Tan(InRCount,InHCount,FaceSurfName)
    !implicit none
    !integer::InRCount,InHCount
    !type(FaceGear_Tan)::FaceSurfName
    !call DeleteTheorySurfSpace_Tan(FaceSurfName)    
    !allocate(FaceSurfName%ThoeryFaceTheta1Table(InRCount,InHCount))
    !allocate(FaceSurfName%ThoeryFaceTTable(InRCount,InHCount))
    !call CreatCubicSurfSpace(3,InRCount,InHCount,FaceSurfName%ThoeryFaceSurf)
    !FaceSurfName%CreatMethod=1
    !return
    !end subroutine
    
    subroutine DefineFaceTheoryToothPara_Tan(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHaX,InHfX,InWormN,OutFaceGear)
    implicit none
    integer::InSideNotation
    real::Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHaX,InHfX,InWormN
    type(FaceGear_Tan)::OutFaceGear
    OutFaceGear%SideNotation=InSideNotation
    OutFaceGear%beta=Inbeta
    OutFaceGear%alphan=Inalphan
    OutFaceGear%mmn=InMn
    OutFaceGear%z1=InZ1
    OutFaceGear%z2=InZ2
    OutFaceGear%BB=InBB
    OutFaceGear%haX=InHaX
    OutFaceGear%hfX=InHfX
    OutFaceGear%WormN=InWormN    
    return
    end subroutine
    
    subroutine DefineFaceRollerPara_Tan(InDg,InAlphan,InSg,InHg,InTg,OutFaceGear)
    implicit none
    real::InDg,InAlphan,InSg,InHg,InTg
    type(FaceGear_Tan)::OutFaceGear
    OutFaceGear%Roller%Dg=InDg    
    OutFaceGear%Roller%alphan=InAlphan
    OutFaceGear%Roller%Sg=InSg
    OutFaceGear%Roller%Hg=InHg
    OutFaceGear%Roller%Tg=InTg
    OutFaceGear%Roller%CorrectAngle=OutFaceGear%SideNotation*(abs(OutFaceGear%alphan)-abs(OutFaceGear%Roller%alphan))
    OutFaceGear%Roller%rca=OutFaceGear%Roller%Dg/2-OutFaceGear%Roller%Hg
    OutFaceGear%Roller%rcm=FGetRcm_Tan(OutFaceGear%Roller%rca, OutFaceGear%hf1, OutFaceGear%Roller%alphan, OutFaceGear%Roller%CorrectAngle)    
    return
    end subroutine
    !刀倾后实际节圆半径
    function FGetRcm_Tan(RollerRa, TheoryH, Rollalphan, CorrectAngle) result(val)
    implicit none
    real:: RollerRa, TheoryH, Rollalphan, CorrectAngle
    real :: val
    real :: denominator  
    ! 计算分母
    denominator = cos(CorrectAngle + Rollalphan)  
    ! 计算表达式
    val = RollerRa - TheoryH * cos(Rollalphan) / denominator
    end function FGetRcm_Tan
    
    
    subroutine DefineFaceWormPara_Tan(InDaWorm,InSpiralNotation,OutFaceGear)
    implicit none
    real::InDaWorm
    integer::InSpiralNotation
    type(FaceGear_Tan)::OutFaceGear
    
    OutFaceGear%Worm%Da=InDaWorm
    OutFaceGear%Worm%SpiralNotation=InSpiralNotation
    OutFaceGear%Worm%Dm=OutFaceGear%Worm%Da-2*OutFaceGear%ha1
    OutFaceGear%Worm%Rm=OutFaceGear%Worm%Dm/2
    OutFaceGear%Worm%XOffset=OutFaceGear%rm1-OutFaceGear%Worm%Rm
    OutFaceGear%Worm%LeadAngle=-OutFaceGear%Worm%SpiralNotation*atan(OutFaceGear%rm1/(OutFaceGear%Worm%Rm)*OutFaceGear%i1w)
    return
    end subroutine DefineFaceWormPara_Tan
    
    !endregion === 参数定义 ===
    
    
    !region === 第一步 理论面齿轮 === 
    subroutine CalTheoryFaceToothParaWithoutPara_Tan(OutFaceGear)
    use TAN_TheoryInvGear
    implicit none
    type(FaceGear_Tan)::OutFaceGear
    OutFaceGear%i21 = OutFaceGear%z1/ OutFaceGear%z2
    OutFaceGear%i1w = OutFaceGear%WormN/OutFaceGear%z1
    OutFaceGear%i2w = OutFaceGear%WormN/OutFaceGear%z2
    OutFaceGear%delta1=ATAN(OutFaceGear%z1/OutFaceGear%z2)!面齿轮节锥角,目前只适用于90度的情况
    OutFaceGear%delta2=ATAN(OutFaceGear%z2/OutFaceGear%z1)
    OutFaceGear%ha1=OutFaceGear%haX*OutFaceGear%mmn
    OutFaceGear%hf1=OutFaceGear%hfX*OutFaceGear%mmn
    OutFaceGear%dm1=OutFaceGear%z1 * OutFaceGear%mmn
    OutFaceGear%da1=OutFaceGear%dm1+2*OutFaceGear%ha1
    OutFaceGear%df1=OutFaceGear%dm1-2*OutFaceGear%hf1
    OutFaceGear%rm1=OutFaceGear%dm1/2
    OutFaceGear%ra1=OutFaceGear%da1/2
    OutFaceGear%rf1=OutFaceGear%df1/2
    !OutFaceGear%rb=
    OutFaceGear%StandardInv%rb=OutFaceGear%dm1/2*COS(OutFaceGear%alphan) 
    OutFaceGear%FaceGearRMean=OutFaceGear%z2*OutFaceGear%mmn/2
    OutFaceGear%FaceGearRMin=OutFaceGear%FaceGearRMean-OutFaceGear%BB/2
    OutFaceGear%FaceGearRMax=OutFaceGear%FaceGearRMean+OutFaceGear%BB/2
    OutFaceGear%tInDf1=GetInvParaByRadius_Tan(OutFaceGear%rf1, OutFaceGear%SideNotation*0.1, OutFaceGear%StandardInv%rb)
    OutFaceGear%tInDm1=GetInvParaByRadius_Tan(OutFaceGear%rm1, OutFaceGear%SideNotation*0.1, OutFaceGear%StandardInv%rb)
    OutFaceGear%tInDa1=GetInvParaByRadius_Tan(OutFaceGear%ra1, OutFaceGear%SideNotation*0.1, OutFaceGear%StandardInv%rb)
    OutFaceGear%StandardInv%InitialAngle=IniRotFor_Tan(OutFaceGear%rm1,OutFaceGear%StandardInv%rb,OutFaceGear%SideNotation) 
    OutFaceGear%ThoeryFaceRotAng=OutFaceGear%StandardInv%InitialAngle*OutFaceGear%i21
    OutFaceGear%CutPara%ToothHeightAxisOffset=OutFaceGear%rm1
    OutFaceGear%iwg2=1/OutFaceGear%i1w*OutFaceGear%Worm%SpiralNotation
    OutFaceGear%SemiToothThickness=pi*OutFaceGear%rm1/OutFaceGear%z1
    OutFaceGear%ThoeryModifyInvGear%NormalPlus=-SIGN(1d0,OutFaceGear%alphan)
    !这里是否要考虑正负？
    call OutFaceGear%CutPara%init(OutFaceGear%rm1)
    OutFaceGear%CutPara%itg=OutFaceGear%rm1
    OutFaceGear%cos_a =cos( OutFaceGear%alphan)
    OutFaceGear%sin_a = sin(OutFaceGear%alphan)
    OutFaceGear%cos2_a = OutFaceGear%cos_a**2
    OutFaceGear%sin2_a = OutFaceGear%sin_a**2
    OutFaceGear%cos_sin_a = OutFaceGear%cos_a * OutFaceGear%sin_a  
    return
    end subroutine
    subroutine CalTheoryFaceToothPara_Tan(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,InWormN,OutFaceGear)    
    implicit none
    integer::InSideNotation!
    real::Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,InWormN
    type(FaceGear_Tan)::OutFaceGear
    call DefineFaceTheoryToothPara_Tan(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,InWormN,OutFaceGear)
    call CalTheoryFaceToothParaWithoutPara_Tan(OutFaceGear)    
    return
    end subroutine
    
    !面齿轮方程
    subroutine FaceGearSurf_Tan(theta1, t, h, rb, beta, i21,OutCoor)
    implicit none
    real::theta1, t, h, rb, beta, i21
    real::OutCoor(:)
    real::costheta1,sintheta1,cost,sint,cosbeta,sinbeta,cosi21theta,sini21theta,costtheta1,sinttheta1   
    costheta1=COS(theta1)
    sintheta1=SIN(theta1)
    cost=COS(t)
    sint=SIN(t)
    cosbeta=COS(beta)
    sinbeta=SIN(beta)
    cosi21theta=COS(i21*theta1)
    sini21theta=SIN(i21*theta1)
    costtheta1=COS(t-theta1)
    sinttheta1=sin(t-theta1)
    OutCoor(1)=cosi21theta*h*sinbeta + rb*sini21theta*(sinttheta1 - costtheta1*t) - cosbeta*cosi21theta*rb*(costtheta1 + sinttheta1*t)
    OutCoor(2)=-(h*sinbeta*sini21theta) + rb*(cosi21theta*costheta1 + cosbeta*sini21theta*sintheta1)*(sint - cost*t) - rb*(-(cosbeta*costheta1*sini21theta) + cosi21theta*sintheta1)*(cost + sint*t)
    OutCoor(3)=cosbeta*h + rb*sinbeta*(costtheta1 + sinttheta1*t)    
    return
    end subroutine
    subroutine ExplicitFaceGearSurf_Tan(theta1, t, rb, beta, i21,OutCoor)
    implicit none
    real::theta1, t,  rb, beta, i21,OutCoor(:)
    real::h
    real::costheta1,sintheta1,cost,sint,cosbeta,sinbeta,cosi21theta,sini21theta,costtheta1,sinttheta1   
    costheta1=COS(theta1)
    sintheta1=SIN(theta1)
    cost=COS(t)
    sint=SIN(t)
    cosbeta=COS(beta)
    sinbeta=SIN(beta)
    cosi21theta=COS(i21*theta1)
    sini21theta=SIN(i21*theta1)
    costtheta1=COS(t-theta1)
    sinttheta1=sin(t-theta1)
    h=((-1 + cosbeta*i21)*rb/sinbeta/costtheta1)/i21
    OutCoor(1)=cosi21theta*h*sinbeta + rb*sini21theta*(sinttheta1 - costtheta1*t) - cosbeta*cosi21theta*rb*(costtheta1 + sinttheta1*t)
    OutCoor(2)=-(h*sinbeta*sini21theta) + rb*(cosi21theta*costheta1 + cosbeta*sini21theta*sintheta1)*(sint - cost*t) - rb*(-(cosbeta*costheta1*sini21theta) + cosi21theta*sintheta1)*(cost + sint*t)
    OutCoor(3)=cosbeta*h + rb*sinbeta*(costtheta1 + sinttheta1*t)    
    return
    end subroutine
    subroutine CalTAndTheta1Aboutfyd_Tan(fyd, H, rb, beta, i21,OutT,OutTheta1)
    use TAN_BasicMath
    implicit none
    real::fyd, H, rb, beta, i21,OutT,OutTheta1
    OutT=Cot(fyd) + (Csc(beta)*Csc(fyd)*(-(H*i21) + rb*(-1 + i21*Cos(beta))*Cot(beta)*Sec(fyd)))/(i21*rb)
    OutTheta1=OutT+fyd
    return
    end subroutine
    real function FaceGearREquByFyd(fyd, HH, rb, beta, i21) result(ans)
    implicit none
    real::fyd, HH, rb, beta, i21
    real::theta1, t
    real::tmpX,tmpY,h
    real::costheta1,sintheta1,cost,sint,cosbeta,sinbeta,cosi21theta,sini21theta,costtheta1,sinttheta1  
    call CalTAndTheta1Aboutfyd_Tan(fyd, HH, rb, beta, i21,t,theta1)
    costheta1=COS(theta1)
    sintheta1=SIN(theta1)
    cost=COS(t)
    sint=SIN(t)
    cosbeta=COS(beta)
    sinbeta=SIN(beta)
    cosi21theta=COS(i21*theta1)
    sini21theta=SIN(i21*theta1)
    costtheta1=COS(t-theta1)
    sinttheta1=sin(t-theta1)
    h=((-1 + cosbeta*i21)*rb/sinbeta/costtheta1)/i21
    tmpX=cosi21theta*h*sinbeta + rb*sini21theta*(sinttheta1 - costtheta1*t) - cosbeta*cosi21theta*rb*(costtheta1 + sinttheta1*t)
    tmpY=-(h*sinbeta*sini21theta) + rb*(cosi21theta*costheta1 + cosbeta*sini21theta*sintheta1)*(sint - cost*t) - rb*(-(cosbeta*costheta1*sini21theta) + cosi21theta*sintheta1)*(cost + sint*t)
    ans=SQRT(tmpX**2+tmpY**2)
    return
    end function
    !面齿轮齿面
    !通过最优化方法来求fyd
    real function AuxiliaryGetFydByFaceR_Tan(InVar,InFuncObjPrtList) result (ans)
    implicit none
    real::InVar(:)
    type(c_ptr),optional::InFuncObjPrtList(:)  
    REAL,pointer::tmpRadius,tmpHH,tmprb,tmpbeta,tmpi21
    call c_f_pointer(InFuncObjPrtList(1), tmpRadius)  
    call c_f_pointer(InFuncObjPrtList(2), tmpHH)
    call c_f_pointer(InFuncObjPrtList(3), tmprb)
    call c_f_pointer(InFuncObjPrtList(4), tmpbeta)
    call c_f_pointer(InFuncObjPrtList(5), tmpi21)
    ans=FaceGearREquByFyd(InVar(1), tmpHH, tmprb, tmpbeta, tmpi21)- tmpRadius
    ans=ans*ans
    return
    end function AuxiliaryGetFydByFaceR_Tan
    real function GetFydByRH_Tan(InRR,InHH, rb, beta, i21) result(ans)
    use TAN_NumericOptimization
    implicit none
    real,target::InRR,InHH, rb, beta, i21
    real,pointer:: pVar(:)
    type(c_ptr),pointer::pTempFuncObjPrtList(:)
    allocate(pVar(1))
    allocate(pTempFuncObjPrtList(5))
    !封包
    pTempFuncObjPrtList(1)=c_loc(InRR)
    pTempFuncObjPrtList(2)=c_loc(InHH)
    pTempFuncObjPrtList(3)=c_loc(rb)
    pTempFuncObjPrtList(4)=c_loc(beta)
    pTempFuncObjPrtList(5)=c_loc(i21)
    pVar(1)=-1d0
    !call FindScalarEquRootByIteration_Tan(AuxiliaryGetFydByFaceR_Tan,pVar,pTempFuncObjPrtList)
    ans=FindMinValueWithoutConstrain_Tan(AuxiliaryGetFydByFaceR_Tan,pVar,pTempFuncObjPrtList)
    ans=pVar(1)    
    deallocate(pVar)
    deallocate(pTempFuncObjPrtList)
    return
    end function
    subroutine GenTheroyFaceSurfByRH_Tan(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount,InFaceObj,OutObj)
    use TAN_BasicFunction
    use TAN_NumericAlgebra
    implicit none
    real::InRmin,InRMax,InHMin,InHMax
    integer::InRCount,InHCount
    type(FaceGear_Tan)::InFaceObj
    type(TheoryFaceGearSurf_Tan)::OutObj
    real,pointer::pTmpRList(:),pTmpHList(:),pTmpPoint(:,:,:)!,pTmpFydTable(:,:)
    real::TmpFyd
    integer::i,j
    !call CreateTheorySurfSpace_Tan(InRCount,InHCount,InFaceObj)    
    !生成求解对象
    !allocate(pTmpFydTable(InRCount,InHCount))
    allocate(pTmpPoint(3,InRCount,InHCount))
    call BuildArithmeticListAndCreatSpace_Tan(InRmin,InRMax,InRCount,pTmpRList)
    call BuildArithmeticListAndCreatSpace_Tan(InHMin,InHMax,InHCount,pTmpHList)
    call CreateTheoryFaceGearSurfSpace_Tan(InRCount,InHCount,OutObj)
    do i=1,InRCount
        do j=1,InHCount
            TmpFyd=GetFydByRH_Tan(pTmpRList(i),pTmpHList(j), InFaceObj%StandardInv%rb, InFaceObj%beta, InFaceObj%i21)
            call CalTAndTheta1Aboutfyd_Tan(TmpFyd, pTmpHList(j), InFaceObj%StandardInv%rb, InFaceObj%beta, InFaceObj%i21, InFaceObj%ThoeryFaceGear%TTable(i,j),InFaceObj%ThoeryFaceGear%Theta1Table(i,j))
            call ExplicitFaceGearSurf_Tan(InFaceObj%ThoeryFaceGear%Theta1Table(i,j), InFaceObj%ThoeryFaceGear%TTable(i,j), InFaceObj%StandardInv%rb, InFaceObj%beta, InFaceObj%i21, pTmpPoint(:,i,j))
            call RotVectorByAxisAtXY_Tan(InFaceObj%ThoeryFaceRotAng,pTmpPoint(1:2,i,j),pTmpPoint(1:2,i,j))
        end do
    end do    
    call BuildCubicSurfObject_Tan(pTmpRList,pTmpHList,pTmpPoint,OutObj%Surf)
    deallocate(pTmpPoint)
    deallocate(pTmpRList)
    deallocate(pTmpHList)
    !deallocate(pTmpFydTable)
    return
    end subroutine
    !endregion === 第一步 理论面齿轮 === 
    
    !region === 第三步 加工面齿轮 === 
    !理论修形加工渐开线齿轮方程,未验证，完全版,双参数
    !subroutine CalInvInSgXYCoorForTheoryModify_Tan(thetaG, h, ToothHeightAxisOffset,  cc, itg, a, ToothAngleAxisOffset, alphan,OutPoint)
    !implicit none
    !real:: h, ToothHeightAxisOffset, thetaG, cc, itg, a
    !real:: ToothAngleAxisOffset, alphan, fy
    !real :: OutPoint(4)
    !real :: term1, term2, tan_alphan
    !real :: cos_thetaG, sin_thetaG  
    !! 预先计算所有三角函数
    !cos_thetaG = cos(thetaG)
    !sin_thetaG = sin(thetaG)
    !tan_alphan = tan(alphan)  
    !! 计算重复使用的项
    !term1 = h + ToothHeightAxisOffset
    !term2 = cc + thetaG*(itg + a*thetaG) + ToothAngleAxisOffset + h*tan_alphan  
    !! 计算点坐标
    !OutPoint(1) = term1 * cos_thetaG + sin_thetaG * term2
    !OutPoint(2) = -term1 * sin_thetaG + cos_thetaG * term2
    !end subroutine CalInvInSgXYCoorForTheoryModify_Tan
    !!理论修形加工渐开线齿轮方程,简化版,其中ToothHeightAxisOffset = itg /. ToothAngleAxisOffset = 0,双参数
    !subroutine CalInvInSgXYCoorForTheoryModifySimple_Tan(thetaG, h, cc,  itg, a, alphan,OutPoint)
    !implicit none
    !real :: h, itg, thetaG, cc, a, alphan
    !real :: OutPoint(2)  ! 存储结果的数组 (X, Y)  
    !real :: term1, term2, tan_alphan
    !real :: cos_thetaG, sin_thetaG  ! 预先计算 thetaG 的三角函数  
    !! 预先计算常用三角函数值
    !cos_thetaG = cos(thetaG)
    !sin_thetaG = sin(thetaG)
    !tan_alphan = tan(alphan)  
    !! 计算重复使用的项
    !term1 = h + itg
    !term2 = cc + thetaG*(itg + a*thetaG) + h*tan_alphan  
    !! 计算点坐标
    !OutPoint(1) = term1 * cos_thetaG + sin_thetaG * term2
    !OutPoint(2) = -term1 * sin_thetaG + cos_thetaG * term2
    !end subroutine CalInvInSgXYCoorForTheoryModifySimple_Tan
    !计算理论修整渐开线，只由thetaGList得到,单参数
    subroutine CalInvInSgXYForTheoryModifySimpleByObj_Tan(thetaG, InFaceObj,point) 
      implicit none
      real :: thetaG, itg, a, alphan, cc
      type(FaceGear_Tan) ::InFaceObj
      real :: point(2)  
      real :: cos_t, sin_t, cos_a, sin_a, cos2_a, sin2_a, cos_sin_a
      real :: term  
      ! 预先计算三角函数值
      cos_t = COS(thetaG)
      sin_t = Sin(thetaG)
      cos_a = InFaceObj%cos_a 
      sin_a = InFaceObj%sin_a 
      cos2_a =InFaceObj%cos2_a
      sin2_a = InFaceObj%sin_a**2
      cos_sin_a = InFaceObj%cos_sin_a  
      itg=InFaceObj%CutPara%itg
      a=InFaceObj%CutPara%aa
      cc=InFaceObj%CutPara%cc
      alphan=InFaceObj%alphan     
      ! 计算重复使用的项
      term = cc + thetaG*(itg + a*thetaG)  
      ! 直接计算X坐标
      point(1) = cos_t * (itg + 2*a*thetaG*cos2_a - term*cos_sin_a) + cos_a * (term*cos_a + 2*a*thetaG*sin_a) * sin_t  
      ! 直接计算Y坐标
      point(2) = -itg * sin_t + cos2_a * (term*cos_t - 2*a*thetaG*sin_t) + cos_sin_a * (2*a*thetaG*cos_t + term*sin_t)
      !相当于CRtransform[zx, -Pi, 0, 0, 0]去乘
      point(1)=-point(1)
    end subroutine CalInvInSgXYForTheoryModifySimpleByObj_Tan
    !向量化计算理论修整渐开线，只由thetaGList得到
    subroutine  CalInvInSgXYListForTheoryModifySimple_Tan(thetaG_values, cc, itg, a, alphan, profile)
    real:: thetaG_values(:)
    real:: itg, a, alphan, cc
    real:: profile(2, size(thetaG_values))  
    real :: cos_a, sin_a, cos2_a, sin2_a, cos_sin_a
    real :: term
    integer :: i, n  
    ! 预先计算常量项（不依赖于thetaG）
    cos_a = cos(alphan)
    sin_a = sin(alphan)
    cos2_a = cos_a**2
    sin2_a = sin_a**2
    cos_sin_a = cos_a * sin_a  
    n = size(thetaG_values)  
    do i = 1, n
    ! 计算依赖于thetaG的项
        term = cc + thetaG_values(i)*(itg + a*thetaG_values(i))    
        ! 计算X坐标
        profile(1, i) = cos(thetaG_values(i)) * (itg + 2*a*thetaG_values(i)*cos2_a - term*cos_sin_a) + cos_a * ( term*cos_a + 2*a*thetaG_values(i)*sin_a ) * sin(thetaG_values(i))    
        ! 计算Y坐标
        profile(2, i) = -itg * sin(thetaG_values(i)) + cos2_a * ( term*cos(thetaG_values(i)) - 2*a*thetaG_values(i)*sin(thetaG_values(i)) ) + cos_sin_a * ( 2*a*thetaG_values(i)*cos(thetaG_values(i)) + term*sin(thetaG_values(i)))
        !相当于CRtransform[zx, -Pi, 0, 0, 0]去乘
        profile(1, i)=-profile(1, i)
    end do
    end subroutine CalInvInSgXYListForTheoryModifySimple_Tan
    !
    !
    !subroutine CalInvInSgXYCoorForTheoryModifySimple_Tan(thetaG, h, cc,  itg, a, alphan,OutPoint)
    !implicit none
    !real :: h, itg, thetaG, cc, a, alphan
    !real :: OutPoint(2)  ! 存储结果的数组 (X, Y)  
    !real :: term1, term2, tan_alphan
    !real :: cos_thetaG, sin_thetaG  ! 预先计算 thetaG 的三角函数  
    !! 预先计算常用三角函数值
    !cos_thetaG = cos(thetaG)
    !sin_thetaG = sin(thetaG)
    !tan_alphan = tan(alphan)  
    !! 计算重复使用的项
    !term1 = h + itg
    !term2 = cc + thetaG*(itg + a*thetaG) + h*tan_alphan  
    !! 计算点坐标
    !OutPoint(1) = term1 * cos_thetaG + sin_thetaG * term2
    !OutPoint(2) = -term1 * sin_thetaG + cos_thetaG * term2
    !end subroutine CalInvInSgXYCoorForTheoryModifySimple_Tan
    
    
    !求解啮合方程，通过测试，可以求解出h的解析式
    !对应NFModifyInvRadius[thetaG, NFhbythetaG[thetaG, fy], fy] ==  InvHeightList[[j]]
    function FTheoryModifyInvRadius_Tan(thetaG, cc, itg, a,alphan, ToothAngleAxisOffset,  ToothHeightAxisOffset) result(res)
    implicit none
    real:: thetaG, cc, itg, a, ToothAngleAxisOffset, alphan, ToothHeightAxisOffset
    real :: res
    real :: term1, term2, term3, expr1, expr2, tmpX, tmpY
  
      ! 计算中间项
      term1 = cc + thetaG*(itg + a*thetaG) + ToothAngleAxisOffset
      term2 = (-itg - 2*a*thetaG + ToothHeightAxisOffset)*cos(alphan)
      term3 = term1*sin(alphan)
  
      ! 计算中间表达式
      expr1 = term1 - sin(alphan)*(term2 + term3)
      expr2 = ToothHeightAxisOffset - cos(alphan)*(term2 + term3)
  
      ! 计算分量
      tmpX = -cos(thetaG)*expr1 + expr2*sin(thetaG)
      tmpY = cos(thetaG)*expr2 + expr1*sin(thetaG)
  
      ! 最终结果
      res = sqrt(tmpX**2 + tmpY**2)
    end function FTheoryModifyInvRadius_Tan    
    
    real function FTheoryModifyInvRadiusWithObj_Tan(thetaG, InFaceObj) result(res)
    implicit none
    real:: thetaG
    type(FaceGear_Tan)::InFaceObj
    res=FTheoryModifyInvRadius_Tan(thetaG, InFaceObj%CutPara%cc, InFaceObj%CutPara%itg, InFaceObj%CutPara%aa,InFaceObj%alphan, InFaceObj%CutPara%ToothAngleAxisOffset,  InFaceObj%CutPara%ToothHeightAxisOffset)
    return
    end function FTheoryModifyInvRadiusWithObj_Tan
    !求解啮合方程，根据渐开线齿轮半径求ThetaG
    real function AuxiliaryGetModifyThetaGdByInvR_Tan(InVar,InFuncObjPrtList) result (ans)
    implicit none
    real::InVar(:)
    type(c_ptr),optional::InFuncObjPrtList(:)  
    type(FaceGear_Tan),pointer::tmpFaceGear
    REAL,pointer::tmpRadius,tmpHH,tmprb,tmpbeta,tmpi21
    call c_f_pointer(InFuncObjPrtList(1), tmpRadius)  
    call c_f_pointer(InFuncObjPrtList(2), tmpFaceGear)
    ans=FTheoryModifyInvRadiusWithObj_Tan(InVar(1), tmpFaceGear)- tmpRadius
    return
    end function AuxiliaryGetModifyThetaGdByInvR_Tan
    
    real function GetModifyThetaGdByInvR_Tan(InRR,InFaceObj) result(ans)
    use TAN_NumericSolveEqu
    implicit none
    real,target::InRR
    type(FaceGear_Tan),target::InFaceObj
    real,pointer:: pVar(:)
    type(c_ptr),pointer::pTempFuncObjPrtList(:)
    allocate(pVar(1))
    allocate(pTempFuncObjPrtList(2))
    !封包
    pTempFuncObjPrtList(1)=c_loc(InRR)
    pTempFuncObjPrtList(2)=c_loc(InFaceObj)
    pVar(1)=-sign(0.5,InFaceObj%alphan)
    !call FindScalarEquRootByIteration_Tan(AuxiliaryGetFydByFaceR_Tan,pVar,pTempFuncObjPrtList)
    call FindScalarEquRootByNewton_Tan(AuxiliaryGetModifyThetaGdByInvR_Tan,pVar,pTempFuncObjPrtList)
    ans=pVar(1)    
    deallocate(pVar)
    deallocate(pTempFuncObjPrtList)
    return
    end function GetModifyThetaGdByInvR_Tan
    !根据高度和齿高坐标生成面齿轮点
    subroutine GenTheroyModifyInvSurfByRW_Tan(InRmin,InRMax,InRCount,InWMin,InWMax,InWCount,InFaceObj,OutObj)
    use TAN_BasicFunction
    use TAN_NumericAlgebra
    implicit none
    real::InRmin,InRMax,InWMin,InWMax
    integer::InRCount,InWCount
    type(FaceGear_Tan)::InFaceObj
    type(TheoryModifyInv_Tan)::OutObj
    real,pointer::pTmpRList(:),pTmpWList(:),pTmpThetaGList(:),pTmpPoint(:,:,:)!,pTmpFydTable(:,:)
    integer::i,j
    call CreateTheoryModifyInvGearSpace_Tan(InRCount,InWCount,OutObj)
    call BuildArithmeticListAndCreatSpace_Tan(InRmin,InRMax,InRCount,pTmpRList)
    call BuildArithmeticListAndCreatSpace_Tan(InWmin,InWMax,InWCount,pTmpWList)
    allocate(pTmpThetaGList(InRCount))
    !allocate(pTmpPoint(3,InRCount,InWCount))
    
    do i=1,InRCount        
         pTmpThetaGList(i)=GetModifyThetaGdByInvR_Tan(pTmpRList(i),InFaceObj)
         call CalInvInSgXYForTheoryModifySimpleByObj_Tan(pTmpThetaGList(i), InFaceObj,OutObj%Surf(1:2,i,1)) 
         !CalInvInSgXYCoorForTheoryModifySimple_Tan(pTmpThetaGList(i), h, InFaceObj%CutPara%cc, InFaceObj%CutPara%itg, InFaceObj%CutPara%a, InFaceObj%alphan,OutObj%Surf(:,i,1))
    end do
    !call CalInvInSgXYListForTheoryModifySimple_Tan(pTmpThetaGList,InFaceObj%CutPara%cc, InFaceObj%CutPara%itg, InFaceObj%CutPara%a, InFaceObj%alphan, OutObj%Surf(1:2,:,1))
    OutObj%Surf(3,:,1)=pTmpWList(1)
    do j=2,InWCount
        OutObj%Surf(3,:,j)=pTmpWList(j)
        OutObj%Surf(1:2,:,j)=OutObj%Surf(1:2,:,j-1)
    end do
    call BuildCubicSplineObject_Tan(pTmpThetaGList, OutObj%Surf(1:2,:,1), OutObj%Curve)
    !call PrintMatrixByDeviceNum_Tan(OutObj%Surf(1,:,:),6)
    deallocate(pTmpRList)
    deallocate(pTmpWList)
    deallocate(pTmpThetaGList)
    !deallocate(pTmpPoint)   
    return
    end subroutine GenTheroyModifyInvSurfByRW_Tan
    !endregion === 第三步 加工面齿轮 === 
    
    !type(CubicSurf_Tan),pointer::TestSurfPtr
    !type(CubicSurf_Tan),pointer:: CubicSurfEquTransPtr
    !type(CubicSurf_Tan),pointer:: CommonFromSurfPtrForDistance
    !type(CubicSurf_Tan),pointer:: CommonToSurfPtrForDistance
    !real,pointer::CommonPointPtrForDistance(:)
    !real,pointer::CommonUVOnFromSurfPtrForDistance(:)
    !integer,pointer::CommonReviseMetricIndexForDistance!度量方向反向标识，1不反向，-1反向(最初对于大齿轮凸面，反向才指向轮齿外侧)
    !real,pointer::CommonRotParaFromSurfPtr(:)!7维数组，1-转角，2-4转动矢量，5-7转动原点
    !real,pointer::CommonRotParaToSurfPtr(:)!7维数组，1-转角，2-4转动矢量，5-7转动原点
    !region === 第六步 滚轮加工面齿轮 ===     
    !根据thetaG1和h得到fy，未验证
    function FfybythetaG1AndhForRoll_Tan(RRoll, itg1, rm1, aa, thetaG1, cc, CorrectAngle, h, Rollalphan) result(ratio)
    use TAN_BasicMath
    implicit none
    real :: RRoll, itg1, rm1, aa, thetaG1, cc, CorrectAngle, h, Rollalphan
    real :: ratio  
    real :: cos_ca, sin_ca, sec_ra2, tan_ra
    real :: numerator, denominator  
    ! 预先计算三角函数值
    cos_ca = cos(CorrectAngle)
    sin_ca = sin(CorrectAngle)
    sec_ra2 = 1.0 / (cos(Rollalphan)**2)  ! Sec[Rollalphan]^2
    tan_ra = tan(Rollalphan)
  
    ! 计算分子
    numerator = -RRoll + itg1*cos_ca - rm1*cos_ca + 2*aa*thetaG1*cos_ca - &
                cc*sin_ca - itg1*thetaG1*sin_ca - aa*thetaG1**2*sin_ca
  
    ! 计算分母
    denominator = -RRoll + h*sec_ra2 + &
                cc*cos_ca*tan_ra + &
                itg1*thetaG1*cos_ca*tan_ra + &
                aa*thetaG1**2*cos_ca*tan_ra + &
                itg1*sin_ca*tan_ra - &
                rm1*sin_ca*tan_ra + &
                2*aa*thetaG1*sin_ca*tan_ra
  
    ! 检查分母是否为零
    if (abs(denominator) < tiny(1.0)) then
    ! 处理分母为零的情况
    ratio = huge(1.0)  ! 返回极大值
    else
    ratio = acos(numerator / denominator)
    end if
    end function FfybythetaG1AndhForRoll_Tan
    
    real function AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan(InVar,InFuncObjPrtList) result(val)
    implicit none
    real::InVar(:)!ThetaG1
    type(c_ptr),optional::InFuncObjPrtList(:)  
    type(FaceGear_Tan),pointer::tmpFaceGear
    real,pointer::thetaG2,h
    real :: RRoll, itg1, rm1, aa, thetaG1, cc, CorrectAngle
    real :: Rollalphan, iwg2, WormXOffset
    ! 预先计算三角函数
    real :: cos_ca, sin_ca, cos_ra, sec_ra2, tan_ra
    real :: cos_t1t2, sin_t1t2, cos_ca_t1t2, sin_ca_t1t2  
    ! 主要子表达式
    real :: A, B, ratio, sqrt_term
    real :: term1, term2, term3, term4, term5, term6, term7, term8, term9, term10
    real :: part1, part2, part3, part4, part5, part6, part7, part8, part9  
    !解包
    call c_f_pointer(InFuncObjPrtList(1), thetaG2)  
    call c_f_pointer(InFuncObjPrtList(2), h)  
    call c_f_pointer(InFuncObjPrtList(3), tmpFaceGear)  
    RRoll=tmpFaceGear%Roller%rcm
    itg1=tmpFaceGear%CutPara%itg
    aa=tmpFaceGear%CutPara%aa
    cc=tmpFaceGear%CutPara%cc
    rm1=tmpFaceGear%rm1
    CorrectAngle=tmpFaceGear%Roller%CorrectAngle
    Rollalphan=tmpFaceGear%Roller%alphan
    WormXOffset=tmpFaceGear%Worm%XOffset
    iwg2=tmpFaceGear%iwg2
    thetaG1=InVar(1)    
    ! 1. 计算三角函数
    cos_ca = cos(CorrectAngle)
    sin_ca = sin(CorrectAngle)
    cos_ra = cos(Rollalphan)
    sec_ra2 = 1.0 / (cos_ra**2)  ! Sec[Rollalphan]^2
    tan_ra = tan(Rollalphan)  
    cos_t1t2 = cos(thetaG1 - thetaG2)
    sin_t1t2 = sin(thetaG1 - thetaG2)
    cos_ca_t1t2 = cos(CorrectAngle - thetaG1 + thetaG2)
    sin_ca_t1t2 = sin(CorrectAngle - thetaG1 + thetaG2)  
    ! 2. 计算主要子表达式 A 和 B
    A = -RRoll + itg1*cos_ca - rm1*cos_ca + 2*aa*thetaG1*cos_ca - &
        cc*sin_ca - itg1*thetaG1*sin_ca - aa*thetaG1**2*sin_ca
  
    B = -RRoll + h*sec_ra2 + cc*cos_ca*tan_ra + &
        itg1*thetaG1*cos_ca*tan_ra + aa*thetaG1**2*cos_ca*tan_ra + &
        itg1*sin_ca*tan_ra - rm1*sin_ca*tan_ra + 2*aa*thetaG1*sin_ca*tan_ra  
    ! 3. 计算比率和平方根项
    ratio = A / B
    sqrt_term = sqrt(max(0.0, 1.0 - ratio**2))  ! 确保非负  
    ! 4. 计算各个部分
    ! 第一部分: (-h*A*tan_ra/B + RRoll*A*tan_ra/B)
    part1 = ((-h*A*tan_ra/B) + (RRoll*A*tan_ra/B))  
    ! 第二部分: (-(cc+thetaG1*(itg1+aa*thetaG1))*cos_ca + rm1*sin_ca - h*tan_ra + ...)
    part2 = (-(cc + thetaG1*(itg1 + aa*thetaG1))*cos_ca + rm1*sin_ca - h*tan_ra + &
            iwg2*(h - RRoll)*cos_ca_t1t2*sqrt_term)  
    ! 第三部分: (RRoll + rm1*cos_ca + (cc+thetaG1*(itg1+aa*thetaG1))*sin_ca + (h-RRoll)*A/B - ...)
    part3 = (RRoll + rm1*cos_ca + (cc + thetaG1*(itg1 + aa*thetaG1))*sin_ca + &
            (h - RRoll)*A/B - iwg2*(h - RRoll)*sin_ca_t1t2*sqrt_term)
  
    ! 第四部分: (h*A**2/B**2 - RRoll*A**2/B**2 + h*(1-A**2/B**2) - RRoll*(1-A**2/B**2))
    part4 = (h*(A/B)**2 - RRoll*(A/B)**2 + h*(1.0 - (A/B)**2) - RRoll*(1.0 - (A/B)**2))
  
    ! 第五部分: iwg2*(-h*tan_ra*sqrt_term + RRoll*tan_ra*sqrt_term)
    part5 = iwg2 * (-h*tan_ra*sqrt_term + RRoll*tan_ra*sqrt_term)
  
    ! 第六部分: (WormXOffset - rm1*cos_t1t2 - (cc+thetaG1*(itg1+aa*thetaG1))*sin_t1t2 + ...)
    part6 = (WormXOffset - rm1*cos_t1t2 - (cc + thetaG1*(itg1 + aa*thetaG1))*sin_t1t2 + &
            h*sin_ca_t1t2*tan_ra - cos_ca_t1t2*(RRoll + (h - RRoll)*A/B))  
    ! 5. 组合最终结果
    val = part1 * part2 + part3 * part4 + part5 * part6  
    end function AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan
    
    real function GetRollerThetaG1ByThetaG2H_Tan(InThetaG2,InHH,InFaceObj,InOptThetaG1) result(ans)
    use TAN_BasicCoef
    use TAN_NumericOptimization
    use TAN_NumericSolveEqu
    implicit none
    real,target::InThetaG2,InHH
    type(FaceGear_Tan),target::InFaceObj
    real,optional::InOptThetaG1
    real,pointer::pTmpVar(:)
    type(c_ptr),pointer::pTempFuncObjPrtList(:)
    real::TmpIncr=1d-2
    allocate(pTmpVar(2))!第一个是解,其它是辅助函数
    allocate(pTempFuncObjPrtList(3))
    
    
    if(PRESENT(InOptThetaG1)) then
        pTmpVar(1)=InOptThetaG1
    else
        pTmpVar(1)=0d0
    end if
    !封包    
    pTempFuncObjPrtList(1)=c_Loc(InThetaG2)
    pTempFuncObjPrtList(2)=c_Loc(InHH)
    pTempFuncObjPrtList(3)=c_Loc(InFaceObj)
    pTmpVar(2)=pTmpVar(1)+1.0
    pTmpVar(1)=pTmpVar(1)-1.0    
    !!pTmpVar(2)=pTmpVar(1)-InFaceObj%SideNotation*TmpIncr
    !!call GenTwoDiversityVars_Tan(AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan,pTmpVar(1),pTmpVar(2),pTempFuncObjPrtList)
    !write(6,*) AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan(pTmpVar(1:1),pTempFuncObjPrtList)
    !write(6,*) AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan(pTmpVar(2:2),pTempFuncObjPrtList)
    pTmpVar(1)=FindScalarEquRootByBisection_Tan(AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan,pTmpVar,pTempFuncObjPrtList)
    !pTmpVar(4)=AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan(pTmpVar(3:3),pTempFuncObjPrtList)    
    !pTmpVar(5)=pTmpVar(4)+TmpIncr
    !pTmpVar(6)=AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan(pTmpVar(5:5),pTempFuncObjPrtList)
    !if(pTmpVar(4)>pTmpVar(6)) then
    !ans=FindMinValueWithoutConstrain_Tan(AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan,pTmpVar,pTempFuncObjPrtList,InVarDiffList=[0.00001])
    call FindScalarEquRootByNewton_Tan(AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan,pTmpVar(1:1),pTempFuncObjPrtList)
    ans=pTmpVar(1)    
    deallocate(pTmpVar)    
    deallocate(pTempFuncObjPrtList)
    return
    end function GetRollerThetaG1ByThetaG2H_Tan
    !递推求解ThetaG1,1维列表
    subroutine SolveRollerThetaG1TableByThetaG2HByRecursion_Tan(InThetaG2List,InHHList,InStartRowIndex,InStartColumnIndex,InStartThetaG1,InFaceObj,OutRootTable)
    implicit none
    real::InThetaG2List(:),InHHList(:)
    integer::InStartRowIndex,InStartColumnIndex
    type(FaceGear_Tan)::InFaceObj
    REAL::InStartThetaG1
    REAL::OutRootTable(:,:)    
    integer::n1,n2,i,j
    n1=SIZE(OutRootTable,1)
    n2=SIZE(OutRootTable,2)
    OutRootTable(InStartRowIndex,InStartColumnIndex)=GetRollerThetaG1ByThetaG2H_Tan(InThetaG2List(InStartRowIndex),InHHList(InStartColumnIndex),InFaceObj,InStartThetaG1)
    !write(6,*)[InThetaG2List(InStartRowIndex),InHHList(InStartColumnIndex)]
    do i=InStartColumnIndex+1,n2
        OutRootTable(InStartRowIndex,i)=GetRollerThetaG1ByThetaG2H_Tan(InThetaG2List(InStartRowIndex),InHHList(i),InFaceObj,OutRootTable(InStartRowIndex,i-1))
    end do 
    !write(6,*) OutRootTable(InStartRowIndex,:)
    do i=InStartColumnIndex-1,1,-1
        OutRootTable(InStartRowIndex,i)=GetRollerThetaG1ByThetaG2H_Tan(InThetaG2List(InStartRowIndex),InHHList(i),InFaceObj,OutRootTable(InStartRowIndex,i+1))
    end do    
    do i=InStartRowIndex+1,n1
        do j=1,n2
            OutRootTable(i,j)=GetRollerThetaG1ByThetaG2H_Tan(InThetaG2List(i),InHHList(j),InFaceObj,OutRootTable(i-1,j))
        end do
    end do
    do i=InStartRowIndex-1,1,-1
        do j=1,n2
            OutRootTable(i,j)=GetRollerThetaG1ByThetaG2H_Tan(InThetaG2List(i),InHHList(j),InFaceObj,OutRootTable(i+1,j))
        end do
    end do
    return
    end subroutine SolveRollerThetaG1TableByThetaG2HByRecursion_Tan
    !根据ThetaG1 ThetaG2和H求齿面,vec为3维输出向量
    subroutine CalTheoryRollerWormPointByThetaGAndH_Tan(thetaG1,thetaG2,h,InFaceGear,vec)
    implicit none
    real:: thetaG1,thetaG2, h
    type(FaceGear_Tan)::InFaceGear
    real:: RRoll, itg1, rm1, aa,  cc, CorrectAngle
    real:: Rollalphan, iwg2,  WormXOffset
    real :: vec(3)
    real :: cos_ca, sin_ca, cos_ra, sec_ra2, tan_ra
    real :: cos_t1t2, sin_t1t2, cos_ca_t1t2, sin_ca_t1t2
    real :: cos_iwg2t2, sin_iwg2t2
    real :: A, B, ratio, sqrt_term
    real :: term1, term2, term3, term4, term5, term6, term7, term8
    RRoll=InFaceGear%Roller%rcm
    itg1=InFaceGear%CutPara%itg
    rm1=InFaceGear%rm1
    CorrectAngle=InFaceGear%Roller%CorrectAngle
    aa=InFaceGear%CutPara%aa
    cc=InFaceGear%CutPara%cc
    Rollalphan=InFaceGear%Roller%alphan    
    iwg2=InFaceGear%iwg2
    WormXOffset=InFaceGear%Worm%XOffset
    cos_ca = cos(CorrectAngle)
    sin_ca = sin(CorrectAngle)
    cos_ra = cos(Rollalphan)
    sec_ra2 = 1.0 / (cos_ra**2)
    tan_ra = tan(Rollalphan)
    cos_t1t2 = cos(thetaG1 - thetaG2)
    sin_t1t2 = sin(thetaG1 - thetaG2)
    cos_ca_t1t2 = cos(CorrectAngle - thetaG1 + thetaG2)
    sin_ca_t1t2 = sin(CorrectAngle - thetaG1 + thetaG2)
    cos_iwg2t2 = cos(iwg2 * thetaG2)
    sin_iwg2t2 = sin(iwg2 * thetaG2)
    A = -RRoll + itg1*cos_ca - rm1*cos_ca + 2*aa*thetaG1*cos_ca - &
        cc*sin_ca - itg1*thetaG1*sin_ca - aa*thetaG1**2*sin_ca
    B = -RRoll + h*sec_ra2 + cc*cos_ca*tan_ra + &
        itg1*thetaG1*cos_ca*tan_ra + aa*thetaG1**2*cos_ca*tan_ra + &
        itg1*sin_ca*tan_ra - rm1*sin_ca*tan_ra + 2*aa*thetaG1*sin_ca*tan_ra
    ratio = A / B
    sqrt_term = sqrt(max(0.0, 1.0 - ratio**2))
    term1 = (h - RRoll) * sqrt_term
    term2 = -WormXOffset + rm1*cos_t1t2 + (cc + thetaG1*(itg1 + aa*thetaG1))*sin_t1t2
    term3 = -h*sin_ca_t1t2*tan_ra
    term4 = cos_ca_t1t2*(RRoll + (h - RRoll)*A/B)
    term5 = WormXOffset - rm1*cos_t1t2 - (cc + thetaG1*(itg1 + aa*thetaG1))*sin_t1t2
    term6 = h*sin_ca_t1t2*tan_ra
    term7 = cos_ca_t1t2*(-RRoll + (RRoll - h)*A/B)
    term8 = (cc + thetaG1*(itg1 + aa*thetaG1))*cos_t1t2 - rm1*sin_t1t2
    vec(1) = term1 * sin_iwg2t2 + cos_iwg2t2 * (term2 + term3 + term4)
    vec(2) = term1 * cos_iwg2t2 + sin_iwg2t2 * (term5 + term6 + term7)
    vec(3) = term8 + h*cos_ca_t1t2*tan_ra + sin_ca_t1t2*(RRoll + (h - RRoll)*A/B)
    end subroutine CalTheoryRollerWormPointByThetaGAndH_Tan

   
    subroutine GenTheoryRollerWormSurfByThetaG2AndH_Tan(InThetaG2min,InThetaG2Max,InThetaG2Count,InHMin,InHMax,InHCount,InFaceObj,OutObj)
    use TAN_BasicFunction
    use TAN_NumericAlgebra
    implicit none
    real::InThetaG2min,InThetaG2Max,InHMin,InHMax
    integer::InThetaG2Count,InHCount
    type(FaceGear_Tan)::InFaceObj
    type(FaceWorm_Tan)::OutObj
    real,pointer::pTmpThetaG2List(:),pTmpHList(:)!,pTmpThetaG1(:,:)!,pTmpFydTable(:,:)
    real::TmpThetaG1!,tmpInitialThetaG1
    integer::tmpIStart,tmpJStart
    integer::i,j
    !生成求解对象
    call BuildArithmeticListAndCreatSpace_Tan(InThetaG2min,InThetaG2Max,InThetaG2Count,pTmpThetaG2List)
    call BuildArithmeticListAndCreatSpace_Tan(InHMin,InHMax,InHCount,pTmpHList)
    call CreateWormSpace_Tan(InThetaG2Count,InHCount,OutObj)  
    tmpIStart=FindFirstLargerValueIndex_Tan(0.,pTmpThetaG2List)
    tmpIStart=tmpIStart-1
    tmpJStart=FindFirstLargerValueIndex_Tan(0.,pTmpHList)
    tmpJStart=tmpJStart-1
    call SolveRollerThetaG1TableByThetaG2HByRecursion_Tan(pTmpThetaG2List,pTmpHList,tmpIStart,tmpJStart,GetRollerThetaG1ByThetaG2H_Tan(0.,0.,InFaceObj,0.),InFaceObj,OutObj%CoorTable(4,:,:))
    do i=1,InThetaG2Count
        do j=1,InHCount
            call CalTheoryRollerWormPointByThetaGAndH_Tan(OutObj%CoorTable(4,i,j),pTmpThetaG2List(i),pTmpHList(j),InFaceObj,OutObj%CoorTable(1:3,i,j))
            !转动180度到加工坐标系
            OutObj%CoorTable(1:2,i,j)=-OutObj%CoorTable(1:2,i,j)
        end do
    end do    
    call BuildCubicSurfObject_Tan(pTmpThetaG2List,pTmpHList,OutObj%CoorTable(1:3,:,:),OutObj%Surf)
    deallocate(pTmpThetaG2List)
    deallocate(pTmpHList)
    return
    end subroutine GenTheoryRollerWormSurfByThetaG2AndH_Tan
    !endregion === 第六步 滚轮加工面齿轮 === 
    
    !region === 反调 第二步 滚轮加工面齿轮 ===   
    !提取坐标点
    !将点从蜗杆坐标转到产形轮坐标系
    !vec为输出,thetaW为蜗杆转角
    subroutine M1SwForMachinePlusCoor_Tan(thetaW,RmInv,RmWorm,i1w,lamada,Coor,vec)
    implicit none
    real::RmInv,RmWorm,i1w,thetaW,lamada,Coor(:)
    real::vec(:),ci,si,ct,st,cl,sl,xx,yy,zz
    vec=Coor
    ci=cos(i1w*thetaW);si=sin(i1w*thetaW);ct=cos(thetaW);st=sin(thetaW);cl=cos(lamada);sl=sin(lamada)
    xx=(-RmInv+RmWorm)*ci+cl*Coor(3)*si+Coor(2)*(-ci*st+ct*sl*si)+Coor(1)*(ct*ci+sl*st*si)
    yy=cl*ci*Coor(3)+(RmInv-RmWorm)*si+Coor(1)*(ci*sl*st-ct*si)+Coor(2)*(ct*ci*sl+st*si)
    zz=-cl*ct*Coor(2)+Coor(3)*sl-cl*Coor(1)*st
    vec(1)=xx
    vec(2)=yy
    vec(3)=zz
    end subroutine M1SwForMachinePlusCoor_Tan
    subroutine M1SwForMachinePlusCoor(this,thetaW,Coor,vec)
    implicit none
    class(FaceGear_Tan)::this
    REAL::thetaW,coor(:),vec(:)
    call M1SwForMachinePlusCoor_Tan(thetaW, this%rm1,this%worm%rm,this%i1w,this%worm%LeadAngle,Coor,vec)
    end subroutine M1SwForMachinePlusCoor
    
    
    
    !!得到外包轮廓点有向距离，蜗杆转动一周
    subroutine GetWormMachineOuterProfileDist_Tan(InFaceObj,InThetaGWCount,OutPointVector)
    use convex_hull_graham
    use vector_array_module
    use iqr_outlier_module
    implicit none
    type(FaceGear_Tan)::InFaceObj
    integer::InThetaGWCount!蜗杆转角离散数
    type(vector_array_real)::OutPointVector
    real,allocatable::pTmpRotVector(:)
    logical,allocatable::pTmpProfileMask(:)
    type(vector_array_real)::ptmpVectorList,pTmpProfileList
    real::tmpWormRotAng,tmpWormRotIncre
    integer::i,j,k
    real::tmpXMin,tmpXMax,tmpYMin,tmpYMax
    integer,allocatable::pTmpHullIndex(:)
    real::tmpInvVar
    !real,allocatable::pTmpHullPoint(:,:)
    !integer::tmpHullCount
    allocate(pTmpRotVector(SIZE(InFaceObj%Worm%CoorTable,1)))
    !转动蜗杆并筛选点
    tmpWormRotAng=-pi
    tmpWormRotIncre=2*pi/(InThetaGWCount-1)
    tmpXMin=-InFaceObj%ra1-1d0
    tmpXMax=-InFaceObj%rf1+1d0
    call ptmpVectorList%init(SIZE(InFaceObj%Worm%CoorTable,1),2000)
    call pTmpProfileList%init(SIZE(InFaceObj%Worm%CoorTable,1),100)
    do i=1,InThetaGWCount
        do j=1,SIZE(InFaceObj%Worm%CoorTable,2)
            do k=1,SIZE(InFaceObj%Worm%CoorTable,3)
                call InFaceObj%M1SwForMachinePlusCoor(tmpWormRotAng,InFaceObj%Worm%CoorTable(:,j,k),pTmpRotVector)
                call ptmpVectorList%push_backInXYRange(tmpXMin,tmpXMax,-InFaceObj%SemiToothThickness,InFaceObj%SemiToothThickness,pTmpRotVector)
                !call ptmpVectorList%push_backInYRange(-InFaceObj%SemiToothThickness,InFaceObj%SemiToothThickness,pTmpRotVector)
            end do            
        end do
        
        !call M1SwForMachinePlusCoor(InFaceObj, 2.*pi*(i-1)/InThetaGWCount, InFaceObj%Roller%Surf%Coor(:,1), pTmpRotVector)
        !OutPoint(:,i)=pTmpRotVector
        tmpWormRotAng=tmpWormRotAng+tmpWormRotIncre
    end do
    call ptmpVectorList%shrink_to_fit()
    !生成凸包点
    !allocate(pTmpHullIndex(ptmpVectorList%size))
    call graham_scan(ptmpVectorList%data,pTmpHullIndex)
    !allocate(pTmpHullPoint(4,SIZE(pTmpHullIndex)))
    !根据齿顶齿根进一步确定范围
    call InFaceObj%StandardInv%GetPoint(InFaceObj%tInDf1,pTmpRotVector)
    tmpXMax=pTmpRotVector(1)
    tmpYMin=pTmpRotVector(2)
    call InFaceObj%StandardInv%GetPoint(InFaceObj%tInDa1,pTmpRotVector)
    tmpXMin=pTmpRotVector(1)
    tmpYMax=pTmpRotVector(2)
    do i=1,SIZE(pTmpHullIndex)
        call pTmpProfileList%push_backInXYRange(tmpXMin,tmpXMax,tmpYMin,tmpYMax,ptmpVectorList%data(:,pTmpHullIndex(i)))
    end do
    !获取距离
    !call OutPointVector%shrink_to_fit()
    do i=1,pTmpProfileList%size
        tmpInvVar=pTmpProfileList%data(4,i)
        pTmpProfileList%data(3,i)=FindPointToCubicSplineMinL2DistancePower_Tan(pTmpProfileList%data(1:2,i),&
            InFaceObj%ThoeryModifyInvGear%Curve,&
            tmpInvVar,&
            InOptNormalPlus=InFaceObj%ThoeryModifyInvGear%NormalPlus)
        write(6,*) [pTmpProfileList%data(4,i),pTmpProfileList%data(3,i)]
    end do
    call pTmpProfileList%shrink_to_fit()
    !剔除异常点
    call iqr_outlier_mask(pTmpProfileList%data, baseline_index=3, k=1.5d0, mask=pTmpProfileMask)
    call OutPointVector%clear()
    do i=1,pTmpProfileList%size
        if(pTmpProfileMask(i)) then
            call OutPointVector%push_back(pTmpProfileList%data(:,i))
        else
            write(6,*) '剔除异常点:',pTmpProfileList%data(:,i)
        end if
        
    end do
    !pTmpProfileAfterMask(:,:)
    call OutPointVector%shrink_to_fit()
    !call convex_hull(ptmpVectorList%data,pTmpHullIndex,tmpHullCount)
    deallocate(pTmpRotVector)
    deallocate(pTmpHullIndex)
    deallocate(pTmpProfileMask)
    call ptmpVectorList%destroy()
    call pTmpProfileList%destroy()
    return
    end subroutine GetWormMachineOuterProfileDist_Tan
    !根据最小二乘法求蜗杆修整参数
    subroutine FitWormModifyPara_Tan(InAlphan,InDistVector,InCutPara,OutCutPara)
    use TAN_BasicFunction
    use TAN_NumericAlgebra
    implicit none
    real::InAlphan
    real::InDistVector(:,:)!2行，距离和对应的转角thetaG参量
    type(FaceCutPara_Tan)::InCutPara,OutCutPara
    real,allocatable::pTmpEqu(:,:)
    integer::i
    !生成方程
    allocate(pTmpEqu(SIZE(InDistVector,2),4))
    pTmpEqu(:,4)=InDistVector(1,:)
    !生成系数矩阵    
    write(6,*) '生成系数矩阵'
    write(6,*) pTmpEqu(:,4)
    do i=1,SIZE(InDistVector,2)
        !法线方向补偿量，是否考虑加工面的不同？
        write(6,*) pTmpEqu(i,4)/cos(InAlphan)
        pTmpEqu(i,4)=pTmpEqu(i,4)/cos(InAlphan)
        pTmpEqu(i,4)=pTmpEqu(i,4)+InCutPara%GetUz(InDistVector(2,i))    
    end do
    pTmpEqu(:,1)=1d0
    pTmpEqu(:,2)=InDistVector(2,:)
    pTmpEqu(:,3)=InDistVector(2,:)**2
    call PrintMatrixByDeviceNum_Tan(pTmpEqu(:,1:3),6)
    !最小二乘法求解
    call SolveLinearEquByLeastSquare_Tan(pTmpEqu(:,1:3),pTmpEqu(:,4),pTmpEqu(:,4))
    OutCutPara%cc=pTmpEqu(1,4)
    OutCutPara%itg=pTmpEqu(2,4)
    OutCutPara%aa=pTmpEqu(3,4)
    deallocate(pTmpEqu)
    return
    end subroutine FitWormModifyPara_Tan
    
    
    
    !endregion === 第二步 滚轮加工面齿轮 ===   
    end module