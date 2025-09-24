    module TAN_TheoryFaceTooth
    !use iso_c_binding, only: c_ptr, c_f_pointer,c_loc
    use TAN_BasicCoef
    implicit none
    type::FaceGear_Tan
        real::beta=-90*Degree
        real::alphan=25*Degree
        real::mmn=4
        real::z1=23
        real::z2=86
        real::BB=25
        real::ha=1.25
        real::hf=1
        real::WormN=1
        real::TransDistance
        real::i21
        real::i1w
        real::i2w
        real::iw1
        real::iw2
        real::delta1,delta2!面齿轮节锥角
        real::dm1,da1,df1,rm1,ra1,rf1
        real::tInDf1,tInDm1,tInDa1
        real::rb
        real::FaceGearRMin=162, FaceGearRMax=182, FaceGearRMean
        real::InvRotAngle=0!保证面齿轮齿面在节点位置啮合时的初始转角
        integer::SideNotation=1!面标识,1对应正向加工面，-1对应负向加工面
    end type FaceGear_Tan
    real::beta=-90*Degree
    real,pointer::m10(:,:)
    real,pointer::m01(:,:)
    !real,pointer::m01(:,:)
    real,target::DefaultRotParaList(7)=0d0 
    contains
    
    
    subroutine DefineTheoryFaceToothPara(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,InWormN,OutFaceGear)
    implicit none
    integer::InSideNotation
    real::Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,InWormN
    type(FaceGear_Tan)::OutFaceGear
    OutFaceGear%SideNotation=InSideNotation
    OutFaceGear%beta=Inbeta
    OutFaceGear%alphan=Inalphan
    OutFaceGear%mmn=InMn
    OutFaceGear%z1=InZ1
    OutFaceGear%z2=InZ2
    OutFaceGear%BB=InBB
    OutFaceGear%ha=InHa
    OutFaceGear%hf=InHf
    OutFaceGear%WormN=InWormN    
    return
    end subroutine
    
    subroutine CalTheoryFaceToothParaWithoutPara_Tan(OutFaceGear)
    use TAN_TheoryInvGear
    implicit none
    type(FaceGear_Tan)::OutFaceGear
    OutFaceGear%i21 = OutFaceGear%z1/ OutFaceGear%z2
    OutFaceGear%i1w = OutFaceGear%WormN/OutFaceGear%z1
    OutFaceGear%i2w = OutFaceGear%WormN/OutFaceGear%z2
    OutFaceGear%delta1=ATAN(OutFaceGear%z1/OutFaceGear%z2)!面齿轮节锥角,目前只适用于90度的情况
    OutFaceGear%delta2=ATAN(OutFaceGear%z2/OutFaceGear%z1)
    OutFaceGear%dm1=OutFaceGear%z1 * OutFaceGear%mmn
    OutFaceGear%da1=OutFaceGear%dm1+2*OutFaceGear%ha*OutFaceGear%mmn
    OutFaceGear%df1=OutFaceGear%dm1-2*OutFaceGear%hf*OutFaceGear%mmn
    OutFaceGear%rm1=OutFaceGear%dm1/2
    OutFaceGear%ra1=OutFaceGear%da1/2
    OutFaceGear%rf1=OutFaceGear%df1/2
    OutFaceGear%rb=OutFaceGear%dm1/2*COS(OutFaceGear%alphan)    
    OutFaceGear%FaceGearRMean=OutFaceGear%z2*OutFaceGear%mmn/2
    OutFaceGear%FaceGearRMin=OutFaceGear%FaceGearRMean-OutFaceGear%BB/2
    OutFaceGear%FaceGearRMax=OutFaceGear%FaceGearRMean+OutFaceGear%BB/2
    OutFaceGear%tInDf1=GetInvParaByRadius_Tan(OutFaceGear%rf1, OutFaceGear%SideNotation*0.1, OutFaceGear%rb)
    OutFaceGear%tInDm1=GetInvParaByRadius_Tan(OutFaceGear%rm1, OutFaceGear%SideNotation*0.1, OutFaceGear%rb)
    OutFaceGear%tInDa1=GetInvParaByRadius_Tan(OutFaceGear%ra1, OutFaceGear%SideNotation*0.1, OutFaceGear%rb)
    OutFaceGear%InvRotAngle=IniRotFor_Tan(OutFaceGear%rm1,OutFaceGear%rb,OutFaceGear%SideNotation) 
    return
    end subroutine
    
    subroutine CalTheoryFaceToothPara_Tan(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,InWormN,OutFaceGear)    
    implicit none
    integer::InSideNotation!
    real::Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,InWormN
    type(FaceGear_Tan)::OutFaceGear
    call DefineTheoryFaceToothPara(InSideNotation,Inbeta,Inalphan,InMn,InZ1,InZ2,InBB,InHa,InHf,InWormN,OutFaceGear)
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
    OutCoor(4)=1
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
    OutCoor(4)=1
    return
    end subroutine
    subroutine FTAndTheta1Aboutfyd_Tan(fyd, H, rb, beta, i21,OutT,OutTheta1)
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
    call FTAndTheta1Aboutfyd_Tan(fyd, HH, rb, beta, i21,t,theta1)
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
    
    !type(CubicSurf_Tan),pointer::TestSurfPtr
    !type(CubicSurf_Tan),pointer:: CubicSurfEquTransPtr
    !type(CubicSurf_Tan),pointer:: CommonFromSurfPtrForDistance
    !type(CubicSurf_Tan),pointer:: CommonToSurfPtrForDistance
    !real,pointer::CommonPointPtrForDistance(:)
    !real,pointer::CommonUVOnFromSurfPtrForDistance(:)
    !integer,pointer::CommonReviseMetricIndexForDistance!度量方向反向标识，1不反向，-1反向(最初对于大齿轮凸面，反向才指向轮齿外侧)
    !real,pointer::CommonRotParaFromSurfPtr(:)!7维数组，1-转角，2-4转动矢量，5-7转动原点
    !real,pointer::CommonRotParaToSurfPtr(:)!7维数组，1-转角，2-4转动矢量，5-7转动原点
    
    
    
    
    end module