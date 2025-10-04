module TAN_FaceGear
    use TAN_CubicSurf
    use TAN_BasicCoef
    use TAN_FaceCutPara
    use TAN_InvGear
    implicit none
    
    type::FaceGear_Tan
        type(CubicSurf_Tan)::Surf
        real,pointer::Theta1Table(:,:) => null(),TTable(:,:) => null()
        integer::CreatMethod=0
        ! Properties moved from FaceGear_Tan with name changes
        real::Z2=86                     ! z2 -> ZZ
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
        procedure :: DefinePara=>TheoryFaceGearSurf_DefinePara_Tan
        procedure :: CalcPara=>TheoryFaceGearSurf_CalcPara_Tan
        procedure :: DeleteSpace=>FaceGear_DeleteSpace_Tan
        procedure :: CreateSpace=>FaceGear_CreateSpace_Tan
        final :: FaceGear_Destructor_Tan
    end type

    contains
    !第一部分，基本参数定义与计算
    !定义面齿轮曲面参数
    subroutine TheoryFaceGearSurf_DefinePara_Tan(this,InSideNotation,Inalphan,InMmn,InZ2,Inbeta,InBB)
    implicit none
    class(FaceGear_Tan)::this
    integer::InSideNotation
    real::Inalphan,InMmn,InZ2,Inbeta,InBB
    this%SideNotation=InSideNotation
    this%alphan=Inalphan
    this%mmn=InMmn
    this%Z2=InZ2
    this%beta=Inbeta
    this%BB=InBB
    return
    end subroutine TheoryFaceGearSurf_DefinePara_Tan

    !计算面齿轮曲面参数
    subroutine TheoryFaceGearSurf_CalcPara_Tan(this,InZ1,InStandardInvInitialAngle,InI21)
    implicit none
    class(FaceGear_Tan)::this
    real::InZ1,InStandardInvInitialAngle,InI21
    
    ! 计算面齿轮相关参数
    this%delta=ATAN(this%Z2/InZ1)
    this%FaceGearRMean=this%Z2*this%mmn/2
    this%FaceGearRMin=this%FaceGearRMean-this%BB/2
    this%FaceGearRMax=this%FaceGearRMean+this%BB/2
    this%InitialAngle=InStandardInvInitialAngle*InI21
    
    return
    end subroutine TheoryFaceGearSurf_CalcPara_Tan

    !删除理论面齿轮曲面空间 (now as class method)
    subroutine FaceGear_DeleteSpace_Tan(this)  
    implicit none
    class(FaceGear_Tan)::this
    call DeleteCubicSurfSpace(this%Surf)   
    if (this%CreatMethod .EQ. 1) then
        if (associated(this%Theta1Table)) then
            deallocate (this%Theta1Table)
            this%Theta1Table => null()
        end if
        if (associated(this%TTable)) then
            deallocate (this%TTable)
            this%TTable => null()
        end if
    end if
    this%CreatMethod=0
    return
    end subroutine FaceGear_DeleteSpace_Tan
    
    !创建理论面齿轮曲面空间 (now as class method)
    subroutine FaceGear_CreateSpace_Tan(this,InRCount,InHCount)  
    implicit none
    class(FaceGear_Tan)::this
    integer::InRCount,InHCount
    call this%DeleteSpace()
    allocate(this%Theta1Table(InRCount,InHCount))
    allocate(this%TTable(InRCount,InHCount))
    call CreatCubicSurfSpace(3,InRCount,InHCount,this%Surf)
    this%CreatMethod=1
    return
    end subroutine FaceGear_CreateSpace_Tan

    !析构函数
    subroutine FaceGear_Destructor_Tan(this)
    implicit none
    type(FaceGear_Tan), intent(inout) :: this
    call this%DeleteSpace()
    end subroutine FaceGear_Destructor_Tan

    !理论面齿轮空间创建 (legacy wrapper functions for backward compatibility)
    subroutine DeleteTheoryFaceGearSurfSpace_Tan(ObjName)  
    implicit none
    type(FaceGear_Tan)::ObjName
    call ObjName%DeleteSpace()
    return
    end subroutine DeleteTheoryFaceGearSurfSpace_Tan
    
    subroutine CreateTheoryFaceGearSurfSpace_Tan(InRCount,InHCount,ObjName)  
    implicit none
    integer::InRCount,InHCount
    type(FaceGear_Tan)::ObjName
    call ObjName%CreateSpace(InRCount,InHCount)
    return
    end subroutine CreateTheoryFaceGearSurfSpace_Tan
    
    
    !第二部分,未修形面齿轮曲面方程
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
    
    !面齿轮啮合
    !通过优化算法求解fyd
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
        !设置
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
    subroutine GenTheroyFaceSurfByRH_Tan(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount,InInvObj,IOFaceObj)
        use TAN_BasicFunction
        use TAN_NumericAlgebra
        use TAN_InvGear
        implicit none
        real::InRmin,InRMax,InHMin,InHMax
        integer::InRCount,InHCount
        type(InvGear_Tan)::InInvObj
        type(FaceGear_Tan)::IOFaceObj
        !type(TheoryFaceGearSurf_Tan)::OutObj
        real,pointer::pTmpRList(:),pTmpHList(:),pTmpPoint(:,:,:)!,pTmpFydTable(:,:)
        real::TmpFyd
        real::tmpI21
        integer::i,j
        !call CreateTheorySurfSpace_Tan(InRCount,InHCount,InFaceObj)    
        !分配内存空间
        !allocate(pTmpFydTable(InRCount,InHCount))
        allocate(pTmpPoint(3,InRCount,InHCount))
        call BuildArithmeticListAndCreatSpace_Tan(InRmin,InRMax,InRCount,pTmpRList)
        call BuildArithmeticListAndCreatSpace_Tan(InHMin,InHMax,InHCount,pTmpHList)
        call IOFaceObj%CreateSpace(InRCount,InHCount)
        tmpI21=InInvObj%Z1/IOFaceObj%Z2
        do i=1,InRCount
            do j=1,InHCount
                TmpFyd=GetFydByRH_Tan(pTmpRList(i),pTmpHList(j), InInvObj%rb, IOFaceObj%beta, InInvObj%Z1/IOFaceObj%Z2)
                call CalTAndTheta1Aboutfyd_Tan(TmpFyd, pTmpHList(j), InInvObj%rb, IOFaceObj%beta, tmpI21, IOFaceObj%TTable(i,j),IOFaceObj%Theta1Table(i,j))
                call ExplicitFaceGearSurf_Tan(IOFaceObj%Theta1Table(i,j), IOFaceObj%TTable(i,j), InInvObj%rb, IOFaceObj%beta, tmpI21, pTmpPoint(:,i,j))
                call RotVectorByAxisAtXY_Tan(IOFaceObj%InitialAngle,pTmpPoint(1:2,i,j),pTmpPoint(1:2,i,j))
            end do
        end do    
        call BuildCubicSurfObject_Tan(pTmpRList,pTmpHList,pTmpPoint,IOFaceObj%Surf)
        deallocate(pTmpPoint)
        deallocate(pTmpRList)
        deallocate(pTmpHList)
        !deallocate(pTmpFydTable)
        return
    end subroutine


  
end module TAN_FaceGear