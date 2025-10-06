module TAN_FaceGear
    use TAN_CubicSurf
    use TAN_BasicCoef
    use TAN_FaceCutPara
    use TAN_InvGear
    implicit none
    !机床偏差量
    type::FaceMachineDev_TAN
        real::ThetaCX=0d0,CUX=0d0,CUY=0d0,CUZ=0d0,betaCorrect=0d0
    end type FaceMachineDev_TAN
    
    type::FaceGear_Tan
        type(CubicSurf_Tan)::Surf
        real,pointer::Theta1Table(:,:) => null(),TTable(:,:) => null()
        
        integer::CreatMethod=0
        ! Properties moved from FaceGear_Tan with name changes
        real::Z2=86                 ! z2 -> ZZ
        real::i21=0
        real::RMin=162, RMax=182, RMean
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
        type(InvGear_Tan),pointer::InvGearPtr => null()  ! 关联的齿轮对象
        !机床坐标偏差
        real::RotAngForMachine=0d0
        integer::MachineNormalNotation=1
        !real,allocatable::DevPointTable(:,:,:)!偏差曲面点
        !integer::DevIndex(3)=[2,3,5]!机器坐标偏差计数
        integer::DevIndex(2)=[2,3]!机器坐标偏差计数
        !real::DevVar(3)=[0.1,0.1,0.02*Degree]!机器坐标差分值
        real::DevVar(2)=[0.1,0.1]!机器坐标差分值
        integer::MeasureSurfRCount=9, MeasureSurfHCount=5
        real,allocatable::MeasureSurfTable(:,:,:)!测量点坐标,前3维坐标，后3维法线
        real,allocatable::DevSurfTable(:,:,:)  !齿面偏差表
        
    contains
        procedure :: DefinePara=>TheoryFaceGearSurf_DefinePara_Tan
        procedure :: CalcParaWithoutInv=>TheoryFaceGearSurf_CalcPara_Tan
        procedure :: CalcParaWithInv=>TheoryFaceGearSurf_CalcParaByInv_Tan
        procedure :: DeleteSpace=>FaceGear_DeleteSpace_Tan
        procedure :: CreateSpace=>FaceGear_CreateSpace_Tan
        !procedure :: CalMachineT=>CalTheta1AndTAboutFydAndHHObj_TAN
        procedure :: GetFydByRMachine=>GetFydByFaceRMachineObj_TAN
        procedure :: CalRH1PointMachine=>CalFaceGear1PointByRHMachineObj_Tan
        procedure :: CalRotAngMachine=>CalFaceGearRotAngleMachineObj_Tan
        generic   :: CalcPara  => CalcParaWithoutInv, CalcParaWithInv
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
    subroutine TheoryFaceGearSurf_CalcPara_Tan(this,InZ1,InStandardInvInitialAngle)
    implicit none
    class(FaceGear_Tan)::this
    real::InZ1,InStandardInvInitialAngle    
    ! 计算面齿轮相关参数
    this%delta=ATAN(this%Z2/InZ1)
    this%RMean=this%Z2*this%mmn/2
    this%i21=InZ1/this%Z2
    this%RMin=this%RMean-this%BB/2
    this%RMax=this%RMean+this%BB/2
    this%InitialAngle=this%i21*InStandardInvInitialAngle  
    this%MachineNormalNotation=this%SideNotation
    return
    end subroutine TheoryFaceGearSurf_CalcPara_Tan
    subroutine TheoryFaceGearSurf_CalcParaByInv_Tan(this,InInv)
    implicit none
    class(FaceGear_Tan)::this
    type(InvGear_TAN),target::InInv 
    ! 计算面齿轮相关参数
    call this%CalcParaWithoutInv(InInv%z1,InInv%InitialAngle)    
    THIS%InvGearPtr => InInv
    return
    end subroutine TheoryFaceGearSurf_CalcParaByInv_Tan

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
    if (ALLOCATED(this%MeasureSurfTable)) then
        deallocate (this%MeasureSurfTable)
    end if
    if (ALLOCATED(this%DevSurfTable)) then
        deallocate (this%DevSurfTable)
    end if
    
    !THIS%InvGearPtr => null()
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
    
    real function GetFydByRH_Tan(InRR,InHH, rb, beta, i21,InSideNotation) result(ans)
        use TAN_NumericOptimization
        implicit none
        real,target::InRR,InHH, rb, beta, i21
        real,pointer:: pVar(:)
        type(c_ptr),pointer::pTempFuncObjPrtList(:)
        integer::InSideNotation
        allocate(pVar(1))
        allocate(pTempFuncObjPrtList(5))
        !设置
        pTempFuncObjPrtList(1)=c_loc(InRR)
        pTempFuncObjPrtList(2)=c_loc(InHH)
        pTempFuncObjPrtList(3)=c_loc(rb)
        pTempFuncObjPrtList(4)=c_loc(beta)
        pTempFuncObjPrtList(5)=c_loc(i21)
        pVar(1)=-InSideNotation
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
                TmpFyd=GetFydByRH_Tan(pTmpRList(i),pTmpHList(j), InInvObj%rb, IOFaceObj%beta, InInvObj%Z1/IOFaceObj%Z2,IOFaceObj%SideNotation)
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
    

    !第三部分,相对坐标系有偏移面齿轮曲面方程,对应Ftheta1AboutfydCorrect2和FtAboutfydCorrect2
    subroutine CalTheta1AndTAboutFydAndHH_TAN( fyd, HH, i21, rb, FaceGearRMean, beta, ThetaCX,  CUX, CUY, CUZ, betaCorrect,t,theta1,OutOptH )
    implicit none
    real, intent(in) :: CUZ, FaceGearRMean, CUX, rb, fyd, beta, betaCorrect, ThetaCX, i21, CUY, HH
    real, intent(out) :: t, theta1
    real, optional, intent(out) :: OutOptH
    REAL :: AA, BB
    REAL :: cos_beta_correct, sin_beta_correct, cos_fyd, sin_fyd, cos_ThetaCX, sin_ThetaCX
    REAL :: term1, term2, numerator_AA, numerator_tmph, denominator_common
    REAL :: cos_i21_theta1, sin_i21_theta1, expr1, expr2, expr3
    ! 预计算常用三角函数值
    cos_beta_correct = COS(beta + betaCorrect)
    sin_beta_correct = SIN(beta + betaCorrect)
    cos_fyd = COS(fyd)
    sin_fyd = SIN(fyd)
    cos_ThetaCX = COS(ThetaCX)
    sin_ThetaCX = SIN(ThetaCX)
    ! 计算公共分母表达式
    denominator_common = i21 * (cos_fyd * sin_beta_correct - cos_beta_correct * sin_fyd * sin_ThetaCX)
    ! 计算AA的分子部分
    numerator_AA = rb + i21 * cos_beta_correct * ((-rb + CUX * cos_fyd) * cos_ThetaCX + CUY * sin_fyd) + i21 * cos_fyd * sin_beta_correct * ((CUZ + FaceGearRMean) * cos_ThetaCX - CUY * sin_ThetaCX)
    ! 计算AA
    AA = CUZ * cos_beta_correct + FaceGearRMean * cos_beta_correct - CUX * sin_beta_correct + rb * cos_fyd * sin_beta_correct - rb * cos_beta_correct * sin_fyd * sin_ThetaCX - (cos_beta_correct * cos_ThetaCX * numerator_AA) / denominator_common
    ! 计算BB
    BB = -rb * sin_beta_correct * sin_fyd - rb * cos_beta_correct * cos_fyd * sin_ThetaCX
    ! 计算t
    t = (HH - AA) / BB
    ! 计算theta1
    theta1 = fyd + t
    ! 计算tmph
    if(PRESENT(OutOptH)) then
        OutOptH=-(numerator_AA) / denominator_common
    end if    
    end subroutine
    subroutine CalTheta1AndTAboutFydAndHHObj_TAN(fyd, HH,InInvGear,InFaceGear,InMachineDev,OutT,OutTheta1,OutOptH )
    implicit none    
    REAL,intent(in) ::fyd, HH
    type(InvGear_TAN),intent(in) ::InInvGear
    type(FaceGear_TAN),intent(in)::InFaceGear
    type(FaceMachineDev_TAN),intent(in) ::InMachineDev
    real,intent(out) ::OutT,OutTheta1
    real, optional, intent(out) :: OutOptH
    if(PRESENT(OutOptH)) then
        call CalTheta1AndTAboutFydAndHH_TAN( fyd, HH, InFaceGear%i21, InInvGear%rb, InFaceGear%RMean, InFaceGear%beta, InMachineDev%ThetaCX,  InMachineDev%CUX, InMachineDev%CUY, InMachineDev%CUZ, InMachineDev%betaCorrect,OutT,OutTheta1,OutOptH )
    else
        call CalTheta1AndTAboutFydAndHH_TAN( fyd, HH, InFaceGear%i21, InInvGear%rb, InFaceGear%RMean, InFaceGear%beta, InMachineDev%ThetaCX,  InMachineDev%CUX, InMachineDev%CUY, InMachineDev%CUZ, InMachineDev%betaCorrect,OutT,OutTheta1 )
    end if    
    return
    end subroutine
    !基于fyd的半径方程
    function FFaceGearRByFydHHMachine_TAN(fyd, HH, i21, rb, FaceGearRMean, beta, ThetaCX,  CUX, CUY, CUZ, betaCorrect) result(RR)
        implicit none
        REAL, INTENT(IN) :: HH, CUZ, beta, betaCorrect, FaceGearRMean, CUX, rb, fyd, ThetaCX, i21, CUY
        REAL:: RR
        REAL :: AA, BB, t, theta1, tmph
        REAL :: cos_beta_correct, sin_beta_correct, cos_fyd, sin_fyd, cos_ThetaCX, sin_ThetaCX
        REAL :: term1, term2, numerator_AA, numerator_tmph, denominator_common
        REAL :: cos_i21_theta1, sin_i21_theta1, expr1, expr2, expr3
        ! 预计算常用三角函数值
        cos_beta_correct = COS(beta + betaCorrect)
        sin_beta_correct = SIN(beta + betaCorrect)
        cos_fyd = COS(fyd)
        sin_fyd = SIN(fyd)
        cos_ThetaCX = COS(ThetaCX)
        sin_ThetaCX = SIN(ThetaCX)
        ! 计算公共分母表达式
        denominator_common = i21 * (cos_fyd * sin_beta_correct - cos_beta_correct * sin_fyd * sin_ThetaCX)
        ! 计算AA的分子部分
        numerator_AA = rb + i21 * cos_beta_correct * ((-rb + CUX * cos_fyd) * cos_ThetaCX + CUY * sin_fyd) + i21 * cos_fyd * sin_beta_correct * ((CUZ + FaceGearRMean) * cos_ThetaCX - CUY * sin_ThetaCX)
        ! 计算AA
        AA = CUZ * cos_beta_correct + FaceGearRMean * cos_beta_correct - CUX * sin_beta_correct + rb * cos_fyd * sin_beta_correct - rb * cos_beta_correct * sin_fyd * sin_ThetaCX - (cos_beta_correct * cos_ThetaCX * numerator_AA) / denominator_common
        ! 计算BB
        BB = -rb * sin_beta_correct * sin_fyd - rb * cos_beta_correct * cos_fyd * sin_ThetaCX
        ! 计算t
        t = (HH - AA) / BB
        ! 计算theta1
        theta1 = fyd + t
        ! 计算tmph
        numerator_tmph = -(numerator_AA) / denominator_common
        tmph = numerator_tmph
        ! 预计算三角函数值
        cos_i21_theta1 = COS(i21 * theta1)
        sin_i21_theta1 = SIN(i21 * theta1)
        ! 计算公共表达式
        expr1 = CUX - rb * cos_fyd + rb * t * sin_fyd
        expr2 = CUY - rb * cos_ThetaCX * (t * cos_fyd + sin_fyd) - tmph * sin_ThetaCX
        expr3 = CUZ + FaceGearRMean + tmph * cos_ThetaCX - rb * (t * cos_fyd + sin_fyd) * sin_ThetaCX
        ! 计算term1和term2
        term1 = cos_beta_correct * cos_i21_theta1 * expr1 + sin_i21_theta1 * expr2 + cos_i21_theta1 * sin_beta_correct * expr3
        term2 = cos_i21_theta1 * expr2 - sin_i21_theta1 * (cos_beta_correct * expr1 + sin_beta_correct * expr3)
        ! 计算最终结果RR
        RR = SQRT(term1**2 + term2**2)
    end function FFaceGearRByFydHHMachine_TAN
    !求解fyd
    !通过优化算法求解fyd
    real function AuxiliaryGetFydByFaceRMachine_Tan(InVar,InFuncObjPrtList) result (ans)
        implicit none
        real::InVar(:)
        type(c_ptr),optional::InFuncObjPrtList(:)  
        REAL,pointer::tmpRadius,tmpHH
        type(FaceGear_TAN),pointer::InFaceGear
        type(InvGear_TAN),pointer ::InInvGear
        type(FaceMachineDev_TAN),pointer ::InMachineDev
        !REAL,pointer::tmpRadius,tmpHH,tmprb,tmpbeta,tmpi21
        call c_f_pointer(InFuncObjPrtList(1), tmpRadius)  
        call c_f_pointer(InFuncObjPrtList(2), tmpHH)
        call c_f_pointer(InFuncObjPrtList(3), InFaceGear)
        call c_f_pointer(InFuncObjPrtList(4), InInvGear)
        call c_f_pointer(InFuncObjPrtList(5), InMachineDev)
        ans=FFaceGearRByFydHHMachine_TAN(InVar(1), tmpHH, InFaceGear%i21, InInvGear%rb, InFaceGear%RMean, InFaceGear%beta, InMachineDev%ThetaCX,  InMachineDev%CUX, InMachineDev%CUY, InMachineDev%CUZ, InMachineDev%betaCorrect)- tmpRadius
        ans=ans
        return
    end function AuxiliaryGetFydByFaceRMachine_Tan    
    real function GetFydByFaceRMachine_TAN(InRR,InHH,InInvGear,InFaceGearObj,InMachineDev) result(ans)
        use TAN_NumericOptimization
        use TAN_NumericSolveEqu
        implicit none
        real,target::InRR,InHH        
        type(InvGear_TAN),target ::InInvGear
        type(FaceGear_TAN),target::InFaceGearObj
        type(FaceMachineDev_TAN),target ::InMachineDev
        real,pointer:: pVar(:)
        type(c_ptr),pointer::pTempFuncObjPrtList(:)
        allocate(pVar(1))
        allocate(pTempFuncObjPrtList(5))
        !设置
        pTempFuncObjPrtList(1)=c_loc(InRR)
        pTempFuncObjPrtList(2)=c_loc(InHH)
        pTempFuncObjPrtList(3)=c_loc(InFaceGearObj)
        pTempFuncObjPrtList(4)=c_loc(InInvGear)
        pTempFuncObjPrtList(5)=c_loc(InMachineDev)
        pVar(1)=-InFaceGearObj%SideNotation
        call FindScalarEquRootByIteration_Tan(AuxiliaryGetFydByFaceRMachine_Tan,pVar,pTempFuncObjPrtList)
        !ans=FindMinValueWithoutConstrain_Tan(AuxiliaryGetFydByFaceRMachine_Tan,pVar,pTempFuncObjPrtList)
        ans=pVar(1)    
        deallocate(pVar)
        deallocate(pTempFuncObjPrtList)
        return
    end function GetFydByFaceRMachine_TAN
    real function GetFydByFaceRMachineObj_TAN(this,InRR,InHH,InInvGear,InMachineDev) result(ans)
        implicit none
        class(FaceGear_TAN),intent(in)::this
        real,intent(in)::InRR,InHH
        type(InvGear_TAN),intent(in) ::InInvGear        
        type(FaceMachineDev_TAN),intent(in) ::InMachineDev
        ans=GetFydByFaceRMachine_TAN(InRR,InHH,InInvGear,this,InMachineDev)
        return
    end function GetFydByFaceRMachineObj_TAN
    !根据RH坐标值求面齿轮3维坐标值
    !标准渐开线机床坐标系偏差下的面齿轮曲面坐标值
    subroutine CalFaceGear1PointMachine_Tan( theta1, t, h, i21, rb, FaceGearRMean, beta, ThetaCX, CUX, CUY, CUZ, betaCorrect,  OutVector)
        real, intent(in) ::theta1, t, h, i21, rb, FaceGearRMean, beta, ThetaCX, CUX, CUY, CUZ, betaCorrect
        real, intent(out) :: OutVector(3)        
        ! 角度变量
        real :: A, angle_beta, angle_i21        
        ! 三角函数值
        real :: cosA, sinA, cosThetaCX, sinThetaCX
        real :: cos_beta, sin_beta, cos_i21, sin_i21        
        ! 中间表达式
        real :: expr1, expr2, expr3
        real :: term1, term2, term3        
        ! 1. 计算角度变量
        A = t - theta1
        angle_beta = beta + betaCorrect
        angle_i21 = i21 * theta1        
        ! 2. 计算所有三角函数值（避免重复计算）
        cosA = cos(A)
        sinA = sin(A)
        cosThetaCX = cos(ThetaCX)
        sinThetaCX = sin(ThetaCX)
        cos_beta = cos(angle_beta)
        sin_beta = sin(angle_beta)
        cos_i21 = cos(angle_i21)
        sin_i21 = sin(angle_i21)        
        ! 3. 计算公共表达式
        expr1 = cosA + t * sinA
        expr2 = -t * cosA + sinA
        expr3 = CUZ + FaceGearRMean + h * cosThetaCX        
        ! 4. 计算主要项
        term1 = CUX - rb * expr1
        term2 = CUY + rb * cosThetaCX * expr2 - h * sinThetaCX
        term3 = expr3 + rb * expr2 * sinThetaCX
        ! 5. 计算四个分量
        OutVector(1) = cos_beta * cos_i21 * term1+ sin_i21 * term2 + cos_i21 * sin_beta * term3        
        OutVector(2) = cos_i21 * term2  - sin_i21 * (cos_beta * term1 + sin_beta * term3)        
        OutVector(3) = sin_beta * (-CUX + rb * expr1)  + cos_beta * term3
    end subroutine CalFaceGear1PointMachine_Tan
    subroutine CalFaceGear1PointByRHMachine_Tan( InRR,InHH,InInvGear,InFaceGear,InMachineDev,OutVec)
        use TAN_NumericAlgebra
        implicit none
        real,intent(in)::InRR,InHH        
        type(InvGear_TAN),intent(in) ::InInvGear
        type(FaceGear_TAN),intent(in)::InFaceGear
        type(FaceMachineDev_TAN),intent(in) ::InMachineDev
        real,intent(out)::OutVec(3)
        real::tmpFyd,tmpT,tmpTheta1,tmpHH
        tmpFyd=GetFydByFaceRMachine_TAN(InRR,InHH,InInvGear,InFaceGear,InMachineDev)
        call CalTheta1AndTAboutFydAndHH_TAN( tmpFyd, InHH, InFaceGear%i21, InInvGear%rb, InFaceGear%RMean, InFaceGear%beta, InMachineDev%ThetaCX,  InMachineDev%CUX, InMachineDev%CUY, InMachineDev%CUZ, InMachineDev%betaCorrect,tmpT,tmpTheta1,tmpHH )
        call CalFaceGear1PointMachine_Tan( tmpTheta1, tmpT, tmpHH, InFaceGear%i21, InInvGear%rb, InFaceGear%RMean, InFaceGear%beta, InMachineDev%ThetaCX,  InMachineDev%CUX, InMachineDev%CUY, InMachineDev%CUZ, InMachineDev%betaCorrect,  OutVec)
        !需要的转角
        call RotVectorByAxisAtXY_Tan(InFaceGear%RotAngForMachine,OutVec,OutVec)
        return
    end subroutine CalFaceGear1PointByRHMachine_Tan
    subroutine CalFaceGear1PointByRHMachineObj_Tan( this,InRR,InHH,InMachineDev,OutVec)
        implicit none
        class(FaceGear_TAN),intent(in)::this
        real,intent(in)::InRR,InHH                
        type(FaceMachineDev_TAN),intent(in) ::InMachineDev        
        real,intent(out)::OutVec(3)
        call CalFaceGear1PointByRHMachine_Tan( InRR,InHH,this%InvGearPtr,this,InMachineDev,OutVec)
        return
    end subroutine CalFaceGear1PointByRHMachineObj_Tan
    !计算面齿轮节点转到Y轴原点所需的转角
    real function FFaceGearRotAngleMachine_Tan(InFaceGearObj,InMachineDev) result(ans)
        use TAN_NumericAlgebra        
        implicit none
        type(FaceGear_TAN)::InFaceGearObj
        type(FaceMachineDev_TAN),intent(in) ::InMachineDev
        REAL,allocatable::pTmpCoor(:)
        allocate(pTmpCoor(3))
        InFaceGearObj%RotAngForMachine=0d0
        call InFaceGearObj%CalRH1PointMachine(InFaceGearObj%RMean,-InFaceGearObj%InvGearPtr%rm1,InMachineDev,pTmpCoor)
        ans=FGetRotAngToYOrigin(pTmpCoor(1),pTmpCoor(2))        
        deallocate(pTmpCoor)
        return
    end function
    subroutine CalFaceGearRotAngleMachineObj_Tan(this,InMachineDev)
        use TAN_NumericAlgebra        
        implicit none
        class(FaceGear_TAN)::this
        type(FaceMachineDev_TAN),intent(in) ::InMachineDev
        this%RotAngForMachine=FFaceGearRotAngleMachine_Tan(this,InMachineDev)        
        return
    end subroutine CalFaceGearRotAngleMachineObj_Tan
    !生成误差曲面
    !误差曲面会往里面收缩段距离，误差曲面点第一维度为5维，后2维为求解距离需要的初值
    subroutine GenDevFaceSurfByRH_Tan(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount,InFaceGearObj,InMachineDevObj,OutPointTable)
        use TAN_BasicFunction
        use TAN_NumericAlgebra
        use TAN_InvGear
        implicit none
        real::InRmin,InRMax,InHMin,InHMax
        integer::InRCount,InHCount
        type(FaceGear_TAN)::InFaceGearObj
        type(FaceMachineDev_TAN)::InMachineDevObj
        REAL::OutPointTable(:,:,:)
        real,pointer::pTmpRList(:),pTmpHList(:)
        integer::i,j
        call BuildArithmeticListAndCreatSpace_Tan(InRmin,InRMax,InRCount+2,pTmpRList)
        call BuildArithmeticListAndCreatSpace_Tan(InHMin,InHMax,InHCount+2,pTmpHList)
        !计算转角
        call InFaceGearObj%CalRotAngMachine(InMachineDevObj)
        !循环得到差曲面
        do i=1,InRCount
            do j=1,InHCount
                call InFaceGearObj%CalRH1PointMachine(pTmpRList(i+1),pTmpHList(j+1),InMachineDevObj,OutPointTable(1:3,i,j))
                OutPointTable(4,i,j)=pTmpRList(i+1)
                OutPointTable(5,i,j)=pTmpHList(j+1)
            end do
        end do
        deallocate(pTmpRList)
        deallocate(pTmpHList)
        !deallocate(pTmpFydTable)
        return
    end subroutine
    !生成误差敏感矩阵
    !生成误差向量
    subroutine GenDevVarVector_TAN(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount,InFaceGearObj,InMachineDevObj,OutDevVarVector)
    implicit none
    real::InRmin,InRMax,InHMin,InHMax
    integer::InRCount,InHCount
    type(FaceGear_TAN)::InFaceGearObj
    type(FaceMachineDev_TAN)::InMachineDevObj    
    real,allocatable::pTmpPointTable(:,:,:)
    real::OutDevVarVector(:)
    real,allocatable::pTmpUV(:)
    integer::i,j,k
    allocate(pTmpPointTable(5,InRCount,InHCount))
    allocate(pTmpUV(2))
    call GenDevFaceSurfByRH_Tan(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount,InFaceGearObj,InMachineDevObj,pTmpPointTable)
    k=1
    do i=1,size(pTmpPointTable,2)
        do j=1,size(pTmpPointTable,3)
            pTmpUV(1:2)=pTmpPointTable(4:5,i,j)
            OutDevVarVector(k)=FindPointToCubicSurfMinL2DirectedDistance_Tan(pTmpPointTable(1:3,i,j),InFaceGearObj%Surf, InFaceGearObj%MachineNormalNotation,pTmpUV)
            k=k+1
        end do
    end do
    deallocate(pTmpPointTable)
    deallocate(pTmpUV)
    return
    end subroutine GenDevVarVector_TAN
    !为了向量化误差对面齿轮啮合影响的敏感度，构建距离向量函数
    subroutine AuxiliaryCalDevCoefToFaceSurfDist_TAN(InDevList, OutDistVector, InFFuncObjPrtList)
    implicit none
    real :: InDevList(:)
    real :: OutDistVector(:)
    type(c_ptr),optional:: InFFuncObjPrtList(:)
    type(FaceGear_TAN),pointer::TmpFaceGear
    real,pointer::TmpRHPara(:)
    type(FaceMachineDev_TAN),pointer::pTmpMachineDevObj
    integer::i,j,k
    !real,pointer::TmpRmin,TmpRMax,TmpHMin,TmpHMax
    integer::TmpRCount,TmpHCount        
    call c_f_pointer(InFFuncObjPrtList(1), TmpFaceGear)
    call c_f_pointer(InFFuncObjPrtList(2), TmpRHPara,[6])
    TmpRCount=int(TmpRHPara(3))
    TmpHCount=int(TmpRHPara(6))
    allocate(pTmpMachineDevObj)
    pTmpMachineDevObj%ThetaCX=InDevList(1)
    pTmpMachineDevObj%CUX=InDevList(2)
    pTmpMachineDevObj%CUY=InDevList(3)
    pTmpMachineDevObj%CUZ=InDevList(4)
    pTmpMachineDevObj%betaCorrect=InDevList(5)
    !得到差曲面
    call GenDevVarVector_TAN(TmpRHPara(1),TmpRHPara(2),TmpRCount,TmpRHPara(4),TmpRHPara(5),TmpHCount,TmpFaceGear,pTmpMachineDevObj,OutDistVector)
    deallocate(pTmpMachineDevObj)
    return
    end subroutine AuxiliaryCalDevCoefToFaceSurfDist_TAN
    !subroutine AuxiliaryCalDevCoefToFaceSurfDist_TAN(InDevList, OutDistVector, InFFuncObjPrtList)
    !implicit none
    !real :: InDevList(:)
    !real :: OutDistVector(:)
    !type(c_ptr),optional:: InFFuncObjPrtList(:)
    !type(FaceGear_TAN),pointer::TmpFaceGear
    !real,pointer::TmpRHPara(:)
    !type(FaceMachineDev_TAN),pointer::pTmpMachineDevObj
    !real,allocatable::pTmpPointTable(:,:,:)
    !real,allocatable::pTmpUV(:)
    !integer::i,j,k
    !!real,pointer::TmpRmin,TmpRMax,TmpHMin,TmpHMax
    !integer::TmpRCount,TmpHCount        
    !call c_f_pointer(InFFuncObjPrtList(1), TmpFaceGear)
    !call c_f_pointer(InFFuncObjPrtList(2), TmpRHPara,[6])
    !TmpRCount=int(TmpRHPara(3))
    !TmpHCount=int(TmpRHPara(6))
    !allocate(pTmpMachineDevObj)
    !allocate(pTmpPointTable(5,TmpRCount,TmpHCount))
    !allocate(pTmpUV(2))
    !pTmpMachineDevObj%ThetaCX=InDevList(1)
    !pTmpMachineDevObj%CUX=InDevList(2)
    !pTmpMachineDevObj%CUY=InDevList(3)
    !pTmpMachineDevObj%CUZ=InDevList(4)
    !pTmpMachineDevObj%betaCorrect=InDevList(5)
    !!得到差曲面
    !call GenDevFaceSurfByRH_Tan(TmpRHPara(1),TmpRHPara(2),TmpRCount,TmpRHPara(4),TmpRHPara(5),TmpHCount,TmpFaceGear,pTmpMachineDevObj,pTmpPointTable)
    !!遍历pTmpPointTable，计算pTmpPointTable到TmpFaceGear的Surf距离,并存到向量OutDistVector中
    !k=1
    !do i=1,size(pTmpPointTable,2)
    !    do j=1,size(pTmpPointTable,3)
    !        pTmpUV(1:2)=pTmpPointTable(4:5,i,j)
    !        OutDistVector(k)=FindPointToCubicSurfMinL2DirectedDistance_Tan(pTmpPointTable(1:3,i,j),TmpFaceGear%Surf, TmpFaceGear%MachineNormalNotation,pTmpUV)
    !        k=k+1
    !    end do
    !end do
    !deallocate(pTmpMachineDevObj)
    !deallocate(pTmpPointTable)
    !deallocate(pTmpUV)
    !return
    !end subroutine AuxiliaryCalDevCoefToFaceSurfDist_TAN
    !生成误差敏感矩阵
  !  !转置后才为标准误差敏感矩阵
    subroutine GenSensitiveMatrixForOneSide_TAN(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount, InObj1, ResultMatrix)
    use TAN_NumericDiff
    implicit none
    real, intent(in) :: InRmin,InRMax,InHMin,InHMax
    integer, intent(in) :: InRCount,InHCount
    type(FaceGear_TAN), intent(in),target :: InObj1
    real, intent(out) :: ResultMatrix(:,:)    
    integer :: i
    type(c_ptr),allocatable:: pTmpFFuncObjPrtList(:)
    real,allocatable::pTmpDevVar(:,:)
    real,allocatable,target::pTmpRHPara(:)
    allocate(pTmpFFuncObjPrtList(2))
    allocate(pTmpDevVar(5,2))!5个误差变量，第二维为差分值
    !allocate(pTmpDevVarIndex(InObj1%DevCount))
    allocate(pTmpRHPara(6))
    pTmpRHPara=[InRmin,InRMax,real(InRCount),InHMin,InHMax,real(InHCount)]
    pTmpFFuncObjPrtList(1)=c_loc(InObj1)
    pTmpFFuncObjPrtList(2)=c_loc(pTmpRHPara)
    
    !pTmpDevVarIndex=[2,3,5]
    
    pTmpDevVar=0d0
    pTmpDevVar(1:size(InObj1%DevVar),2)=InObj1%DevVar
    do i=1,size(InObj1%DevIndex)
        call FPartialDeriveVectorFunctionByCentralDiff_Tan(pTmpDevVar(:,1),AuxiliaryCalDevCoefToFaceSurfDist_TAN,InObj1%DevIndex(i),ResultMatrix(:,i),pTmpFFuncObjPrtList,pTmpDevVar(i,2))
    end do
    deallocate(pTmpFFuncObjPrtList)
    deallocate(pTmpDevVar)
    deallocate(pTmpRHPara)    
    end subroutine GenSensitiveMatrixForOneSide_TAN
    !生成测量齿面点
    
  


  
end module TAN_FaceGear