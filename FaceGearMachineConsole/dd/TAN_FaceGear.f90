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
        real::HMean=0!节点对应的齿高参数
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
        real,allocatable::MeasurePointTable(:,:,:)!测量点坐标,总共8维，前3维坐标，后3维法线,最后2维为R和H值
        type(CubicSurf_Tan)::DevSurf  !误差齿面        
        ! FaceGearRect矩形区域参数
        real,allocatable::FaceGearRect(:,:)  ! (2,2)面齿轮矩形区域参数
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
    subroutine TheoryFaceGearSurf_DefinePara_Tan(this,InSideNotation,Inalphan,InMmn,InZ2,Inbeta,InBB,InRMin,InRMax)
    implicit none
    class(FaceGear_Tan)::this
    integer::InSideNotation
    real::Inalphan,InMmn,InZ2,Inbeta,InBB
    real,optional::InRMin,InRMax
    this%SideNotation=InSideNotation
    this%alphan=Inalphan
    this%mmn=InMmn
    this%Z2=InZ2
    this%beta=Inbeta
    this%BB=InBB
    this%RMean=this%Z2*this%mmn/2
    if(present(InRMin)) then
        this%RMin=InRMin
    else        
        this%RMin=this%RMean-this%BB/2
    end if
    if(present(InRMax)) then
        this%RMax=InRMax
    else        
        this%RMax=this%RMean+this%BB/2
    end if
    return
    end subroutine TheoryFaceGearSurf_DefinePara_Tan

    !计算面齿轮曲面参数
    subroutine TheoryFaceGearSurf_CalcPara_Tan(this,InZ1,InStandardInvInitialAngle)
    implicit none
    class(FaceGear_Tan)::this
    real::InZ1,InStandardInvInitialAngle 
    ! 计算面齿轮相关参数
    this%delta=ATAN(this%Z2/InZ1)    
    this%i21=InZ1/this%Z2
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
    this%HMean=-InInv%rm1
    THIS%InvGearPtr => InInv
    !this%RMin=InRMin
    ! this%RMax=InRMax
    !if(present(InRMin)) then
    !    
    !end if
    !if(present(InRMax)) then
    !   
    !end if
    ! 分配并计算FaceGearRect根据Mathematica公式
    ! FaceGearRect = {{FaceGearRMin, FaceGearRMax}, {-(da1/2), -(df1/2)}}
    if (.not. allocated(this%FaceGearRect)) then
        allocate(this%FaceGearRect(2,2))
    end if
    
    this%FaceGearRect(1,1) = this%RMin        ! FaceGearRMin
    this%FaceGearRect(1,2) = this%RMax        ! FaceGearRMax  
    this%FaceGearRect(2,1) = -(InInv%da1/2.0) ! -(da1/2)
    this%FaceGearRect(2,2) = -(InInv%df1/2.0) ! -(df1/2)
    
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
    if (ALLOCATED(this%MeasurePointTable)) then
        deallocate (this%MeasurePointTable)
    end if    
    call this%DevSurf%DeleteSpace()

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
        ! 清理FaceGearRect内存
    if (ALLOCATED(this%FaceGearRect)) then
        deallocate(this%FaceGearRect)
    end if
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
    
    real function GetFydByRH_Tan(InRR,InHH, rb, beta, i21,InSideNotation,OutOptSingularNotation) result(ans)
        use TAN_NumericOptimization
        implicit none
        real,target::InRR,InHH, rb, beta, i21
        real,pointer:: pVar(:)
        integer,optional::OutOptSingularNotation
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
        if(present(OutOptSingularNotation)) then
            if (ABS(ans) .LT. 1.0E-6) then
                OutOptSingularNotation=0
                write(6,*) OutOptSingularNotation
            else
                OutOptSingularNotation=1
            end if
        end if
        ans=pVar(1)    
        deallocate(pVar)
        deallocate(pTempFuncObjPrtList)
        return
    end function
    !求根切线
    subroutine GenSingularCurveWithoutModify_TAN(InRMin,InROffset,InHMin,InHMax,InHCount, rb, beta, i21,InSideNotation)
    implicit none    
    real::InRMin,InROffset,InHMin,InHMax, rb, beta, i21,InSideNotation
    integer::InHCount
    
    return
    end subroutine GenSingularCurveWithoutModify_TAN
    
    
    !设置不奇异的HMin点
    real function GetNonSingularRMin_Tan(InRMin,InH, rb, beta, i21,InSideNotation) result(ans)
        implicit none
        real::InRMin, InH,rb, beta, i21
        integer::InSideNotation
        real::TmpHMin,TmpFyd
        real::TmpT,TmpTheta1
        real,allocatable::pTmpPoint(:)
        integer:: tmpSingularNotation

        TmpFyd=GetFydByRH_Tan(InRMin,InH,  rb, beta, i21,InSideNotation,tmpSingularNotation)
        if (tmpSingularNotation .EQ. 0) then!最低点不奇异
            ans=InRMin
            return
        else!最低点奇异，就要进行求解计算
            allocate(pTmpPoint(3))
            call CalTAndTheta1Aboutfyd_Tan(TmpFyd, InH, rb, beta, i21, TmpT,TmpTheta1)
            call ExplicitFaceGearSurf_Tan(TmpTheta1, TmpT,  rb, beta, i21, pTmpPoint)
            ans=sqrt(pTmpPoint(1)**2+pTmpPoint(2)**2)
            !ans=pTmpPoint(3)
            deallocate(pTmpPoint)
            return               
        end if
    end function
    !基于RH的齿面网格点
    subroutine GenTheroyFaceSurfByRH_Tan(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount,InInvObj,IOFaceObj)
        use TAN_BasicFunction
        use TAN_NumericAlgebra
        use TAN_InvGear
        implicit none
        real::InRmin,InRMax,InHMin,InHMax
        real::TmpHMin
        integer::InRCount,InHCount
        type(InvGear_Tan)::InInvObj
        type(FaceGear_Tan)::IOFaceObj
        integer:: tmpSingularNotation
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
        call BuildArithmeticListAndCreatSpace_Tan(InHMin,InHMax,InHCount,pTmpHList)!H有可能由于奇异值改变
        call IOFaceObj%CreateSpace(InRCount,InHCount)
        tmpI21=InInvObj%Z1/IOFaceObj%Z2
        TmpFyd=GetNonSingularRMin_Tan(pTmpRList(1),pTmpHList(1), InInvObj%rb, IOFaceObj%beta, InInvObj%Z1/IOFaceObj%Z2,IOFaceObj%SideNotation)
        TmpFyd=GetFydByRH_Tan(pTmpRList(1),pTmpHList(1), InInvObj%rb, IOFaceObj%beta, InInvObj%Z1/IOFaceObj%Z2,IOFaceObj%SideNotation,tmpSingularNotation)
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
    !FGetFaceSurftheta1ByRH,用于提供初值
    subroutine CalFaceGearTheta1TByRHMachine_Tan( InRR,InHH,InInvGear,InFaceGear,InMachineDev,OutOptT,OutOptTheta1,OutOptHH)
    implicit none
    real,intent(in)::InRR,InHH
    type(InvGear_TAN),intent(in) ::InInvGear
    type(FaceGear_TAN),intent(in)::InFaceGear
    type(FaceMachineDev_TAN),intent(in) ::InMachineDev
    real,optional,intent(out)::OutOptT,OutOptTheta1,OutOptHH
    real::tmpFyd,tmpT,tmpTheta1,tmpHH
    tmpFyd=GetFydByFaceRMachine_TAN(InRR,InHH,InInvGear,InFaceGear,InMachineDev)
    call CalTheta1AndTAboutFydAndHH_TAN( tmpFyd, InHH, InFaceGear%i21, InInvGear%rb, InFaceGear%RMean, InFaceGear%beta, InMachineDev%ThetaCX,  InMachineDev%CUX, InMachineDev%CUY, InMachineDev%CUZ, InMachineDev%betaCorrect,tmpT,tmpTheta1,tmpHH)
    if (PRESENT(OutOptT)) then
        OutOptT=tmpT
    end if
    if (PRESENT(OutOptTheta1)) then
        OutOptTheta1=tmpTheta1
    end if
    if (PRESENT(OutOptHH)) then
        OutOptHH=tmpHH
    end if
    return
    end subroutine CalFaceGearTheta1TByRHMachine_Tan
    
    !FGetFaceSurfPointByRH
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
    !!生成测量齿面点
    subroutine GenFaceGearMeasurePointByRH_Tan(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount,InFaceGearObj,OutOptPointTable)
        use TAN_BasicFunction
        use TAN_NumericAlgebra
        use TAN_InvGear
        implicit none
        real::InRmin,InRMax,InHMin,InHMax
        integer::InRCount,InHCount
        type(FaceGear_TAN),target::InFaceGearObj        
        REAL,optional,target::OutOptPointTable(:,:,:)
        real,pointer::tmpPointTable(:,:,:)
        real,pointer::pTmpRList(:),pTmpHList(:)
        integer::i,j
        call BuildArithmeticListAndCreatSpace_Tan(InRmin,InRMax,InRCount+2,pTmpRList)
        call BuildArithmeticListAndCreatSpace_Tan(InHMin,InHMax,InHCount+2,pTmpHList)
        if(present(OutOptPointTable)) then
            tmpPointTable=>OutOptPointTable            
        else
            if(allocated(InFaceGearObj%MeasurePointTable)) then
                deallocate(InFaceGearObj%MeasurePointTable)
            end if
            allocate(InFaceGearObj%MeasurePointTable(8,InRCount,InHCount))
            tmpPointTable=>InFaceGearObj%MeasurePointTable
            InFaceGearObj%MeasureSurfRCount=InRCount
            InFaceGearObj%MeasureSurfHCount=InHCount
        end if
        !循环得到差曲面
        do i=1,InRCount
            do j=1,InHCount
                call InFaceGearObj%Surf%CalPoint(pTmpRList(i+1),pTmpHList(j+1),tmpPointTable(1:3,i,j))
                call InFaceGearObj%Surf%CalNormal(pTmpRList(i+1),pTmpHList(j+1),tmpPointTable(4:6,i,j))
            end do
        end do
        tmpPointTable(7,1:InRCount,1)=pTmpRList(2:(InRCount+1))
        tmpPointTable(8,1,1:InHCount)=pTmpHList(2:(InHCount+1))
        if(InFaceGearObj%SideNotation==-1) then
            tmpPointTable(4:6,:,:)=-tmpPointTable(4:6,:,:)
        end if
        deallocate(pTmpRList)
        deallocate(pTmpHList)
        !deallocate(pTmpFydTable)
        return        
    end subroutine
    !输出克林贝格齿轮测量文件
    subroutine ExportKLGearMeasurePointCloudFile_TAN(InFaceMeasurePointTable,InFileName,InOptionalToothAngle)
        !use ifort
        use TAN_BasicFunction
        use TAN_NumericAlgebra
        implicit none
        real::InFaceMeasurePointTable(:,:,:)
        character(len=*),intent(in)::InFileName
        real,optional,intent(in)::InOptionalToothAngle
        real::TmpToothAngle
        integer::i,j,iCount,jCount,iIndex
        real,allocatable::tmpVec(:)
        character(len=20) :: current_date, current_time
        iCount=size(InFaceMeasurePointTable,2)
        jCount=size(InFaceMeasurePointTable,3)
        !call getdat(current_date, current_time)
        !call date_and_time(current_date, current_time)
        if(present(InOptionalToothAngle)) then
            TmpToothAngle=InOptionalToothAngle
        else
            TmpToothAngle=0.0d0
        end if
        allocate(tmpVec(6))
        !齿面偏差点的生成               
        open(unit=510,file=InFileName,status='replace')
        WRITE(510,*) '         LINKE FLANKE RAD'
        WRITE(510,*) '         DATUM / ZEIT         :', trim(get_datetime_string())
        WRITE(510,*) ''
        WRITE(510,*) ''
        WRITE(510,*)'         ---------------------------------------------------------------'
        WRITE(510,*)'           J  I       XP         YP         ZP      XN     YN     ZN'
        WRITE(510,*)'         ---------------------------------------------------------------'
        WRITE(510,'(A, I3, A, I3, A)')'          IN SPALTE',(iCount+1)/2,' / ZEILE',(jCount+1)/2,':   ZAHNDICKENWINKEL =  '//num_to_str(TmpToothAngle)//'rad'        
        do i=1,iCount
            do j=1,jCount
                iIndex=iCount-i+1
                tmpVec(1)=-InFaceMeasurePointTable(2,iIndex,j)
                tmpVec(2)=-InFaceMeasurePointTable(1,iIndex,j)
                tmpVec(3)=-InFaceMeasurePointTable(3,iIndex,j)
                tmpVec(4)=-InFaceMeasurePointTable(5,iIndex,j)
                tmpVec(5)=-InFaceMeasurePointTable(4,iIndex,j)
                tmpVec(6)=-InFaceMeasurePointTable(6,iIndex,j)
                call CalVectorNormalize_Tan(tmpVec(4:6),tmpVec(4:6))
                !WRITE(510,'(f10.4,f10.4,f10.4,f10.4,f10.4,f10.4)') tmpVec(1), tmpVec(2), tmpVec(3), tmpVec(4), tmpVec(5), tmpVec(6)
                WRITE(510,'(I12,I5,f10.4,f10.4,f10.4,f10.4,f10.4,f10.4)')I, J, tmpVec(1), tmpVec(2), tmpVec(3), tmpVec(4), tmpVec(5), tmpVec(6)
            end do
        end do
        close(510)
        deallocate(tmpVec)
        return
    end subroutine ExportKLGearMeasurePointCloudFile_TAN
    !导入克林贝格齿轮测量偏差文件
    subroutine ImportKLGearMeasurePointCloudFileObj_TAN(InFileName,InWidthCount,InHeightCount,OutDevVector,OutErrorNotation)
        use TAN_ImportData
        implicit none
        character(len=*),intent(in)::InFileName
        real,allocatable::OutDevVector(:)
        integer,parameter::tmpOpenFileIndexNum=511
        integer::InWidthCount,InHeightCount
        integer::iUnit,i,j,iCount,jCount
        integer::TotalPointCount
        integer::OutErrorNotation
        character(len=256)::tmpReadLine
        real,allocatable::tmpReadTable(:,:)
        integer::iIndex,jInDex
        real :: a1, a2, a3, a4, a5, a6, a7, a8
        if(allocated(OutDevVector)) then
            deallocate(OutDevVector)
        end if
        !进行文本读取
        open (UNIT=tmpOpenFileIndexNum,FILE=InFileName,FORM='FORMATTED')
        OutErrorNotation=0
        TotalPointCount=CalDatFileRowNumByIndex(tmpOpenFileIndexNum)
        if((InWidthCount*InHeightCount).ne.(TotalPointCount-7)) then
            OutErrorNotation=1
            close(tmpOpenFileIndexNum)
            return
        end if
        allocate(OutDevVector(TotalPointCount-7))        
        allocate(tmpReadTable(InWidthCount,InHeightCount))
        do i=1,7
            read(tmpOpenFileIndexNum,*)
        end do        
        tmpReadTable=0d0
        !tmpReadTable(i,InHeightCount-j+1)
        do i=1,InWidthCount
            do j=1,InHeightCount
                read(tmpOpenFileIndexNum, *) iIndex, jInDex, a3, a4, a5, a6, a7,a8, tmpReadTable(InWidthCount-i+1,j)
                !read(trim(tmpReadLine), *) tmpReadTable(i,InHeightCount-j+1)
            end do
        end do
        do i=1,InWidthCount
            do j=1,InHeightCount
                OutDevVector(j+(i-1)*InHeightCount)=tmpReadTable(i,j)
                !read(trim(tmpReadLine), *) tmpReadTable(i,InHeightCount-j+1)
            end do
        end do
        close(tmpOpenFileIndexNum)
        return
    end subroutine
    
    !根据条形偏差量生成误差曲面
    subroutine GenFaceGearDevSurfObjByDevVector_Tan(InBarDevList,InFaceGearObj,OutOptDevSurf)
        implicit none        
        type(FaceGear_TAN),target::InFaceGearObj
        real,intent(in)::InBarDevList(:)
        type(CubicSurf_TAN),optional,target::OutOptDevSurf
        real,allocatable::TmpPointDevTable(:,:,:)
        !real::TestDistTable(9,5)
        integer::i,j,k
        real::tmpR,tmpH,tmpL,tmpAlpha
        !if(size(InBarDevList)/2/=size(OutPointDevTable,1)) then
        !    print*, "Error in MapBarDevToMeasurePoint_Tan: size of InBarDevList and OutPointDevTable do not match!"
        !    stop
        !end if
        
        !if(present(OutOptPointDevTable)) then
        !    TmpPointDevTable=>OutOptPointDevTable
        !else
        !    if(allocated(InFaceGearObj%DevPointTable)) then
        !        deallocate(InFaceGearObj%DevPointTable)
        !    end if
        !    allocate(InFaceGearObj%DevPointTable(3,InFaceGearObj%MeasureSurfRCount,InFaceGearObj%MeasureSurfHCount))
        !    TmpPointDevTable=>InFaceGearObj%DevPointTable
        !end if        
        !tmpColumnCount=size(InFaceGearObj%MeasurePointTable,3)
        allocate(TmpPointDevTable(3,InFaceGearObj%MeasureSurfRCount,InFaceGearObj%MeasureSurfHCount))
        do k=1,size(InBarDevList)
            i=(k-1)/InFaceGearObj%MeasureSurfHCount+1
            j=mod(k-1,InFaceGearObj%MeasureSurfHCount)+1
            if(j==0) then
                j=InFaceGearObj%MeasureSurfHCount
            end if
            TmpPointDevTable(1:3,i,j)=InBarDevList(k)*InFaceGearObj%MeasurePointTable(4:6,i,j)+InFaceGearObj%MeasurePointTable(1:3,i,j)
        end do
        if(present(OutOptDevSurf)) then
            call BuildCubicSurfObject_Tan(InFaceGearObj%MeasurePointTable(7,:,1),InFaceGearObj%MeasurePointTable(8,1,:),TmpPointDevTable,OutOptDevSurf)
        else
            call BuildCubicSurfObject_Tan(InFaceGearObj%MeasurePointTable(7,:,1),InFaceGearObj%MeasurePointTable(8,1,:),TmpPointDevTable,InFaceGearObj%DevSurf)
        end if        
        deallocate(TmpPointDevTable)
        return
    end subroutine
    
    !生成相对速度矩阵，对应V12InS2FaceToothCorrect
    subroutine GenV12InS2FaceToothCorrectMatrix_TAN(theta1, i21, beta, FaceGearRMean, ThetaCX,  CUX,CUY, CUZ, betaCorrect,  M)
    use TAN_BasicFunction
    implicit none
    REAL, INTENT(IN) :: i21, beta, betaCorrect, ThetaCX, theta1, CUY, CUZ, FaceGearRMean, CUX
    REAL:: M(3,4)
    REAL:: cb, sb, ct, st, cbt, sbt, ci, si  ! 预计算中间变量
    ! 计算常用中间变量（优化计算速度）
    cb = COS(beta)
    sb = SIN(beta)
    ct = COS(ThetaCX)
    st = SIN(ThetaCX)
    cbt = COS(beta + betaCorrect)
    sbt = SIN(beta + betaCorrect)
    ci = COS(i21 * theta1)
    si = SIN(i21 * theta1)
    ! 初始化矩阵为0
    M = 0.0D0
    ! 第1行元素
    M(1,1) = 0.0D0
    M(1,2) = -i21 + cbt * ct
    M(1,3) = ct * sbt * si + ci * st
    M(1,4) = -cbt * ci * (CUY * ct + (CUZ + FaceGearRMean) * st) + CUX * (ct * si + ci * sbt * st)
    ! 第2行元素（利用反对称性）
    M(2,1) = -M(1,2)  ! = i21 - cbt * ct
    M(2,2) = 0.0D0
    M(2,3) = ci * ct * sbt - si * st
    M(2,4) = CUX * ci * ct + si * (-CUX * sbt * st + cbt * (CUY * ct + (CUZ + FaceGearRMean) * st))
    ! 第3行元素（利用反对称性）
    M(3,1) = -M(1,3)  ! = -ct * sbt * si - ci * st
    M(3,2) = -M(2,3)  ! = -ci * ct * sbt + si * st
    M(3,3) = 0.0D0
    M(3,4) = CUX * cbt * st + sbt * (CUY * ct + (CUZ + FaceGearRMean) * st)
    ! 第4行元素（全为0）
    ! M(4,1:4) = 0.0D0  ! 已初始化
    return
    end subroutine GenV12InS2FaceToothCorrectMatrix_TAN
    !生成相对速度矩阵，对应V12InS2FaceToothCorrect
    subroutine GenV12InS2FaceToothCorrectMatrixByObj_TAN(theta1, InFaceObj, InDevObj,  OutMatrix)
    implicit none
    REAL, INTENT(IN) :: theta1
    type(FaceGear_TAN),intent(in)::InFaceObj
    type(FaceMachineDev_TAN),intent(in)::InDevObj
    real, intent(out) :: OutMatrix(3,4)
    call GenV12InS2FaceToothCorrectMatrix_TAN(theta1, InFaceObj%i21, InFaceObj%beta, InFaceObj%RMean, InDevObj%ThetaCX,  InDevObj%CUX,InDevObj%CUY, InDevObj%CUZ, InDevObj%betaCorrect,  OutMatrix)
    return
    end subroutine GenV12InS2FaceToothCorrectMatrixByObj_TAN
    !计算文本4，根据机床反调量进一步求渐开线齿轮偏差
    !对应MeshEquFaceToothCorrect[theta1, RR, HH]
    !啮合方程
    real function MesheEquFaceToothCorrect(theta1,InRR,InHH,InDevSurfObj, InMachineDevObj, InFaceGearObj ) result(ans)  
    use TAN_NumericAlgebra
    implicit none
    real::theta1,InRR,InHH
    type(CubicSurf_TAN)::InDevSurfObj
    type(FaceMachineDev_TAN):: InMachineDevObj
    type(FaceGear_Tan):: InFaceGearObj
    real,allocatable::Vec(:),NVec(:)
    real,allocatable::V12Matrix(:,:)
    !申请内存空间存放点向量和法向量
    allocate(Vec(3),NVec(3))
    allocate(V12Matrix(3,4))
    !!计算法向量和点向量
    call InDevSurfObj%CalPoint(InRR,InHH,Vec)
    call InDevSurfObj%CalNormal(InRR,InHH,NVec)
    call GenV12InS2FaceToothCorrectMatrixByObj_TAN(theta1, InFaceGearObj, InMachineDevObj,V12Matrix)
    call CalMatrixMultiVector_Tan(V12Matrix(1:3,1:3),Vec,Vec)
    Vec=Vec+V12Matrix(1:3,4)
    ans=FCalDotProduct_Tan(NVec,Vec)
    !释放内存
    deallocate(Vec,NVec)
    deallocate(V12Matrix)
    return
    end function MesheEquFaceToothCorrect
    !计算反求渐开线Z坐标
    real function GetInvSurfByFaceToothCorrectZ_TAN(theta1,InRR,InHH,InDevSurfObj, InMachineDevObj, InFaceGearObj) result(OutZ)
    IMPLICIT NONE
    type(CubicSurf_TAN), INTENT(IN) :: InDevSurfObj
    TYPE(FaceMachineDev_TAN), INTENT(IN) :: InMachineDevObj
    TYPE(FaceGear_Tan), INTENT(IN) :: InFaceGearObj
    REAL,INTENT(IN) :: theta1,InRR,InHH
    REAL,allocatable :: Vec(:)  ! 三维向量
    ! 局部变量
    REAL :: ThetaCX, CUY, CUZ, betaCorrect
    REAL :: i21, beta, FaceGearRMean
    REAL :: cbt, sbt, ci1, si1, ct, st
    REAL :: temp1, temp2, temp3
    allocate(Vec(3))
    call InDevSurfObj%CalPoint(InRR,InHH,Vec)
    ! 从派生类型中提取参数
    ThetaCX = InMachineDevObj%ThetaCX
    CUY = InMachineDevObj%CUY
    CUZ = InMachineDevObj%CUZ
    betaCorrect = InMachineDevObj%betaCorrect
    i21 = InFaceGearObj%i21
    beta = InFaceGearObj%beta
    FaceGearRMean = InFaceGearObj%RMean
    ! 预计算常用三角函数值
    cbt = COS(beta + betaCorrect)
    sbt = SIN(beta + betaCorrect)
    ci1 = COS(i21 * theta1)
    si1 = SIN(i21 * theta1)
    ct = COS(ThetaCX)
    st = SIN(ThetaCX)
    ! 计算表达式各部分
    temp1 = CUZ + FaceGearRMean - cbt * Vec(3) + sbt * (-ci1 * Vec(1) + Vec(2) * si1)
    temp2 = CUY - ci1 * Vec(2) - Vec(1) * si1
    ! 最终结果计算
    OutZ = -ct * temp1 + temp2 * st
    deallocate(Vec)
    return
    end function GetInvSurfByFaceToothCorrectZ_TAN
    !基于theta1,InRR,InHH的反求渐开线齿面方程
    subroutine CalInvSurfByFaceToothCorrect1Point_Tan(theta1,InRR,InHH,InDevSurfObj, InMachineDevObj, InFaceGearObj, ResultVec)    
    implicit none
    real,INTENT(IN) :: theta1,InRR,InHH
    type(CubicSurf_TAN) :: InDevSurfObj
    TYPE(FaceMachineDev_TAN):: InMachineDevObj
    TYPE(FaceGear_Tan) :: InFaceGearObj
    REAL:: ResultVec(3)
    real,allocatable::Vec(:)    
    REAL:: t1,ct1,st1,cth,sth,cb,ci1,si1
    allocate(Vec(3))
    call InDevSurfObj%CalPoint(InRR,InHH,Vec)
    t1 = InFaceGearObj%i21*theta1
    ct1 = COS(theta1)
    st1 = SIN(theta1)
    cth = COS(InMachineDevObj%ThetaCX)
    sth = SIN(InMachineDevObj%ThetaCX)
    cb = COS(InFaceGearObj%beta+InMachineDevObj%betaCorrect)
    ci1 = COS(t1)
    si1 = SIN(t1)
    ResultVec(1) = -ct1*(InMachineDevObj%CUX+Vec(3)*SIN(InFaceGearObj%beta+InMachineDevObj%betaCorrect)+cb*(-ci1*Vec(1)+Vec(2)*si1))+st1*(cth*(-InMachineDevObj%CUY+ci1*Vec(2)+Vec(1)*si1)-(InFaceGearObj%RMean+InMachineDevObj%CUZ-cb*Vec(3)+SIN(InFaceGearObj%beta+InMachineDevObj%betaCorrect)*(-ci1*Vec(1)+Vec(2)*si1))*sth)
    ResultVec(2) = st1*(InMachineDevObj%CUX+Vec(3)*SIN(InFaceGearObj%beta+InMachineDevObj%betaCorrect)+cb*(-ci1*Vec(1)+Vec(2)*si1))+ct1*(cth*(-InMachineDevObj%CUY+ci1*Vec(2)+Vec(1)*si1)-(InFaceGearObj%RMean+InMachineDevObj%CUZ-cb*Vec(3)+SIN(InFaceGearObj%beta+InMachineDevObj%betaCorrect)*(-ci1*Vec(1)+Vec(2)*si1))*sth)
    ResultVec(3) = -cth*(InFaceGearObj%RMean+InMachineDevObj%CUZ-cb*Vec(3)+SIN(InFaceGearObj%beta+InMachineDevObj%betaCorrect)*(-ci1*Vec(1)+Vec(2)*si1))+(InMachineDevObj%CUY-ci1*Vec(2)-Vec(1)*si1)*sth
    deallocate(Vec)
    end subroutine CalInvSurfByFaceToothCorrect1Point_Tan
    
    !构建辅助函数以求解theta1和RR
    real function AuxiliaryCalTheta1AndRR_TAN(InVarList, InFFuncObjPrtList) result(ans)
    implicit none
    real :: InVarList(:)!对应theta1和RR
    type(c_ptr),optional:: InFFuncObjPrtList(:)
    real::Equ1,Equ2
    real,pointer::tmpHH
    type(CubicSurf_TAN),pointer::tmpDevSurfObj
    type(FaceMachineDev_TAN),pointer:: tmpMachineDevObj
    type(FaceGear_Tan),pointer:: tmpFaceGearObj
    real,pointer::tmpZ
    call c_f_pointer(InFFuncObjPrtList(1), tmpHH)
    call c_f_pointer(InFFuncObjPrtList(2), tmpDevSurfObj)
    call c_f_pointer(InFFuncObjPrtList(3), tmpMachineDevObj)
    call c_f_pointer(InFFuncObjPrtList(4), tmpFaceGearObj)
    call c_f_pointer(InFFuncObjPrtList(5), tmpZ)
    Equ1=MesheEquFaceToothCorrect(InVarList(1),InVarList(2),tmpHH,tmpDevSurfObj, tmpMachineDevObj, tmpFaceGearObj )
    Equ2=GetInvSurfByFaceToothCorrectZ_TAN(InVarList(1),InVarList(2),tmpHH,tmpDevSurfObj, tmpMachineDevObj, tmpFaceGearObj )-tmpZ
    ans=Equ1*Equ1+Equ2*Equ2
    return
    end function AuxiliaryCalTheta1AndRR_TAN
    !基于最优化方法，根据误差曲面和机床反调量，反求渐开线齿轮的theta1和RR
    subroutine CalTheta1AndRRByFaceToothCorrect_TAN(InInitialTheta1RR,InHH,InInvZ,InDevSurfObj, InMachineDevObj, InFaceGearObj,OutTheta1RR)
    use TAN_NumericOptimization
    implicit none
    real::InInitialTheta1RR(2)!输入输出参数，输入为初值
    real,target::InHH,InInvZ
    type(CubicSurf_TAN),target::InDevSurfObj
    type(FaceMachineDev_TAN),target:: InMachineDevObj
    type(FaceGear_Tan),target:: InFaceGearObj
    type(c_ptr),allocatable,target:: pTmpFFuncObjPrtList(:)
    real::OutTheta1RR(2)
    real,allocatable::pTmpVarList(:)    
    allocate(pTmpVarList(2))
    pTmpVarList(1:2)=InInitialTheta1RR(1:2)
    allocate(pTmpFFuncObjPrtList(5))
    pTmpFFuncObjPrtList(1)=c_loc(InHH)
    pTmpFFuncObjPrtList(2)=c_loc(InDevSurfObj)
    pTmpFFuncObjPrtList(3)=c_loc(InMachineDevObj)
    pTmpFFuncObjPrtList(4)=c_loc(InFaceGearObj)
    pTmpFFuncObjPrtList(5)=c_loc(InInvZ)
    OutTheta1RR(1)=FindMinValueWithoutConstrain_Tan(AuxiliaryCalTheta1AndRR_TAN,pTmpVarList,pTmpFFuncObjPrtList)
    OutTheta1RR(1:2)=pTmpVarList(1:2)
    deallocate(pTmpVarList)
    deallocate(pTmpFFuncObjPrtList)
    return
    end subroutine CalTheta1AndRRByFaceToothCorrect_TAN
    !构建辅助函数以求解对应渐开线坐标的theta1、RR和HH
    real function AuxiliaryCalTheta1RRHHByInvRRAndZ_TAN(InVarList, InFFuncObjPrtList) result(ans)
    implicit none
    real :: InVarList(:)!对应theta1和RR
    type(c_ptr),optional:: InFFuncObjPrtList(:)
    real::Equ1,Equ2,Equ3
    real,pointer::tmpInvRR
    type(CubicSurf_TAN),pointer::tmpDevSurfObj
    type(FaceMachineDev_TAN),pointer:: tmpMachineDevObj
    type(FaceGear_Tan),pointer:: tmpFaceGearObj
    real,pointer::tmpZ
    real,allocatable::tmpInvPoint(:)
    call c_f_pointer(InFFuncObjPrtList(1), tmpInvRR)
    call c_f_pointer(InFFuncObjPrtList(2), tmpDevSurfObj)
    call c_f_pointer(InFFuncObjPrtList(3), tmpMachineDevObj)
    call c_f_pointer(InFFuncObjPrtList(4), tmpFaceGearObj)
    call c_f_pointer(InFFuncObjPrtList(5), tmpZ)
    allocate(tmpInvPoint(3))
    call CalInvSurfByFaceToothCorrect1Point_Tan(InVarList(1),InVarList(2),InVarList(3),tmpDevSurfObj, tmpMachineDevObj, tmpFaceGearObj ,tmpInvPoint)
    Equ1=tmpInvPoint(1)**2+tmpInvPoint(2)**2-(tmpInvRR**2)
    Equ2=tmpInvPoint(3)-tmpZ
    Equ3=MesheEquFaceToothCorrect(InVarList(1),InVarList(2),InVarList(3),tmpDevSurfObj, tmpMachineDevObj, tmpFaceGearObj )
    ans=Equ1*Equ1+Equ2*Equ2+Equ3*Equ3
    deallocate(tmpInvPoint)
    return
    end function AuxiliaryCalTheta1RRHHByInvRRAndZ_TAN
    !基于最优化方法，根据误差曲面和机床反调量，由渐开线半径Z坐标,反求渐开线齿轮的theta1和RR
    subroutine CalTheta1AndRRHHByFaceToothCorrect_TAN(InInitialTheta1RR,InInvR,InInvZ,InDevSurfObj, InMachineDevObj, InFaceGearObj,OutTheta1RR)
    use TAN_NumericOptimization
    implicit none
    real::InInitialTheta1RR(3)!输入输出参数，输入为初值
    real,target::InInvR,InInvZ
    type(CubicSurf_TAN),target::InDevSurfObj
    type(FaceMachineDev_TAN),target:: InMachineDevObj
    type(FaceGear_Tan),target:: InFaceGearObj
    type(c_ptr),allocatable,target:: pTmpFFuncObjPrtList(:)
    real::OutTheta1RR(3)
    real,allocatable::pTmpVarList(:)    
    allocate(pTmpVarList(3))
    pTmpVarList(1:3)=InInitialTheta1RR(1:3)
    allocate(pTmpFFuncObjPrtList(5))
    pTmpFFuncObjPrtList(1)=c_loc(InInvR)
    pTmpFFuncObjPrtList(2)=c_loc(InDevSurfObj)
    pTmpFFuncObjPrtList(3)=c_loc(InMachineDevObj)
    pTmpFFuncObjPrtList(4)=c_loc(InFaceGearObj)
    pTmpFFuncObjPrtList(5)=c_loc(InInvZ)
    OutTheta1RR(1)=FindMinValueWithoutConstrain_Tan(AuxiliaryCalTheta1RRHHByInvRRAndZ_TAN,pTmpVarList,pTmpFFuncObjPrtList)
    OutTheta1RR(1:3)=pTmpVarList(1:3)
    deallocate(pTmpVarList)
    deallocate(pTmpFFuncObjPrtList)
    return
    end subroutine CalTheta1AndRRHHByFaceToothCorrect_TAN
    !数控代码生成
    !根据理论渐开线和面齿轮的啮合点求thetaG2
    !标准啮合RH方程FaceGearREqu
    real function FaceGearREqu(theta1,InTVar,InFaceGearObj) result(ans)
    implicit none
    real, intent(in) :: theta1, InTVar
    type(FaceGear_TAN), intent(in) :: InFaceGearObj
    real :: rb, i21, beta
    real :: cos_diff, sin_diff, cos_i21theta, sin_i21theta, cos_beta
    real :: sec_diff, tan_diff
    real :: term1, term2, term3, term4, term5
    real:: xCoor,yCoor
    ! 获取所需参数
    rb = InFaceGearObj%InvGearPtr%rb
    i21 = InFaceGearObj%i21
    beta = InFaceGearObj%beta
    ! 计算常用三角函数值
    cos_diff = cos(InTVar - theta1)
    sin_diff = sin(InTVar - theta1)
    cos_i21theta = cos(i21 * theta1)
    sin_i21theta = sin(i21 * theta1)
    cos_beta = cos(beta)
    sec_diff = 1.0 / cos_diff
    tan_diff = tan(InTVar - theta1)
    ! 计算X坐标分量
    term1 = -InTVar * cos_diff + sin_diff
    term2 = sec_diff + i21 * cos_beta * sin_diff * (InTVar - tan_diff)
    xCoor = rb * (term1 * sin_i21theta - (cos_i21theta * term2) / i21)
    ! 计算Y坐标分量  
    term3 = (rb * sec_diff * sin_i21theta) / i21
    term4 = InTVar - tan_diff
    term5 = -cos_i21theta + cos_beta * sin_i21theta * tan_diff
    yCoor = term3 + rb * cos_diff * term4 * term5
    ! 计算最终结果    
    ans = sqrt(xCoor**2+yCoor**2)
    return
    end function FaceGearREqu
    !标准啮合RH方程FaceGearHEqu
    real function FaceGearHEqu(theta1, InTVar, InFaceGearObj) result(ans)
    implicit none
    real, intent(in) :: theta1, InTVar
    type(FaceGear_TAN), intent(in) :: InFaceGearObj
    real :: rb, i21, beta
    real :: cos_diff, sin_diff, cos_beta, sin_beta
    real :: sec_diff, cot_beta
    real :: term1, term2
    ! 获取所需参数
    rb = InFaceGearObj%InvGearPtr%rb
    i21 = InFaceGearObj%i21
    beta = InFaceGearObj%beta
    ! 计算常用三角函数值
    cos_diff = cos(InTVar - theta1)
    sin_diff = sin(InTVar - theta1)
    cos_beta = cos(beta)
    sin_beta = sin(beta)
    sec_diff = 1.0 / cos_diff
    cot_beta = cos_beta / sin_beta
    ! 计算Z坐标分量
    term1 = (rb * (-1 + i21 * cos_beta) * cot_beta * sec_diff) / i21
    term2 = rb * sin_beta * (cos_diff + InTVar * sin_diff)
    ans = term1 + term2
    return
    end function FaceGearHEqu
    !求解FGetTheoryThetaG2RangeByTAndR的辅助函数
    real function AuxiliaryFGetTheoryThetaG2RangeByTAndR_TAN(InVarList, InFFuncObjPrtList) result(ans)
    implicit none
    real :: InVarList(:)!对应theta1和RR
    type(c_ptr),optional:: InFFuncObjPrtList(:)
    real,pointer::tmpR,tmpH
    type(FaceGear_TAN),pointer::tmpFaceGearObj
    real::Equ1,Equ2
    call c_f_pointer(InFFuncObjPrtList(1), tmpR)
    call c_f_pointer(InFFuncObjPrtList(2), tmpH)
    call c_f_pointer(InFFuncObjPrtList(3), tmpFaceGearObj)
    Equ1=FaceGearREqu(InVarList(1),InVarList(2),tmpFaceGearObj )-tmpR
    Equ2=FaceGearHEqu(InVarList(1),InVarList(2),tmpFaceGearObj )-tmpH
    ans=Equ1*Equ1+Equ2*Equ2
    return
    end function AuxiliaryFGetTheoryThetaG2RangeByTAndR_TAN
    !求解FGetTheoryThetaG2RangeByTAndR的辅助函数2
    real function AuxiliaryFGetTheoryThetaG2RangeByTAndR2_TAN(InVarList, InFFuncObjPrtList) result(ans)
    implicit none
    real :: InVarList(:)!对应theta1
    type(c_ptr),optional:: InFFuncObjPrtList(:)
    real,pointer::tmpR,TmpT
    type(FaceGear_TAN),pointer::tmpFaceGearObj
    real::Equ1,Equ2
    call c_f_pointer(InFFuncObjPrtList(1), tmpR)
    call c_f_pointer(InFFuncObjPrtList(2), TmpT)
    call c_f_pointer(InFFuncObjPrtList(3), tmpFaceGearObj)
    Equ1=FaceGearREqu(InVarList(1),TmpT,tmpFaceGearObj )-tmpR
    ans=Equ1*Equ1
    return
    end function AuxiliaryFGetTheoryThetaG2RangeByTAndR2_TAN
    
    !FGetTheoryThetaG2RangeByTAndR
    subroutine GetTheoryThetaG2RangeByTAndR_TAN(InFaceGearObj,OutThetaG2Range)
    use TAN_NumericOptimization
    implicit none
    type(FaceGear_TAN),target::InFaceGearObj
    real::OutThetaG2Range(2)    
    type(c_ptr),allocatable,target:: pTmpFFuncObjPrtList(:)
    real,allocatable::pTmpVarList(:)
    real::tmpvar
    allocate(pTmpVarList(2))
    allocate(pTmpFFuncObjPrtList(3))
    pTmpFFuncObjPrtList(1)=c_loc(InFaceGearObj%FaceGearRect(1,2))!最大半径
    pTmpFFuncObjPrtList(2)=c_loc(InFaceGearObj%FaceGearRect(2,2))!最大高度
    pTmpFFuncObjPrtList(3)=c_loc(InFaceGearObj)
    pTmpVarList(1)=sign(0.1,InFaceGearObj%InvGearPtr%tInDa1)
    pTmpVarList(2)=InFaceGearObj%InvGearPtr%tInDa1
    tmpvar=FindMinValueWithoutConstrain_Tan(AuxiliaryFGetTheoryThetaG2RangeByTAndR_TAN,pTmpVarList(1:2),pTmpFFuncObjPrtList)
    pTmpVarList(1)=pTmpVarList(1)-InFaceGearObj%InvGearPtr%InitialAngle
    pTmpVarList(2)=sign(0.1,InFaceGearObj%InvGearPtr%tInDa1)    
    pTmpFFuncObjPrtList(1)=c_loc(InFaceGearObj%FaceGearRect(1,1))
    pTmpFFuncObjPrtList(2)=c_loc(InFaceGearObj%InvGearPtr%tInDa1)
    tmpvar=FindMinValueWithoutConstrain_Tan(AuxiliaryFGetTheoryThetaG2RangeByTAndR2_TAN,pTmpVarList(2:2),pTmpFFuncObjPrtList)
    pTmpVarList(2)=pTmpVarList(2)-InFaceGearObj%InvGearPtr%InitialAngle
    OutThetaG2Range(1)=minval(pTmpVarList)
    OutThetaG2Range(2)=maxval(pTmpVarList)
    deallocate(pTmpVarList)
    deallocate(pTmpFFuncObjPrtList)    
    return
    end subroutine GetTheoryThetaG2RangeByTAndR_TAN

    !计算文本4，根据机床反调量进一步求渐开线齿轮偏差
    !对应MeshEquFaceToothCorrect[theta1, RR, HH]
    !啮合方程
    !real function MesheEquFaceToothCorrect(theta1,InRR,InHH,InDevSurfObj, InMachineDevObj, InFaceGearObj ) result(ans)    
    !implicit none
    !real::theta1,InRR,InHH
    !type(CubicSurf_TAN)::InDevSurfObj
    !type(FaceMachineDev_TAN):: InMachineDevObj
    !type(FaceGear_Tan):: InFaceGearObj
    !real,allocatable::Vec(:),NVec(:)
    !
    !! 从对象中提取变量
    !real :: i21,ThetaCX, CUX, CUY, CUZ, betaCorrect
    !real :: beta, FaceGearRMean
    !real :: bs, cos_bs, sin_bs, cos_tcx, sin_tcx, cos_i21t1, sin_i21t1
    !real :: term1, term2, term3, term4, term5, term6, term7, term8, term9, term10, term11
    !!申请内存空间存放点向量和法向量
    !allocate(Vec(3),NVec(3))
    !! 从 FaceMachineDev_TAN 对象提取变量
    !i21 = InFaceGearObj%i21
    !ThetaCX = InMachineDevObj%ThetaCX
    !CUX = InMachineDevObj%CUX
    !CUY = InMachineDevObj%CUY
    !CUZ = InMachineDevObj%CUZ
    !betaCorrect = InMachineDevObj%betaCorrect    
    !! 从 FaceGear_Tan 对象提取变量
    !beta = InFaceGearObj%beta
    !FaceGearRMean = InFaceGearObj%RMean
    !
    !! 预先计算三角函数
    !bs = beta + betaCorrect
    !cos_bs = cos(bs); sin_bs = sin(bs)
    !cos_tcx = cos(ThetaCX); sin_tcx = sin(ThetaCX)
    !cos_i21t1 = cos(i21*theta1); sin_i21t1 = sin(i21*theta1)
    !
    !! 计算各项
    !term1 = i21 * (NVec(2)*Vec(1) - NVec(1)*Vec(2))
    !term2 = cos_tcx * CUY * NVec(3) * sin_bs
    !term3 = cos_tcx * cos_i21t1 * (CUX*NVec(2) + (-NVec(3)*Vec(2) + NVec(2)*Vec(3)) * sin_bs
    !term4 = cos_tcx * sin_i21t1 * (CUX*NVec(1) + (-NVec(3)*Vec(1) + NVec(1)*Vec(3)) * sin_bs
    !term5 = sin_tcx * (CUZ + FaceGearRMean) * NVec(3) * sin_bs
    !term6 = sin_tcx * cos_i21t1 * (-NVec(3)*Vec(1) + NVec(1)*Vec(3) + CUX*NVec(1)*sin_bs)
    !term7 = sin_tcx * sin_i21t1 * (NVec(3)*Vec(2) - NVec(2)*Vec(3) - CUX*NVec(2)*sin_bs)
    !term8 = cos_bs * (-cos_tcx*NVec(2)*Vec(1) + cos_tcx*NVec(1)*Vec(2))
    !term9 = cos_bs * CUX*NVec(3)*sin_tcx
    !term10 = cos_bs * (-cos_i21t1*NVec(1)*(CUY*cos_tcx + (CUZ+FaceGearRMean)*sin_tcx))
    !term11 = cos_bs * (NVec(2)*sin_i21t1*(CUY*cos_tcx + (CUZ+FaceGearRMean)*sin_tcx))
    !
    !! 组合结果
    !ans = term1 + term2 + term3 + term4 + term5 + term6 + term7 + term8 + term9 + term10 + term11
    !!释放内存
    !deallocate(Vec,NVec)
    !return
    !end function MesheEquFaceToothCorrect
    !real function MesheEquFaceToothCorrect(theta1,InRR,InHH,InDevSurfObj, InMachineDevObj, InFaceGearObj ) result(expr)    
    !implicit none
    !real::theta1,InRR,InHH
    !type(CubicSurf_TAN)::InDevSurfObj
    !type(FaceMachineDev_TAN):: InMachineDevObj
    !type(FaceGear_Tan):: InFaceGearObj
    !real,allocatable::Vec(:),NVec(:)
    !real :: ThetaCX, CUX, CUY, CUZ, betaCorrect
    !real :: i21, beta, FaceGearRMean
    !real :: cos_i21_theta1, sin_i21_theta1
    !real :: t_beta_bc, s_beta_bc, c_beta_bc
    !real :: s_thetaCX, c_thetaCX
    !real :: common_CUY_CUZ_thetaCX
    !real :: CUX_N1, CUX_N2, CUX_N3
    !real :: CUX_sbeta_N1, CUX_sbeta_N2
    !real :: cross12, cross13, cross23
    !!申请内存空间存放点向量和法向量
    !allocate(Vec(3),NVec(3))
    !!计算法向量和点向量
    !call InDevSurfObj%CalPoint(InRR,InHH,Vec)
    !call InDevSurfObj%CalNormal(InRR,InHH,NVec)
    !ThetaCX      = InMachineDevObj%ThetaCX
    !CUX          = InMachineDevObj%CUX
    !CUY          = InMachineDevObj%CUY
    !CUZ          = InMachineDevObj%CUZ
    !betaCorrect  = InMachineDevObj%betaCorrect
    !i21          = InFaceGearObj%i21    ! 已确认为实数
    !beta         = InFaceGearObj%beta
    !FaceGearRMean= InFaceGearObj%RMean
    !cos_i21_theta1 = cos(i21 * theta1)
    !sin_i21_theta1 = sin(i21 * theta1)
    !t_beta_bc = beta + betaCorrect
    !s_beta_bc = sin(t_beta_bc)
    !c_beta_bc = cos(t_beta_bc)
    !s_thetaCX = sin(ThetaCX)
    !c_thetaCX = cos(ThetaCX)
    !common_CUY_CUZ_thetaCX = CUY * c_thetaCX + (CUZ + FaceGearRMean) * s_thetaCX
    !CUX_N1 = CUX * NVec(1)
    !CUX_N2 = CUX * NVec(2)
    !CUX_N3 = CUX * NVec(3)
    !CUX_sbeta_N1 = CUX_N1 * s_beta_bc
    !CUX_sbeta_N2 = CUX_N2 * s_beta_bc
    !cross12 = -NVec(3) * Vec(2) + NVec(2) * Vec(3)
    !cross13 = -NVec(3) * Vec(1) + NVec(1) * Vec(3)
    !cross23 =  NVec(3) * Vec(2) - NVec(2) * Vec(3)
    !expr = i21 * ( NVec(2) * Vec(1) - NVec(1) * Vec(2) ) + c_thetaCX * ( CUY * NVec(3) * s_beta_bc + cos_i21_theta1 * ( CUX_N2 + cross12 * s_beta_bc ) +  ( CUX_N1 + cross13 * s_beta_bc ) * sin_i21_theta1 ) +  s_thetaCX * ( ( CUZ + FaceGearRMean ) * NVec(3) * s_beta_bc +  cos_i21_theta1 * ( cross13 + CUX_sbeta_N1 ) + ( cross23 - CUX_sbeta_N2 ) * sin_i21_theta1 ) +  c_beta_bc * ( - c_thetaCX * NVec(2) * Vec(1) + c_thetaCX * NVec(1) * Vec(2) + CUX_N3 * s_thetaCX - cos_i21_theta1 * NVec(1) * common_CUY_CUZ_thetaCX + NVec(2) * sin_i21_theta1 * common_CUY_CUZ_thetaCX )
    !deallocate(Vec,NVec)
    !return
    !end function MesheEquFaceToothCorrect



  
end module TAN_FaceGear