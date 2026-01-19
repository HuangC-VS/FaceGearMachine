module TAN_FaceGear
    use TAN_CubicSurf
    use TAN_BasicCoef
    use TAN_FaceCutPara
    use TAN_InvGear
    use TAN_CubicSpline
    use TAN_NumericDiff
    use, intrinsic :: iso_c_binding
    implicit none
    !机床偏差量
    type::FaceMachineDev_TAN
        real::ThetaCX=0d0,CUX=0d0,CUY=0d0,CUZ=0d0,betaCorrect=0d0
    end type FaceMachineDev_TAN
    
    type::FaceGear_Tan
        type(CubicSurf_Tan)::Surf
        real,pointer::Theta1Table(:,:) => null(),TTable(:,:) => null()
        integer::SingularNotation=0
        integer::CreatMethod=0
        ! Properties moved from FaceGear_Tan with name changes
        real::Z2=86                 ! z2 -> ZZ
        real::i21=0
        real::RMin=162, RMax=182, RMean,HMin,HMax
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
        real::ThetaGForFaceAddAngle=0.0!为了达到齿厚给的转角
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
        type(CubicSurf_Tan)::ModifySurf  !修形齿面
        type(Spline_Tan)::RootLineByR  !基于R的根切样条曲线
        type(Spline_Tan)::RootLineRHByH  !基于H的根切RH曲线
        !过渡区
        integer::TransitionLineCount=20
        type(Spline_Tan)::TransitionLineByR  !基于R的过渡曲线
        type(Spline_Tan)::TransitionRHLineByR  !基于R的过渡曲线,1维曲线，输出为H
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
    this%HMin=-(InInv%da1/2.0)
    this%HMax=-(InInv%df1/2.0)
    this%FaceGearRect(1,1) = this%RMin        ! FaceGearRMin
    this%FaceGearRect(1,2) = this%RMax        ! FaceGearRMax  
    this%FaceGearRect(2,1) = this%HMin ! -(da1/2)
    this%FaceGearRect(2,2) = this%HMax ! -(df1/2)
    this%ThetaGForFaceAddAngle=InInv%ThetaG2AddAngle*this%i21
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
    !坐标变换矩阵 m12
    subroutine FaceGear_M12_Matrix(theta1, beta, i21, matrix)
        implicit none
        real,intent(in) :: beta, theta1, i21
        real,intent(out) :: matrix(4,4)    
        real:: sin_beta, cos_beta, sin_theta1, cos_theta1
        real:: sin_i21t, cos_i21t
        real:: t1, t2, t3, t4    
        ! 计算基本三角函数
        sin_beta = sin(beta)
        cos_beta = cos(beta)
        sin_theta1 = sin(theta1)
        cos_theta1 = cos(theta1)
        sin_i21t = sin(i21 * theta1)
        cos_i21t = cos(i21 * theta1)    
        ! 预先计算常用组合
        t1 = cos_beta * cos_theta1
        t2 = t1 * cos_i21t
        t3 = sin_theta1 * sin_i21t
        t4 = cos_i21t * sin_theta1    
        ! 第1行
        matrix(1,1) = t2 + t3
        matrix(1,2) = t4 - t1 * sin_i21t
        matrix(1,3) = -cos_theta1 * sin_beta
        matrix(1,4) = 0.0d0    
        ! 第2行
        matrix(2,1) = -cos_beta * t4 + cos_theta1 * sin_i21t
        matrix(2,2) = cos_theta1 * cos_i21t + cos_beta * sin_theta1 * sin_i21t
        matrix(2,3) = sin_beta * sin_theta1
        matrix(2,4) = 0.0d0    
        ! 第3行
        matrix(3,1) = cos_i21t * sin_beta
        matrix(3,2) = -sin_beta * sin_i21t
        matrix(3,3) = cos_beta
        matrix(3,4) = 0.0d0    
        ! 第4行
        matrix(4,1) = 0.0d0
        matrix(4,2) = 0.0d0
        matrix(4,3) = 0.0d0
        matrix(4,4) = 1.0d0
        return
    end subroutine FaceGear_M12_Matrix
    !坐标变换矩阵 m02
    subroutine FaceGear_M02_Matrix(theta1, beta, i21, T)
        implicit none
        real, intent(in) :: beta, theta1, i21
        real, intent(out) :: T(4,4)
    
        real :: sin_beta, cos_beta, sin_i21t, cos_i21t
        real :: a, b, c
    
        ! 计算三角函数
        sin_beta = sin(beta)
        cos_beta = cos(beta)
        sin_i21t = sin(i21 * theta1)
        cos_i21t = cos(i21 * theta1)
    
        ! 预先计算常用组合
        a = cos_beta * cos_i21t       ! Cos[beta] Cos[i21 theta1]
        b = cos_beta * sin_i21t       ! Cos[beta] Sin[i21 theta1]
        c = sin_beta * sin_i21t       ! Sin[beta] Sin[i21 theta1]
    
        ! 第1行
        T(1,1) = a
        T(1,2) = -b
        T(1,3) = -sin_beta
        T(1,4) = 0.0d0
    
        ! 第2行
        T(2,1) = sin_i21t
        T(2,2) = cos_i21t
        T(2,3) = 0.0d0
        T(2,4) = 0.0d0
    
        ! 第3行
        T(3,1) = cos_i21t * sin_beta
        T(3,2) = -c
        T(3,3) = cos_beta
        T(3,4) = 0.0d0
    
        ! 第4行
        T(4,1) = 0.0d0
        T(4,2) = 0.0d0
        T(4,3) = 0.0d0
        T(4,4) = 1.0d0
    return
    end subroutine FaceGear_M02_Matrix
    
    subroutine FaceGear_M21_Matrix(theta1, beta, i21, matrix)
    implicit none
    real, intent(in) :: beta, theta1
    real, intent(in) :: i21
    real, intent(out) :: matrix(4,4)    
    real :: ct1, st1, cb, sb, ci21t1, si21t1
    real :: i21t1    
        ! 计算常用三角函数值
        ct1 = cos(theta1)
        st1 = sin(theta1)
        cb = cos(beta)
        sb = sin(beta)
        i21t1 = real(i21, 8) * theta1
        ci21t1 = cos(i21t1)
        si21t1 = sin(i21t1)    
        ! 填充矩阵元素
        ! 第一行
        matrix(1,1) = cb * ct1 * ci21t1 + st1 * si21t1
        matrix(1,2) = -cb * ci21t1 * st1 + ct1 * si21t1
        matrix(1,3) = ci21t1 * sb
        matrix(1,4) = 0.0d0    
        ! 第二行
        matrix(2,1) = ci21t1 * st1 - cb * ct1 * si21t1
        matrix(2,2) = ct1 * ci21t1 + cb * st1 * si21t1
        matrix(2,3) = -sb * si21t1
        matrix(2,4) = 0.0d0    
        ! 第三行
        matrix(3,1) = -ct1 * sb
        matrix(3,2) = sb * st1
        matrix(3,3) = cb
        matrix(3,4) = 0.0d0    
        ! 第四行
        matrix(4,1) = 0.0d0
        matrix(4,2) = 0.0d0
        matrix(4,3) = 0.0d0
        matrix(4,4) = 1.0d0
        return        
    end subroutine FaceGear_M21_Matrix
    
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
    !FSolveTheta1AndtByRH,标准齿轮
    subroutine FSolveTheta1AndtByRH(this,InRR,InHH,OutTheta1,OutT)
    implicit none
    type(FaceGear_Tan)::this
    real::InRR,InHH,OutTheta1,OutT
    real::TmpFyd
    TmpFyd=GetFydByRH_Tan(InRR,InHH, this%InvGearPtr%rb, this%beta, this%InvGearPtr%Z1/this%Z2,this%SideNotation)
    call CalTAndTheta1Aboutfyd_Tan(TmpFyd, InHH,this%InvGearPtr%rb, this%beta, this%i21, OutT,OutTheta1)
    return
    end subroutine
    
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
        !TmpFyd=GetNonSingularRMin_Tan(pTmpRList(1),pTmpHList(1), InInvObj%rb, IOFaceObj%beta, InInvObj%Z1/IOFaceObj%Z2,IOFaceObj%SideNotation)
        !TmpFyd=GetFydByRH_Tan(pTmpRList(1),pTmpHList(1), InInvObj%rb, IOFaceObj%beta, InInvObj%Z1/IOFaceObj%Z2,IOFaceObj%SideNotation,tmpSingularNotation)
        do i=1,InRCount
            do j=1,InHCount
                !TmpFyd=GetFydByRH_Tan(pTmpRList(i),pTmpHList(j), InInvObj%rb, IOFaceObj%beta, InInvObj%Z1/IOFaceObj%Z2,IOFaceObj%SideNotation)
                !call CalTAndTheta1Aboutfyd_Tan(TmpFyd, pTmpHList(j), InInvObj%rb, IOFaceObj%beta, tmpI21, IOFaceObj%TTable(i,j),IOFaceObj%Theta1Table(i,j))
                call FSolveTheta1AndtByRH(IOFaceObj,pTmpRList(i),pTmpHList(j),IOFaceObj%Theta1Table(i,j),IOFaceObj%TTable(i,j))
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
    !FGetFaceSurftheta1ByRH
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
    
    !第四部分,基于渐开线插值方程求齿面方程
    !基本坐标变换方程FaceGearSurfForInterp
    subroutine FaceGearSurfForInterp(InTheta1, Inh, beta, i21, x, y, vector_result,InOptIsOut4DCoor)
        implicit none
        real, intent(in) :: x, y, Inh, beta, InTheta1, i21
        real, intent(out) :: vector_result(:)
        integer,optional::InOptIsOut4DCoor!是否输出齐次坐标
    
        real :: sin_beta, cos_beta, sin_InTheta1, cos_InTheta1
        real :: sin_i21_InTheta1, cos_i21_InTheta1
        real :: A, B, C, D, E, F, G, H
    
        ! 计算基本三角函数
        sin_beta = sin(beta)
        cos_beta = cos(beta)
        sin_InTheta1 = sin(InTheta1)
        cos_InTheta1 = cos(InTheta1)
        sin_i21_InTheta1 = sin(i21 * InTheta1)
        cos_i21_InTheta1 = cos(i21 * InTheta1)
    
        ! 计算常用子表达式
        ! A = Inh * Sin[beta]
        A = Inh * sin_beta
    
        ! B = Cos[beta] * (x * Cos[InTheta1] - y * Sin[InTheta1])
        B = cos_beta * (x * cos_InTheta1 - y * sin_InTheta1)
    
        ! C = y * Cos[InTheta1] + x * Sin[InTheta1]
        C = y * cos_InTheta1 + x * sin_InTheta1
    
        ! D = Inh * Sin[beta] + Cos[beta] * (x * Cos[InTheta1] - y * Sin[InTheta1])
        D = A + B
    
        ! 计算向量分量1:
        ! Cos[i21 InTheta1] * (Inh Sin[beta]+Cos[beta] (x Cos[InTheta1]-y Sin[InTheta1])) + 
        ! (y Cos[InTheta1]+x Sin[InTheta1]) * Sin[i21 InTheta1]
        vector_result(1) = cos_i21_InTheta1 * D + C * sin_i21_InTheta1
    
        ! 计算向量分量2:
        ! Cos[i21 InTheta1] * (y Cos[InTheta1]+x Sin[InTheta1]) - 
        ! (Inh Sin[beta]+Cos[beta] (x Cos[InTheta1]-y Sin[InTheta1])) * Sin[i21 InTheta1]
        vector_result(2) = cos_i21_InTheta1 * C - D * sin_i21_InTheta1    
        ! 计算向量分量3:
        ! Inh Cos[beta] + Sin[beta] * (-x Cos[InTheta1] + y Sin[InTheta1])
        E = Inh * cos_beta
        F = sin_beta * (-x * cos_InTheta1 + y * sin_InTheta1)
        vector_result(3) = E + F
    
        if(present(InOptIsOut4DCoor)) then
            vector_result(4) = 1.0d0
        end if
        return
    end subroutine FaceGearSurfForInterp

    !修形面齿轮的显示方程ExplicitFaceGearSurfForInterpBase，ExplicitFaceGearSurfForInterp
    subroutine ExplicitFaceGearSurfForInterp(this,theta1,InvT, result_vec,InOptIsOut4DCoor)
        implicit none
        type(FaceGear_TAN)::this
        real::theta1, InvT    
        real:: x, y, i21, beta, nx, ny
        real, intent(out) :: result_vec(:)        
        integer,optional::InOptIsOut4DCoor!是否输出齐次坐标，默认否
        real :: cos_t1, sin_t1, cos_i21t1, sin_i21t1, cos_b, sin_b, cot_b
        real :: termA, termB, termC, termD, denom, common_numerator
        real :: comp1_num, comp2_num, comp3_num         
        real,allocatable::ptmpVec(:)
        allocate(ptmpVec(2))
        call CalInvInterpCurvePointInS1_Tan(this%InvGearPtr,InvT,ptmpVec)
        x=ptmpVec(1)
        y=ptmpVec(2)
        call CalInvInterpSurfNormalInS1_Tan(this%InvGearPtr,InvT,ptmpVec)
        nx=ptmpVec(1)
        ny=ptmpVec(2)
        beta=this%beta
        i21=this%i21   
        ! 1. 预计算基本三角函数
        cos_t1 = cos(theta1)
        sin_t1 = sin(theta1)
        cos_i21t1 = cos(i21 * theta1)
        sin_i21t1 = sin(i21 * theta1)
        cos_b = cos(beta)
        sin_b = sin(beta)
        cot_b = cos_b / sin_b  ! Cot[beta] = Cos[beta]/Sin[beta]        
        ! 2. 计算常用表达式
        termA = y * cos_t1 + x * sin_t1           ! y*Cos[theta1] + x*Sin[theta1]
        termB = nx * cos_t1 - ny * sin_t1         ! nx*Cos[theta1] - ny*Sin[theta1]
        termC = ny * cos_t1 + nx * sin_t1         ! ny*Cos[theta1] + nx*Sin[theta1] (分母的一部分)
        termD = ny * x - nx * y                   ! ny*x - nx*y        
        ! 3. 计算公共分母
        denom = i21 * termC  ! i21*(ny*Cos[theta1] + nx*Sin[theta1])        
        ! 4. 计算公共分子部分（三个分量都用到）
        common_numerator = termD + i21 * cos_b * termB * termA        
        ! 5. 计算各个分量        
        ! 分量1: (Cos[i21 theta1] * common_numerator)/denom + termA * Sin[i21 theta1]
        comp1_num = (cos_i21t1 * common_numerator) / denom
        result_vec(1) = comp1_num + termA * sin_i21t1
        
        ! 分量2: Cos[i21 theta1] * termA - (Sin[i21 theta1] * common_numerator)/denom
        comp2_num = (sin_i21t1 * common_numerator) / denom
        result_vec(2) = cos_i21t1 * termA - comp2_num
        
        ! 分量3: -x*Cos[theta1]*Sin[beta] + y*Sin[beta]*Sin[theta1] - (termD*(-1+i21*Cos[beta])*Cot[beta])/denom
        comp3_num = (termD * (-1.0d0 + i21 * cos_b) * cot_b) / denom
        result_vec(3) = -x * cos_t1 * sin_b + y * sin_b * sin_t1 - comp3_num        
        ! 分量4: 固定为1
        if (present(InOptIsOut4DCoor)) then
            result_vec(4) = 1.0d0
        end if        
        deallocate(ptmpVec)
    end subroutine ExplicitFaceGearSurfForInterp
    !整合FaceGearREquForInterpBase和FaceGearREquForInterp,已验证
    real function FaceGearREquForInterp(this,theta1,InvT) result(res)
    implicit none
        type(FaceGear_TAN)::this
        real::theta1,InvT
        real :: x, y, i21, beta, nx, ny
        real :: cos_i21t1, sin_i21t1, cos_t1, sin_t1, cos_b
        real :: term1, term2, term3, denom, A, B   
        real,allocatable::ptmpVec(:)
        allocate(ptmpVec(2))
        !call this%InvGearPtr%Curve%CalPoint(InvT,ptmpVec)
        !x=ptmpVec(1)
        !y=ptmpVec(2)
        !call this%InvGearPtr%Curve%CalNormal2D(InvT,ptmpVec)
        !nx=ptmpVec(1)
        !ny=ptmpVec(2)
        call CalInvInterpCurvePointInS1_Tan(this%InvGearPtr,InvT,ptmpVec)
        x=ptmpVec(1)
        y=ptmpVec(2)
        call CalInvInterpSurfNormalInS1_Tan(this%InvGearPtr,InvT,ptmpVec)
        nx=ptmpVec(1)
        ny=ptmpVec(2)
        beta=this%beta
        i21=this%i21   
        ! 预计算所有三角函数     
        ! 1. 预计算三角函数
        cos_i21t1 = cos(i21 * theta1)
        sin_i21t1 = sin(i21 * theta1)
        cos_t1 = cos(theta1)
        sin_t1 = sin(theta1)
        cos_b = cos(beta)        
        ! 2. 计算常用表达式
        term1 = ny * x - nx * y                    ! ny*x - nx*y
        term2 = nx * cos_t1 - ny * sin_t1          ! nx*Cos[theta1] - ny*Sin[theta1]
        term3 = y * cos_t1 + x * sin_t1            ! y*Cos[theta1] + x*Sin[theta1]
        denom = i21 * (ny * cos_t1 + nx * sin_t1)   ! i21*(ny*Cos[theta1] + nx*Sin[theta1])        
        ! 3. 计算A部分（平方根内的第一个平方项）
        A = (cos_i21t1 * (term1 + i21 * cos_b * term2 * term3)) / denom + term3 * sin_i21t1        
        ! 4. 计算B部分（平方根内的第二个平方项）
        B = cos_i21t1 * term3 - (sin_i21t1 * (term1 + i21 * cos_b * term2 * term3)) / denom        
        ! 5. 计算最终结果：sqrt(A^2 + B^2)
        res = sqrt(A**2 + B**2)        
        deallocate(ptmpVec)
        return
    end function FaceGearREquForInterp    
    !FaceGearHEquForInterpBase和FaceGearHEquForInterp,已验证
    function FaceGearHEquForInterp(this,theta1,InvT) result(res)
    implicit none
    type(FaceGear_TAN)::this
    real::theta1,InvT
        real :: x, y, beta, nx, ny, i21
        real :: res        
        real :: cos_t1, sin_t1, cos_b, sin_b
        real :: term1, term2, term3, nyx_nxy, denom, temp        
        real,allocatable::ptmpVec(:)
        allocate(ptmpVec(2))
        call CalInvInterpCurvePointInS1_Tan(this%InvGearPtr,InvT,ptmpVec)
        x=ptmpVec(1)
        y=ptmpVec(2)
        call CalInvInterpSurfNormalInS1_Tan(this%InvGearPtr,InvT,ptmpVec)
        nx=ptmpVec(1)
        ny=ptmpVec(2)
        !call this%InvGearPtr%GetInvoluteXYAndNormalByT(InvT, x, y, nx, ny)
        beta=this%beta
        i21=this%i21   
        ! 预计算三角函数
        cos_t1 = cos(theta1)
        sin_t1 = sin(theta1)
        cos_b = cos(beta)
        sin_b = sin(beta)        
        ! 计算前两项
        term1 = -x * cos_t1 * sin_b
        term2 = y * sin_b * sin_t1        
        ! 公共表达式
        nyx_nxy = ny * x - nx * y        
        ! 计算分母
        denom = i21 * (ny * cos_t1 + nx * sin_t1)        
        temp = nyx_nxy * (-1.0d0 + i21 * cos_b) * cos_b
        term3 = temp / (denom * sin_b)        
        res = term1 + term2 - term3
        deallocate(ptmpVec)
        return
    end function FaceGearHEquForInterp
    !求解FaceGearInvtEquByHForInterp,以H为自变量求解fyd
    real function AuxiliaryFaceGearInvtEquByHForInterp_Tan(InVar,InFuncObjPrtList) result (ans)
        implicit none
        real::InVar(:)
        type(c_ptr),optional::InFuncObjPrtList(:)  
        REAL,pointer::theta1,tmpHH
        type(FaceGear_TAN),pointer:: FaceGearObj
        call c_f_pointer(InFuncObjPrtList(1), theta1)  
        call c_f_pointer(InFuncObjPrtList(2), FaceGearObj)
        call c_f_pointer(InFuncObjPrtList(3), tmpHH)
        ans=FaceGearHEquForInterp(FaceGearObj, theta1, InVar(1))- tmpHH
        !ans=ans*ans
        return
    end function AuxiliaryFaceGearInvtEquByHForInterp_Tan
    !根据theta1和HH得到InvT
    real function FaceGearInvtEquByHForInterp(this,theta1,InHH,InInitialT,InOptionalFuncObjPrt,InOptThetaHFunction,InOptDevObj) result(ans)
    use TAN_NumericSolveEqu
        implicit none
        type(FaceGear_TAN),target::this
        real::theta1,InHH,InInitialT
        type(c_ptr),optional,target::InOptionalFuncObjPrt(:)
        type(FaceMachineDev_TAN),optional,target::InOptDevObj
        type(c_ptr),pointer::pTmpFuncObjPrtList(:)            
        !type(c_funptr),target :: func_ptr
        real,allocatable,target::pTmpVar(:)
        procedure(cScaleFunction),optional::InOptThetaHFunction
        procedure(cScaleFunction), pointer :: TmpFuncPtr
        allocate(pTmpVar(4))
        pTmpVar(1)=InInitialT
        !func_ptr=c_funloc(AuxiliaryFaceGearInvtEquByHForInterp_Tan)
        !设置函数Invt与H的求解函数
        if (present(InOptThetaHFunction)) then
            TmpFuncPtr=>InOptThetaHFunction
        else
            TmpFuncPtr=>AuxiliaryFaceGearInvtEquByHForInterp_Tan
        end if
        if(present(InOptionalFuncObjPrt)) then
            pTmpFuncObjPrtList=>InOptionalFuncObjPrt
            call FindScalarEquRootByIteration_Tan(TmpFuncPtr,pTmpVar(1:1),pTmpFuncObjPrtList)
        else
            allocate(pTmpFuncObjPrtList(6))
            pTmpVar(3)=theta1
            pTmpVar(4)=InHH
            pTmpFuncObjPrtList(1)=c_loc(pTmpVar(3))
            pTmpFuncObjPrtList(2)=c_loc(this)
            pTmpFuncObjPrtList(3)=c_loc(pTmpVar(4))
            if (present(InOptDevObj)) then
                pTmpFuncObjPrtList(6)=c_loc(InOptDevObj)
            end if
            !call FindScalarEquRootByIteration_Tan(AuxiliaryFaceGearInvtEquByHForInterp_Tan,pTmpVar,pTmpFuncObjPrtList)
            call FindScalarEquRootByIteration_Tan(TmpFuncPtr,pTmpVar(1:1),pTmpFuncObjPrtList)
            deallocate(pTmpFuncObjPrtList)
        end if
        ans=pTmpVar(1)
        !OutTheta1RR(1)=FindMinValueWithoutConstrain_Tan(AuxiliaryCalTheta1AndRR_TAN,pTmpVarList,pTmpFFuncObjPrtList)        
        deallocate(pTmpVar)
        return
    end function
    !根据RR和HH求theta1的辅助函数,FaceGearTheta1AndTEquByRHForInterp内部
    real function AuxiliaryFaceGearTheta1EquByRHForInterp_Tan(InVar,InFuncObjPrtList) result (ans)
        implicit none
        real::InVar(:)
        type(c_ptr),optional::InFuncObjPrtList(:)  
        REAL,pointer::theta1,tmpHH,tmpRR,tmpInvT
        type(FaceGear_TAN),pointer:: FaceGearObj
        type(c_funptr),pointer :: cfunc_ptr
        type(FaceMachineDev_TAN),pointer:: tmpDevObj
        procedure(cScaleFunction), pointer :: TmpFuncPtr
        real::TmpT
        call c_f_pointer(InFuncObjPrtList(1),cfunc_ptr)
        call c_f_procpointer(cfunc_ptr,TmpFuncPtr)
        call c_f_pointer(InFuncObjPrtList(3), InVar(1))  
        call c_f_pointer(InFuncObjPrtList(4), FaceGearObj)
        call c_f_pointer(InFuncObjPrtList(5), tmpHH)
        call c_f_pointer(InFuncObjPrtList(6), tmpRR)
        call c_f_pointer(InFuncObjPrtList(7), tmpInvT)
        !TmpT=FaceGearInvtEquByHForInterp(FaceGearObj,InVar(1),tmpHH,tmpInvT)
        !FaceGearInvtEquByHForInterp(this,theta1,InHH,InInitialT,InOptionalFuncObjPrt,InOptThetaHFunction) 
        !Tmpfunc_ptrWithDev=>AuxiliaryFaceGearInvtEquByHForInterpWithDev_Tan
        !Tmpfunc_ptrWithoutDev=>AuxiliaryFaceGearInvtEquByHForInterp_Tan
        if (associated(TmpFuncPtr, AuxiliaryFaceGearInvtEquByHForInterp_Tan)) then!如果不带误差对象
            TmpT=FaceGearInvtEquByHForInterp(FaceGearObj,InVar(1),tmpHH,tmpInvT,InFuncObjPrtList(3:7),TmpFuncPtr)
            ans=FaceGearREquForInterp(FaceGearObj,InVar(1),TmpT)-tmpRR
        else!如果带误差对象
            TmpT=FaceGearInvtEquByHForInterp(FaceGearObj,InVar(1),tmpHH,tmpInvT,InFuncObjPrtList(3:8),TmpFuncPtr)
            call c_f_pointer(InFuncObjPrtList(8), tmpDevObj)
            ans=FaceGearREquCorrect2Interp(FaceGearObj,InVar(1),TmpT,tmpDevObj)-tmpRR
        end if
        ans=ans*ans
        return
    end function AuxiliaryFaceGearTheta1EquByRHForInterp_Tan
    
    !根据RH求Theta1和T,FaceGearTheta1AndTEquByRHForInterp
    !合并FSolvetTheta1AndtForInterp和FaceGearTheta1AndTEquByRHForInterp
    subroutine FaceGearTheta1AndTEquByRHForInterp(this,InR,InH,OutTheta1,OutT,OutSingularNotation,InOptMachineDev)!如果输入了机器误差OBJ，就需要封装该对象，并调用对应的RH方法
    use TAN_NumericOptimization
    use, intrinsic :: iso_c_binding
    implicit none
        type(FaceGear_TAN),target::this
        real::InR,InH
        real::OutTheta1,OutT
        integer,optional::OutSingularNotation
        type(FaceMachineDev_TAN),optional,target::InOptMachineDev!
        real,target::tmpTheta1, tmpT,tmpVar
        procedure(cScaleFunction), pointer :: TmpHFuncPtr
        type(c_ptr),allocatable::pTmpFuncObjPrtList(:)
        type(c_funptr),target :: func_ptr
        real,allocatable,target::ptmpVar(:)!Theta1和t
        !用标准渐开线提供初值
        call FSolveTheta1AndtByRH(this,InR,InH,tmpTheta1,tmpT)
        tmpT=this%InvGearPtr%InitialAngle + this%alphan - tmpT
        tmpTheta1 = tmpTheta1 - this%InvGearPtr%InitialAngle
        !计算theta1
        allocate(pTmpFuncObjPrtList(10))
        allocate(ptmpVar(4))
        ptmpVar(1)=tmpTheta1
        ptmpVar(2)=tmpT
        ptmpVar(3)=InR
        ptmpVar(4)=InH
        if (present(InOptMachineDev)) then
            pTmpFuncObjPrtList(8)=c_loc(InOptMachineDev)
            TmpHFuncPtr=>AuxiliaryFaceGearInvtEquByHForInterpWithDev_Tan
        else
            TmpHFuncPtr=>AuxiliaryFaceGearInvtEquByHForInterp_Tan            
        end if
        func_ptr=c_funloc(TmpHFuncPtr)
        pTmpFuncObjPrtList(1)=c_loc(func_ptr)
        pTmpFuncObjPrtList(3)=c_loc(ptmpVar(1))
        pTmpFuncObjPrtList(4)=c_loc(this)
        pTmpFuncObjPrtList(5)=c_loc(ptmpVar(4))
        pTmpFuncObjPrtList(6)=c_loc(ptmpVar(3))
        pTmpFuncObjPrtList(7)=c_loc(tmpT)
        tmpVar=FindMinValueWithoutConstrain_Tan(AuxiliaryFaceGearTheta1EquByRHForInterp_Tan,ptmpVar(1:1),pTmpFuncObjPrtList) 
        OutTheta1=ptmpVar(1)
        OutT=FaceGearInvtEquByHForInterp(this,OutTheta1,InH,tmpT,pTmpFuncObjPrtList(3:),TmpHFuncPtr)
        if(present(OutSingularNotation)) then
            if(abs(tmpVar)>0.00001) then
                OutSingularNotation=1
            else
                OutSingularNotation=0
            end if
        end if        
        deallocate(ptmpVar)
        deallocate(pTmpFuncObjPrtList)
        return        
    end subroutine

    !!基于插值渐开线生成面齿轮齿面，也包含含机床误差时的求解，FGetFaceSurfPointByRHInterp，目前没有过渡曲面计算
    !OutRHListTable用于插值曲面构建的辅助表格
    subroutine GenModifyFaceRHTable(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount,InFaceObj,OutRList,OutHList,OutRHTable,InMethod)
        use TAN_BasicFunction
        use TAN_NumericAlgebra
        use TAN_InvGear
        use TAN_CubicSpline
        implicit none
        real::InRmin,InRMax,InHMin,InHMax
        integer::InRCount,InHCount
        type(FaceGear_Tan)::InFaceObj
        real,allocatable::OutRHTable(:,:,:)
        real,allocatable::OutRList(:),OutHList(:)
        integer::InMethod!0表示不含考虑过渡线和根切，1表示只在过渡线上方分配
        real::TmpHMin,TmpRmin,TmpHIncre
        integer::TmpHMinCount,TmpHlargeCount!用于过渡区点数控制保证在过渡线上有点
        real,allocatable::pTmpRList(:),pTmpHList(:)
        real,allocatable::pTmpHCrit(:)
        integer::i,j
        if(allocated(OutRHTable)) then
            deallocate(OutRHTable)
        end if
        allocate(OutRHTable(2,InRCount,InHCount))
        if(allocated(OutRList)) then
            deallocate(OutRList)
        end if
        allocate(OutRList(InRCount))
        if(allocated(OutHList)) then
            deallocate(OutHList)
        end if
        allocate(OutHList(InHCount))
        allocate(pTmpRList(InRCount))
        allocate(pTmpHList(InHCount))
        call BuildArithmeticList_Tan(InHMin,InHMax,OutHList)!H有可能由于奇异值改变
        !构造插值曲面的原始R和H列表
        call BuildArithmeticList_Tan(InRmin,InRMax,OutRList)     
        !后续根据方法输出RH表格
        if(InMethod==0) then
            call BuildArithmeticList_Tan(InRMin,InRMax,pTmpRList)
            call BuildArithmeticList_Tan(InHMin,InHMax,pTmpHList)
            do i=1,InRCount
                do j=1,InHCount
                    OutRHTable(1,i,j)=pTmpRList(i)
                    OutRHTable(2,i,j)=pTmpHList(j)
                end do
            end do
        else if(InMethod==1) then !过渡曲线强制生成点
            allocate(pTmpHCrit(1))
            do i=1,InRCount
                call CalCubicSplineInterpVector_Tan(pTmpRList(i),InFaceObj%TransitionRHLineByR,pTmpHCrit)
                TmpHIncre=(InHMax-InHMin)/(InHCount-1)
                TmpHMinCount=ceiling((pTmpHCrit(1)-InHMin)/TmpHIncre)+1
                if((TmpHMinCount<2) .or.(TmpHMinCount>(InHCount-1)) ) then
                    call BuildArithmeticList_Tan(InHMin,InHMax,pTmpHList)
                else
                    TmpHlargeCount=InHCount-TmpHMinCount+1
                    call BuildArithmeticList_Tan(InHMin,pTmpHCrit(1),pTmpHList(1:TmpHMinCount))
                    call BuildArithmeticList_Tan(pTmpHCrit(1),InHMax,pTmpHList(TmpHMinCount:))
                end if
                do j=1,InHCount
                    OutRHTable(1,i,j)=pTmpRList(i)
                    OutRHTable(2,i,j)=pTmpHList(j)
                end do
            end do
            deallocate(pTmpHCrit)
        else if(InMethod==2) then !只考虑根切，在根切范围完整分配
                !先确定R范围
                if (InHMax>InFaceObj%RootLineRHByH%OriginPointPara(InFaceObj%RootLineRHByH%PointNum)) then
                    TmpRmin=InRmin
                else
                    tmpRMin=CalCubicSplineVectorFor1D_Tan(InHMax,1,InFaceObj%RootLineRHByH)
                    if (tmpRMin<InRmin) then
                        TmpRmin=InRmin
                    end if
                end if
                call BuildArithmeticList_Tan(TmpRmin,InRMax,pTmpRList)
                do i=1,InRCount
                    if(pTmpRList(i)<InFaceObj%RootLineByR%OriginPointPara(InFaceObj%RootLineByR%PointNum)) then
                        tmpHMin=CalCubicSplineVectorFor1D_Tan(pTmpRList(i),1,InFaceObj%RootLineByR)
                    else
                        tmpHMin=InHMin
                    end if
                    call BuildArithmeticList_Tan(tmpHMin,InHMax,pTmpHList)
                    do j=1,InHCount
                        OutRHTable(1,i,j)=pTmpRList(i)
                        OutRHTable(2,i,j)=pTmpHList(j)
                    end do
                end do
        end if
        deallocate(pTmpRList)
        deallocate(pTmpHList)        
        return
    end subroutine GenModifyFaceRHTable
    !根据RH网络生成面齿轮齿面，可以包含或不含误差,可以输出曲面对象或者点表,InOptRList和InOptHList是输出样条曲面时的UV参量表
    subroutine GenModifyFaceSurfByRH_Tan(InRHTable,InFaceObj,OutOptCubicSurf,OutOptPointTable,InOptMachineDev,InOptRList,InOptHList,InOptIsExportNormal)
        use TAN_BasicFunction
        use TAN_NumericAlgebra
        use TAN_InvGear
        use TAN_CubicSpline
        implicit none
        real::InRHTable(:,:,:)
        real,optional::InOptRList(:),InOptHList(:)!可选R和H列表输入，如果没有输入，则按默认RHTable的尺寸生成
        integer::tmpRCount,tmpHCount
        type(FaceGear_Tan)::InFaceObj
        type(CubicSurf_Tan),intent(out),optional::OutOptCubicSurf
        real,allocatable,intent(out),optional::OutOptPointTable(:,:,:)
        type(FaceMachineDev_TAN),optional::InOptMachineDev!
        integer,optional::InOptIsExportNormal!是否输出法向量
        integer:: tmpSingularNotation
        real,allocatable::pTmpPoint(:,:,:),pTmpRList(:),pTmpHList(:)!,pTmpFydTable(:,:)
        real,allocatable::pTmpHCrit(:)
        real::tmpTheta1,tmpT,tmpRotAng
        integer::i,j
        !生成可用的RH表格
        !call GenModifyFaceHTable(InRmin,InRMax,tmpRCount,InHMin,InHMax,tmpHCount,InFaceObj,InOptRList,InOptHList,InRHTable,1)
        tmpRCount=size(InRHTable,2)
        tmpHCount=size(InRHTable,3)
        allocate(pTmpPoint(3,tmpRCount,tmpHCount))
        allocate(pTmpHCrit(1))
        !齿面点的生成
        !含机床误差的求解
        if(present(InOptMachineDev)) then
            !先得到误差曲面节点转动到Y轴原点的坐标
            call FaceGearTheta1AndTEquByRHForInterp(InFaceObj,InFaceObj%RMean,-InFaceObj%InvGearPtr%rm1,tmpTheta1,tmpT, InOptMachineDev=InOptMachineDev)
            call ExplicitFaceGearSurfCorrect2Interp(InFaceObj,tmpTheta1,tmpT,InOptMachineDev,pTmpPoint(:,1,1))
            tmpRotAng=FGetRotAngToYOrigin(pTmpPoint(1,1,1),pTmpPoint(2,1,1))
            !含机床误差的求解
            do i=1,tmpRCount
                do j=1,tmpHCount 
                    call FaceGearTheta1AndTEquByRHForInterp(InFaceObj,InRHTable(1,i,j),InRHTable(2,i,j),tmpTheta1,tmpT, InOptMachineDev=InOptMachineDev)
                    call ExplicitFaceGearSurfCorrect2Interp(InFaceObj,tmpTheta1,tmpT,InOptMachineDev,pTmpPoint(:,i,j))
                    !转动到节点重合
                    call RotVectorByAxisAtXY_Tan(tmpRotAng,pTmpPoint(:,i,j),pTmpPoint(:,i,j))
                    !call ExplicitFaceGearSurfForInterp(InFaceObj,tmpTheta1,tmpT, pTmpPoint(:,i,j))
                end do
            end do
        else
            !不含机床误差的求解
            do i=1,tmpRCount
                do j=1,tmpHCount
                    !call FaceGearTheta1AndTEquByRHForInterp(InFaceObj,InRHTable(1,i,j),InRHTable(2,i,j),tmpTheta1,tmpT)
                    !call ExplicitFaceGearSurfForInterp(InFaceObj,tmpTheta1,tmpT, pTmpPoint(:,i,j))                    
                    call CalCubicSplineInterpVector_Tan(InRHTable(1,i,j),InFaceObj%TransitionRHLineByR,pTmpHCrit)
                    !不在过渡区
                    if(InRHTable(2,i,j)>pTmpHCrit(1)) then       
                        !啮合齿面点
                        call FaceGearTheta1AndTEquByRHForInterp(InFaceObj,InRHTable(1,i,j),InRHTable(2,i,j),tmpTheta1,tmpT)
                        call ExplicitFaceGearSurfForInterp(InFaceObj,tmpTheta1,tmpT, pTmpPoint(:,i,j))
                    else!在过渡区
                        call FaceGearTransitionSurfForRH(InFaceObj,InRHTable(1,i,j), InRHTable(2,i,j),pTmpPoint(:,i,j))
                    end if                    
                end do
            end do
        end if
        !call ExportUGSurfPoint(pTmpPoint,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\TestTransitionSurf.dat')
        !输出曲面对象或者点表
        if(present(OutOptCubicSurf)) then
            allocate(pTmpRList(tmpRCount))
            allocate(pTmpHList(tmpHCount))
            if (present(InOptRList)) then
                pTmpRList=InOptRList
            else
                call BuildArithmeticList_Tan(InRHTable(1,1,tmpHCount),InRHTable(1,tmpRCount,tmpHCount),pTmpRList)
            end if
            if(present(InOptHList)) then
                pTmpHList=InOptHList
            else
                call BuildArithmeticList_Tan(InRHTable(2,tmpRCount,1),InRHTable(2,tmpRCount,tmpHCount),pTmpHList)
            end if
            call BuildCubicSurfObject_Tan(pTmpRList,pTmpHList,pTmpPoint,OutOptCubicSurf)
            deallocate(pTmpRList)
            deallocate(pTmpHList)
        end if
        if(present(OutOptPointTable)) then
            if(allocated(OutOptPointTable)) then
                deallocate(OutOptPointTable)
            end if
            if(present(InOptIsExportNormal)) then
                allocate(OutOptPointTable(6,tmpRCount,tmpHCount))
                OutOptPointTable(1:3,:,:) = pTmpPoint(1:3,:,:)
                !计算法向量
                do i=1,tmpRCount
                    do j=1,tmpHCount
                        call InFaceObj%Surf%CalNormal(InRHTable(1,i,j),InRHTable(2,i,j),OutOptPointTable(4:6,i,j))
                    end do
                end do                    
                if(InFaceObj%SideNotation==-1) then
                    OutOptPointTable(4:6,:,:)=-OutOptPointTable(4:6,:,:)
                end if
            else
                allocate(OutOptPointTable(3,tmpRCount,tmpHCount))
                OutOptPointTable=pTmpPoint
            end if
        end if
        deallocate(pTmpHCrit)
        deallocate(pTmpPoint)
    return
    end subroutine GenModifyFaceSurfByRH_Tan
    !根据内置的RH参数生成RH网格和修形齿面
    subroutine GenModifyFaceSurfByInternalRH_Tan(InRCount,InHCount,IOFaceObj)
        use TAN_BasicFunction
        use TAN_NumericAlgebra
        use TAN_InvGear
        use TAN_CubicSpline
        implicit none
        integer::InRCount,InHCount
        type(FaceGear_Tan)::IOFaceObj
        !type(CubicSurf_Tan),intent(out),optional::OutOptCubicSurf
        !real,allocatable,intent(out),optional::OutOptPointTable(:,:,:)
        !type(FaceMachineDev_TAN),optional::InOptMachineDev!        
        real,allocatable::InOptRList(:),InOptHList(:)!可选R和H列表输入，如果没有输入，则按默认RHTable的尺寸生成
        real,allocatable::pTmpRHTable(:,:,:)
        real,allocatable::pTmpRList(:),pTmpHList(:)
        integer::tmpRCount,tmpHCount
        call FGetRootCutLine(IOFaceObj, IOFaceObj%RMin, IOFaceObj%HMin, IOFaceObj%HMax, 0.2)  !得到根切线  
        call GenModifyFaceRHTable(IOFaceObj%RMin, IOFaceObj%RMax, InRCount, IOFaceObj%HMin, IOFaceObj%HMax, InHCount, IOFaceObj,pTmpRList, pTmpHList,pTmpRHTable, 0)!得到RH列表 
        call GenModifyFaceSurfByRH_Tan(pTmpRHTable, IOFaceObj, IOFaceObj%ModifySurf)!生成修形状曲面，也可以直接输出点
        deallocate(pTmpRHTable)
        deallocate(pTmpRList)
        deallocate(pTmpHList)
        return
    end subroutine GenModifyFaceSurfByInternalRH_Tan
    
    !第五部分，求根切线，通过最优化的方法有问题
    ! 计算面齿轮根切线
    ! InRMin: 最小半径
    ! InHMin: 最小高度
    ! InHMax: 最大高度
    ! InHIncre: 高度增量
    ! InvInitialAngle: 初始渐开线角
    ! alphan: 法向压力角
    ! OutRHList: 输出的R-H点列表 (2, MaxPoints)
    ! OutTheta1TList: 输出的Theta1-T点列表 (2, MaxPoints)
    ! OutCount: 输出点的数量
    subroutine FGetRootCutLine(this, InRMin, InHMin, InHMax, InHIncre)
    use vector_array_module
    use Iqr_outlier_module
        implicit none    
        ! 输入参数
        type(FaceGear_Tan):: this
        real, intent(in) :: InRMin, InHMin, InHMax, InHIncre
        type(vector_array_real):: tmpRHTheta1TList!存储R-H和Theta1-T
        !real:: InvInitialAngle, alphan    
        real,allocatable::pTmpVector(:)
        ! 输出参数
        
        ! 局部变量
        real :: tmpRMin, tmpTheta1, tmpT, tmpH, tmpR
        integer :: tmpSingularNotation,tmpHCount
        integer :: i, MaxIter
        !InvInitialAngle=this%InvGearPtr%InitialAngle
        !alphan=this%alphan        
        ! 初始化
        tmpSingularNotation = 0
        tmpH = InHMin    
        ! 先判断最低点是否奇异
        call FaceGearTheta1AndTEquByRHForInterp(this, InRMin, InHMin, tmpTheta1, tmpT, tmpSingularNotation)    
        ! 如果奇异，开始计算根切线
        if (tmpSingularNotation == 1) then            
            this%SingularNotation=1!根切
            tmpHCount= int((InHMax - InHMin) / InHIncre) + 1
            tmpRMin=InRMin-1.0
            call GenRootCutLineListByR_Tan(this,tmpRMin, InHMin, InHMax, tmpHCount,tmpRHTheta1TList)
            !根据上面点生成插值曲线
            !先查看点数是否足够,如果不够，增加点数
            if(tmpRHTheta1TList%size < 5) then
                call GenRootCutLineListByR_Tan(this,tmpRMin, tmpRHTheta1TList%data(2,1), tmpRHTheta1TList%data(2,tmpRHTheta1TList%size), 5,tmpRHTheta1TList)
            end if
            !生成RHTheta1T插值曲线
            call BuildCubicSplineObject_Tan(tmpRHTheta1TList%data(1,:),tmpRHTheta1TList%data(2:7,:),this%RootLineByR)
            call BuildCubicSplineObject_Tan(tmpRHTheta1TList%data(2,:),tmpRHTheta1TList%data(1:1,:),this%RootLineRHByH)            
        end if                
    end subroutine FGetRootCutLine
    !基于某一R生成根切点列表
    subroutine GenRootCutLineListByR_Tan(this,InRMin, InHMin, InHMax, InHCount,OutRHTheta1TList)
    use vector_array_module
    use Iqr_outlier_module
    implicit none
        type(FaceGear_Tan):: this
        real, intent(in) :: InRMin, InHMin, InHMax
        integer, intent(in) :: InHCount        
        type(vector_array_real):: OutRHTheta1TList
        real::tmpHIncre
        integer:: i, MaxIter,tmpSingularNotation
        real:: tmpTheta1, tmpT, tmpH, tmpR
        real,allocatable::pTmpVector(:)        
            call OutRHTheta1TList%init(7,50)            
            tmpH = InHMin      
            tmpHIncre= (InHMax - InHMin)/(InHCount -1)
            allocate(pTmpVector(7))
            call FaceGearTheta1AndTEquByRHForInterp(this, InRMin, tmpH, tmpTheta1, tmpT, tmpSingularNotation)     
            ! 计算对应HMin的Rmin值
            tmpR = FaceGearREquForInterp(this, tmpTheta1, tmpT)        
            ! 存储第一个点
            !OutCount = 1
            pTmpVector(1:4)= [tmpR,tmpH,tmpTheta1,tmpT]
            call ExplicitFaceGearSurfForInterp(this,tmpTheta1,tmpT,pTmpVector(5:7))
            call OutRHTheta1TList%push_back(pTmpVector)
            ! 开始递推H不奇异的值
            i = 0
            MaxIter = InHCount + 2  ! 防止无限循环     (tmpSingularNotation == 1)     
            do while ((tmpH <= InHMax) .and. (tmpSingularNotation == 1) .and. (i < MaxIter))
                tmpH = tmpH + tmpHIncre            
                ! 求解Theta1和T
                call FaceGearTheta1AndTEquByRHForInterp(this, InRMin, tmpH, tmpTheta1, tmpT, tmpSingularNotation)            
                ! 计算对应的R值
                tmpR = FaceGearREquForInterp(this, tmpTheta1, tmpT)            
                ! 存储点
                pTmpVector(1:4)= [tmpR,tmpH,tmpTheta1,tmpT]
                call ExplicitFaceGearSurfForInterp(this,tmpTheta1,tmpT,pTmpVector(5:7))
                call OutRHTheta1TList%push_back(pTmpVector)    
                i = i + 1
            end do             
            call GenVectorAfterFilter(OutRHTheta1TList%data, 2, OutRHTheta1TList,OutRHTheta1TList%size-1)
            deallocate(pTmpVector)
        return
    end subroutine GenRootCutLineListByR_Tan

    
    !第六部分，根据插值渐开线齿面和机床误差求对应的误差敏感矩阵
    real function FhBytheta1AndtCorrect2InterpBase(theta1, x, y, nx, ny,  i21, beta, FaceGearRMean,  ThetaCX, &
                                       CUX, CUY, CUZ, betaCorrect) result(res)
        real, intent(in) :: x, y, theta1, i21, beta, betaCorrect, ThetaCX
        real, intent(in) :: CUX, CUY, CUZ, FaceGearRMean, nx, ny        
        ! 预计算所有三角函数和常用表达式
        real :: angle_beta, cos_bb, sin_bb, cos_tcx, sin_tcx
        real :: cos_t1, sin_t1, term1, term2, term3, term4, term5
        real :: numerator, denominator
        ! 1. 预计算三角函数
        angle_beta = beta + betaCorrect
        cos_bb = cos(angle_beta)
        sin_bb = sin(angle_beta)
        cos_tcx = cos(ThetaCX)
        sin_tcx = sin(ThetaCX)
        cos_t1 = cos(theta1)
        sin_t1 = sin(theta1)        
        ! 2. 计算常用表达式
        term1 = ny * x - nx * y  ! ny*x - nx*y        
        ! 3. 计算分子部分
        ! 第一部分: i21*Cos[beta+betaCorrect]*(-Cos[ThetaCX]*(term1 + CUX*ny*cos_t1 + CUX*nx*sin_t1) + CUY*(nx*cos_t1 - ny*sin_t1))
        term2 = term1 + CUX * ny * cos_t1 + CUX * nx * sin_t1
        term3 = nx * cos_t1 - ny * sin_t1
        term4 = i21 * cos_bb * (-cos_tcx * term2 + CUY * term3)        
        ! 第二部分: i21*Sin[beta+betaCorrect]*(ny*cos_t1 + nx*sin_t1)*(-(CUZ+FaceGearRMean)*cos_tcx + CUY*sin_tcx)
        term5 = ny * cos_t1 + nx * sin_t1
        numerator = term1 + term4 + i21 * sin_bb * term5 * (-(CUZ + FaceGearRMean) * cos_tcx + CUY * sin_tcx)        
        ! 4. 计算分母部分
        denominator = i21 * sin_bb * term5 + i21 * cos_bb * term3 * sin_tcx
        res = numerator / denominator
        
    end function FhBytheta1AndtCorrect2InterpBase

    !FhBytheta1AndtCorrect2InterpBase
    real function FhBytheta1AndtCorrect2Interp(this,theta1,InInvt,InMachineDevObj) result(res)
        implicit none
        type(FaceGear_TAN)::this
        real::theta1,InInvt
        type(FaceMachineDev_TAN)::InMachineDevObj
        real,allocatable :: ptmpVec(:)
        allocate(ptmpVec(4))
        call CalInvInterpCurvePointInS1_Tan(this%InvGearPtr,InInvt,ptmpVec(1:2))
        call CalInvInterpSurfNormalInS1_Tan(this%InvGearPtr,InInvt,ptmpVec(3:4))
        res=FhBytheta1AndtCorrect2InterpBase(theta1,ptmpVec(1),ptmpVec(2),ptmpVec(3),ptmpVec(4),&
            this%i21,this%beta,this%RMean,&
            InMachineDevObj%ThetaCX,InMachineDevObj%CUX,InMachineDevObj%CUY,InMachineDevObj%CUZ,InMachineDevObj%betaCorrect)
        deallocate(ptmpVec)
        return
    end function FhBytheta1AndtCorrect2Interp
    !齿轮显式齿廓方程,根据输出数组维度决定是否输出齐次坐标
    !ExplicitFaceGearSurfCorrect2InterpBase
    subroutine ExplicitFaceGearSurfCorrect2InterpBase(theta1, h, x, y, i21, beta, FaceGearRMean,  ThetaCX,  CUX, CUY, CUZ, betaCorrect, result_vec)
        implicit none
        real :: x, y, theta1, i21, beta, betaCorrect, ThetaCX
        real :: CUX, CUY, CUZ, FaceGearRMean, h
        real :: result_vec(:)
        ! 预计算所有三角函数和常用表达式
        real :: angle_beta, angle_i21
        real :: cos_bb, sin_bb, cos_i21, sin_i21, cos_t1, sin_t1, cos_tcx, sin_tcx
        real :: term1, term2, term3, term4, term5        
        ! 1. 计算角度和
        angle_beta = beta + betaCorrect
        angle_i21 = i21 * theta1        
        ! 2. 预计算三角函数
        cos_bb = cos(angle_beta)
        sin_bb = sin(angle_beta)
        cos_i21 = cos(angle_i21)
        sin_i21 = sin(angle_i21)
        cos_t1 = cos(theta1)
        sin_t1 = sin(theta1)
        cos_tcx = cos(ThetaCX)
        sin_tcx = sin(ThetaCX)        
        ! 3. 计算常用表达式
        term1 = CUX + x * cos_t1 - y * sin_t1  ! CUX + x*Cos[theta1] - y*Sin[theta1]
        term2 = y * cos_t1 * cos_tcx + x * cos_tcx * sin_t1 - h * sin_tcx  ! y*Cos[theta1]*Cos[ThetaCX] + x*Cos[ThetaCX]*Sin[theta1] - h*Sin[ThetaCX]
        term3 = CUZ + FaceGearRMean + h * cos_tcx + y * cos_t1 * sin_tcx + x * sin_t1 * sin_tcx  ! CUZ+FaceGearRMean+h*Cos[ThetaCX]+y*Cos[theta1]*Sin[ThetaCX]+x*Sin[theta1]*Sin[ThetaCX]
        term4 = CUY + term2  ! CUY + term2
        term5 = cos_bb * term1 + sin_bb * term3  ! Cos[beta+betaCorrect]*term1 + Sin[beta+betaCorrect]*term3        
        ! 4. 计算四个分量
        result_vec(1) = cos_bb * cos_i21 * term1 + sin_i21 * term4 + cos_i21 * sin_bb * term3
        result_vec(2) = cos_i21 * term4 - sin_i21 * term5
        result_vec(3) = -sin_bb * term1 + cos_bb * term3
        if (size(result_vec) > 3) then
            result_vec(4) = 1.0d0
        end if
        return
    end subroutine ExplicitFaceGearSurfCorrect2InterpBase
    !ExplicitFaceGearSurfCorrect2Interp
    subroutine ExplicitFaceGearSurfCorrect2Interp(this,theta1,InInvt,InMachineDevObj,OutVector)
        implicit none
        type(FaceGear_TAN)::this
        real::theta1,InInvt
        type(FaceMachineDev_TAN)::InMachineDevObj
        real::OutVector(:)
        real::tmpHH
        real,allocatable :: ptmpVec(:)
        allocate(ptmpVec(4))
        call CalInvInterpCurvePointInS1_Tan(this%InvGearPtr,InInvt,ptmpVec(1:2))
        call CalInvInterpSurfNormalInS1_Tan(this%InvGearPtr,InInvt,ptmpVec(3:4))
        tmpHH=FhBytheta1AndtCorrect2InterpBase(theta1,ptmpVec(1),ptmpVec(2),ptmpVec(3),ptmpVec(4),&
            this%i21,this%beta,this%RMean,&
            InMachineDevObj%ThetaCX,InMachineDevObj%CUX,InMachineDevObj%CUY,InMachineDevObj%CUZ,InMachineDevObj%betaCorrect)
        call ExplicitFaceGearSurfCorrect2InterpBase(theta1,tmpHH,ptmpVec(1),ptmpVec(2),&
            this%i21,this%beta,this%RMean,&
            InMachineDevObj%ThetaCX,InMachineDevObj%CUX,InMachineDevObj%CUY,InMachineDevObj%CUZ,InMachineDevObj%betaCorrect,&
            OutVector)
        deallocate(ptmpVec)
        return
    end subroutine ExplicitFaceGearSurfCorrect2Interp
    !RH方程,和没有误差的版本整合到同一求解函数中
    !FaceGearHEquCorrect2InterpBase,H方程
    function FaceGearHEquCorrect2InterpBase(theta1, h, x, y, beta, FaceGearRMean, ThetaCX, CUX, CUZ, betaCorrect) result(res)
        ! 只保留需要的变量，去除不需要的nx, ny, i21, CUY
        real :: theta1, x, y, beta, FaceGearRMean
        real :: ThetaCX, CUX, CUZ, betaCorrect, h
        real :: res        
        ! 使用简短变量名优化性能
        real :: ct1, st1, ctcx, stcx, cbb, sbb
        real :: t1, t2        
        ! 预计算三角函数
        ct1 = cos(theta1)
        st1 = sin(theta1)
        ctcx = cos(ThetaCX)
        stcx = sin(ThetaCX)
        cbb = cos(beta + betaCorrect)
        sbb = sin(beta + betaCorrect)        
        ! 计算表达式
        t1 = CUX + x * ct1 - y * st1
        t2 = CUZ + FaceGearRMean + h * ctcx + y * ct1 * stcx + x * st1 * stcx        
        res = -sbb * t1 + cbb * t2        
    end function FaceGearHEquCorrect2InterpBase
    !FaceGearHEquCorrect2Interp
    real function FaceGearHEquCorrect2Interp(this, theta1,InInvt,InMachineDevObj) result(ans)
        implicit none
        type(FaceGear_TAN)::this
        real::theta1,InInvt
        type(FaceMachineDev_TAN)::InMachineDevObj   
        real::tmpHH
        real,allocatable :: ptmpVec(:)
        allocate(ptmpVec(4))
        call CalInvInterpCurvePointInS1_Tan(this%InvGearPtr,InInvt,ptmpVec(1:2))
        call CalInvInterpSurfNormalInS1_Tan(this%InvGearPtr,InInvt,ptmpVec(3:4))
        tmpHH=FhBytheta1AndtCorrect2InterpBase(theta1,ptmpVec(1),ptmpVec(2),ptmpVec(3),ptmpVec(4),&
            this%i21,this%beta,this%RMean,&
            InMachineDevObj%ThetaCX,InMachineDevObj%CUX,InMachineDevObj%CUY,InMachineDevObj%CUZ,InMachineDevObj%betaCorrect)
        ans=FaceGearHEquCorrect2InterpBase(theta1,tmpHH,ptmpVec(1),ptmpVec(2),&
            this%beta,this%RMean,&
            InMachineDevObj%ThetaCX,InMachineDevObj%CUX,InMachineDevObj%CUZ,InMachineDevObj%betaCorrect)
        deallocate(ptmpVec)  
    end function FaceGearHEquCorrect2Interp
    !求解FaceGearInvtEquByHForInterp,以H为自变量求解fyd
    real function AuxiliaryFaceGearInvtEquByHForInterpWithDev_Tan(InVar,InFuncObjPrtList) result (ans)
        implicit none
        real::InVar(:)
        type(c_ptr),optional::InFuncObjPrtList(:)  
        REAL,pointer::theta1,tmpHH
        type(FaceGear_TAN),pointer:: FaceGearObj
        type(FaceMachineDev_TAN),pointer::MachineDevObj          
        call c_f_pointer(InFuncObjPrtList(1), theta1)  
        call c_f_pointer(InFuncObjPrtList(2), FaceGearObj)
        call c_f_pointer(InFuncObjPrtList(3), tmpHH)
        call c_f_pointer(InFuncObjPrtList(6), MachineDevObj)  
        ans=FaceGearHEquCorrect2Interp(FaceGearObj, theta1, InVar(1),MachineDevObj)- tmpHH
        !ans=ans*ans
        return
    end function AuxiliaryFaceGearInvtEquByHForInterpWithDev_Tan
    !R方程
    !FaceGearREquCorrect2InterpBase
    real function FaceGearREquCorrect2InterpBase(theta1, x, y, h,&
                                    i21, beta, FaceGearRMean, &
                                    ThetaCX, CUX, CUY, CUZ, betaCorrect) result(res)
        implicit none
        ! 只保留实际使用的变量，去除不需要的nx和ny
        real, intent(in) :: theta1, x, y, i21, beta, FaceGearRMean
        real, intent(in) :: ThetaCX, CUX, CUY, CUZ, betaCorrect, h        
        ! 预计算三角函数
        real :: cbb, sbb, ci21, si21, ct1, st1, ctcx, stcx
        real :: t1, t2, t3, A, B, sum_sq        
        ! 1. 预计算三角函数
        cbb = cos(beta + betaCorrect)
        sbb = sin(beta + betaCorrect)
        ci21 = cos(i21 * theta1)
        si21 = sin(i21 * theta1)
        ct1 = cos(theta1)
        st1 = sin(theta1)
        ctcx = cos(ThetaCX)
        stcx = sin(ThetaCX)        
        ! 2. 计算常用表达式
        t1 = CUX + x * ct1 - y * st1
        t2 = CUY + y * ct1 * ctcx + x * ctcx * st1 - h * stcx
        t3 = CUZ + FaceGearRMean + h * ctcx + y * ct1 * stcx + x * st1 * stcx        
        ! 3. 计算A部分
        A = cbb * ci21 * t1 + si21 * t2 + ci21 * sbb * t3        
        ! 4. 计算B部分
        B = ci21 * t2 - si21 * (cbb * t1 + sbb * t3)        
        ! 5. 计算平方和并开方
        sum_sq = A**2 + B**2        
        ! 6. 数值稳定性检查
        if (sum_sq < 1.0d-15) then
            res = 0.0d0
        else
            res = sqrt(sum_sq)
        end if       
        return 
    end function FaceGearREquCorrect2InterpBase
    !FaceGearREquCorrect2Interp
    real function FaceGearREquCorrect2Interp(this, theta1,InInvt,InMachineDevObj) result(ans)
        implicit none
        type(FaceGear_TAN)::this
        real::theta1,InInvt
        type(FaceMachineDev_TAN)::InMachineDevObj   
        real::tmpHH
        real,allocatable :: ptmpVec(:)
        allocate(ptmpVec(4))
        call CalInvInterpCurvePointInS1_Tan(this%InvGearPtr,InInvt,ptmpVec(1:2))
        call CalInvInterpSurfNormalInS1_Tan(this%InvGearPtr,InInvt,ptmpVec(3:4))
        tmpHH=FhBytheta1AndtCorrect2InterpBase(theta1,ptmpVec(1),ptmpVec(2),ptmpVec(3),ptmpVec(4),&
            this%i21,this%beta,this%RMean,&
            InMachineDevObj%ThetaCX,InMachineDevObj%CUX,InMachineDevObj%CUY,InMachineDevObj%CUZ,InMachineDevObj%betaCorrect)
        ans=FaceGearREquCorrect2InterpBase(theta1,ptmpVec(1),ptmpVec(2),tmpHH,&
            this%i21,this%beta,this%RMean,&
            InMachineDevObj%ThetaCX,InMachineDevObj%CUX,InMachineDevObj%CUY,InMachineDevObj%CUZ,InMachineDevObj%betaCorrect)
        deallocate(ptmpVec)  
    end function FaceGearREquCorrect2Interp
    
    
    
    !!插值曲面的误差反调
    !    !生成误差敏感矩阵
    !  !生成误差曲面
    !生成误差测量的RH列表,注意，目前还没更新过渡曲线版本
    subroutine GenInterpDevMeasureRH_TAN(InDeltaRIn,InDeltaROut,InHDeltaGen,InHDeltaDing,InB1,InH1,InB2,InH2,InRCount,InHCount, InFaceGearObj,OutRHTable,InOptIsRegardTrasition)
        use TAN_BasicFunction
        use TAN_GeometryLine
        implicit none
        real::InDeltaRIn,InDeltaROut,InHDeltaGen,InHDeltaDing,InB1,InH1,InB2,InH2
        integer::InRCount,InHCount
        type(FaceGear_TAN)::InFaceGearObj
        integer,optional::InOptIsRegardTrasition!是否考虑过渡区，默认不考虑
        real,allocatable::OutRHTable(:,:,:),pTmpRList(:),pTmpHList(:)
        real:: tmpRMin,tmpRMax,tmpHMin,tmpHMin2,tmpHMax,tmpHMaxForChamfer
        real,allocatable::pTmpChamferXY(:)!倒角的4个点，从内到外
        real,allocatable::pTmpHVec(:)
        integer::i,j
        allocate(pTmpChamferXY(8))
        allocate(pTmpHVec(1))
        tmpRMin=InFaceGearObj%RMin+InDeltaRIn
        tmpRMax=InFaceGearObj%RMax-InDeltaROut
        tmpHMin=InFaceGearObj%HMin+InHDeltaGen        
        pTmpChamferXY(1)=InFaceGearObj%RMin
        pTmpChamferXY(2)=InFaceGearObj%HMax-InH1
        pTmpChamferXY(3)=InFaceGearObj%RMin+InB1
        pTmpChamferXY(4)=InFaceGearObj%HMax
        pTmpChamferXY(5)=InFaceGearObj%RMax-InB2
        pTmpChamferXY(6)=InFaceGearObj%HMax
        pTmpChamferXY(7)=InFaceGearObj%RMax
        pTmpChamferXY(8)=InFaceGearObj%HMax-InH2
        !生成可用的RH表格
        if(allocated(OutRHTable)) then
            deallocate(OutRHTable)
        end if   
        allocate(OutRHTable(2,InRCount,InHCount))
        allocate(pTmpRList(InRCount))
        allocate(pTmpHList(InHCount))
        call BuildArithmeticList_TAN(tmpRMin,tmpRMax,pTmpRList)
        do i=1,InRCount
            tmpHMax=InFaceGearObj%HMax-InHDeltaDing
            !判断是否在倒角区域内
            if(pTmpRList(i)<tmpRMin) then                
                tmpHMaxForChamfer=CalLineYCoorByTwoPointByVector_Tan(pTmpRList(i),pTmpChamferXY(1:2),pTmpChamferXY(3:4))-InHDeltaDing!留一点余量
                if(tmpHMax>tmpHMaxForChamfer) then
                    tmpHMax=tmpHMaxForChamfer
                end if
            else if(pTmpRList(i)>tmpRMax) then
                tmpHMaxForChamfer=CalLineYCoorByTwoPointByVector_Tan(pTmpRList(i),pTmpChamferXY(5:6),pTmpChamferXY(7:8))-InHDeltaDing!留一点余量
                if(tmpHMax>tmpHMaxForChamfer) then
                    tmpHMax=tmpHMaxForChamfer
                end if
            end if
            if(present(InOptIsRegardTrasition)) then
                call CalCubicSplineInterpVector_Tan(pTmpRList(i),InFaceGearObj%TransitionRHLineByR,pTmpHVec)
                pTmpHVec(1)=pTmpHVec(1)+InHDeltaGen
                if(pTmpHVec(1)>tmpHMin) then
                    tmpHMin2=pTmpHVec(1)
                else
                    tmpHMin2=tmpHMin
                end if
            else
                tmpHMin2=tmpHMin
            end if
            !生成高度列表,后续应该补充Hmin的判断，主要考虑过渡线
            call BuildArithmeticList_TAN(tmpHMin2,tmpHMax,pTmpHList)            
            do j=1,InHCount
                OutRHTable(1,i,j)=pTmpRList(i)
                OutRHTable(2,i,j)=pTmpHList(j)                
            end do
        end do
        deallocate(pTmpHVec)
        deallocate(pTmpRList)
        deallocate(pTmpHList)
        return
    end subroutine

    !!!生成误差向量,FGetDeltaSurfInterp
    subroutine GenInterpSurfDevVarVector_TAN(InRHTable,InFaceGearObj,InMachineDevObj,OutDevVarVector)
    implicit none
    real::InRHTable(:,:,:)
    type(FaceGear_TAN)::InFaceGearObj
    type(FaceMachineDev_TAN)::InMachineDevObj    
    real::OutDevVarVector(:)
    integer::tmpRCount,tmpHCount
    real,allocatable::pTmpPointTable(:,:,:),pTmpUV(:)    
    integer::i,j,k
    tmpRCount=size(InRHTable,2)
    tmpHCount=size(InRHTable,3)
    allocate(pTmpPointTable(3,tmpRCount,tmpHCount))
    allocate(pTmpUV(2))
    call GenModifyFaceSurfByRH_Tan(InRHTable,InFaceGearObj, OutOptPointTable=pTmpPointTable, InOptMachineDev=InMachineDevObj)
    k=1
    do i=1,tmpRCount
        do j=1,tmpHCount
            pTmpUV(1:2)=InRHTable(1:2,i,j)
            OutDevVarVector(k)=FindPointToCubicSurfMinL2DirectedDistance_Tan(pTmpPointTable(1:3,i,j),InFaceGearObj%ModifySurf, InFaceGearObj%MachineNormalNotation,pTmpUV)
            k=k+1
        end do
    end do
    deallocate(pTmpPointTable)
    deallocate(pTmpUV)
    return
    end subroutine GenInterpSurfDevVarVector_TAN
    
    
    !为了向量化误差对面齿轮啮合影响的敏感度，构建距离向量函数
    subroutine AuxiliaryCalDevCoefToFaceSurfDistInterp_TAN(InDevList, OutDistVector, InFFuncObjPrtList)
    implicit none
    real :: InDevList(:)
    real :: OutDistVector(:)
    type(c_ptr),optional:: InFFuncObjPrtList(:)
    type(FaceGear_TAN),pointer::TmpFaceGear
    integer,pointer::TmpRowCountPtr,TmpColCountPtr
    real,pointer::TmpRHTable(:,:,:)
    type(FaceMachineDev_TAN),pointer::pTmpMachineDevObj
    integer::i,j,k
    !real,pointer::TmpRmin,TmpRMax,TmpHMin,TmpHMax
    integer::TmpRCount,TmpHCount        
    call c_f_pointer(InFFuncObjPrtList(1), TmpFaceGear)
    call c_f_pointer(InFFuncObjPrtList(2), TmpRowCountPtr)
    call c_f_pointer(InFFuncObjPrtList(3), TmpColCountPtr)
    call c_f_pointer(InFFuncObjPrtList(4), TmpRHTable,[2,TmpRowCountPtr,TmpColCountPtr])
    allocate(pTmpMachineDevObj)
    pTmpMachineDevObj%ThetaCX=InDevList(1)
    pTmpMachineDevObj%CUX=InDevList(2)
    pTmpMachineDevObj%CUY=InDevList(3)
    pTmpMachineDevObj%CUZ=InDevList(4)
    pTmpMachineDevObj%betaCorrect=InDevList(5)
    !得到差曲面
    call GenInterpSurfDevVarVector_TAN(TmpRHTable,TmpFaceGear,pTmpMachineDevObj,OutDistVector)
    !call GenDevVarVector_TAN(TmpRHPara(1),TmpRHPara(2),TmpRCount,TmpRHPara(4),TmpRHPara(5),TmpHCount,TmpFaceGear,pTmpMachineDevObj,OutDistVector)
    deallocate(pTmpMachineDevObj)
    return
    end subroutine AuxiliaryCalDevCoefToFaceSurfDistInterp_TAN
    
        !生成误差敏感矩阵
  !  !转置后才为标准误差敏感矩阵FGenSensitiveMatrixForOneSideInterp
    subroutine GenSensitiveMatrixForOneSideInterp_TAN(InRHTable, InFaceGearObj, ResultMatrix)
    use TAN_NumericDiff
    implicit none
    real,target::InRHTable(:,:,:)
    type(FaceGear_TAN), intent(in),target :: InFaceGearObj
    real, intent(out) :: ResultMatrix(:,:)    
    integer :: i
    type(c_ptr),allocatable:: pTmpFFuncObjPrtList(:)
    integer,target::TmpRowCount, TmpColCount
    real,allocatable::pTmpDevVar(:,:)
    allocate(pTmpFFuncObjPrtList(4))
    allocate(pTmpDevVar(5,2))!5个误差变量，第二维为差分值
    !allocate(pTmpDevVarIndex(InObj1%DevCount))
    pTmpFFuncObjPrtList(1)=c_loc(InFaceGearObj)
    TmpRowCount=size(InRHTable,2)
    TmpColCount=size(InRHTable,3)
    pTmpFFuncObjPrtList(2)=c_loc(TmpRowCount) 
    pTmpFFuncObjPrtList(3)=c_loc(TmpColCount)
    pTmpFFuncObjPrtList(4)=c_loc(InRHTable)   
    !pTmpDevVarIndex=[2,3,5]    
    pTmpDevVar=0d0
    pTmpDevVar(1:size(InFaceGearObj%DevVar),2)=InFaceGearObj%DevVar
    do i=1,size(InFaceGearObj%DevIndex)
        call FPartialDeriveVectorFunctionByCentralDiff_Tan(pTmpDevVar(:,1),AuxiliaryCalDevCoefToFaceSurfDistInterp_TAN,InFaceGearObj%DevIndex(i),ResultMatrix(:,i),pTmpFFuncObjPrtList,pTmpDevVar(i,2))
    end do
    deallocate(pTmpFFuncObjPrtList)
    deallocate(pTmpDevVar)
    end subroutine GenSensitiveMatrixForOneSideInterp_TAN
    
    
    !!根据条形偏差量生成误差曲面
    !subroutine GenFaceGearDevSurfObjByDevVectorForModify_Tan(InRHTable, InBarDevList,InFaceGearObj,OutOptDevSurf)
    !    implicit none        
    !    type(FaceGear_TAN),target::InFaceGearObj
    !    real,intent(in)::InRHTable(:,:,:), InBarDevList(:)
    !    type(CubicSurf_TAN),optional,target::OutOptDevSurf
    !    real,allocatable::pTmpPointDevTable(:,:,:),pTmpMeasureSurf(:,:,:)
    !    integer::tmpRCount,tmpHCount
    !    !real::TestDistTable(9,5)
    !    integer::i,j,k
    !    real::tmpR,tmpH,tmpL,tmpAlpha
    !    !if(size(InBarDevList)/2/=size(OutPointDevTable,1)) then
    !    !    print*, "Error in MapBarDevToMeasurePoint_Tan: size of InBarDevList and OutPointDevTable do not match!"
    !    !    stop
    !    !end if
    !    
    !    !if(present(OutOptPointDevTable)) then
    !    !    TmpPointDevTable=>OutOptPointDevTable
    !    !else
    !    !    if(allocated(InFaceGearObj%DevPointTable)) then
    !    !        deallocate(InFaceGearObj%DevPointTable)
    !    !    end if
    !    !    allocate(InFaceGearObj%DevPointTable(3,InFaceGearObj%MeasureSurfRCount,InFaceGearObj%MeasureSurfHCount))
    !    !    TmpPointDevTable=>InFaceGearObj%DevPointTable
    !    !end if        
    !    !tmpColumnCount=size(InFaceGearObj%MeasurePointTable,3)
    !    tmpRCount=size(InRHTable,2)
    !    tmpHCount=size(InRHTable,3)
    !    !call GenInterpDevMeasureRH_TAN(InDeltaRIn,InDeltaROut,InHDeltaGen,InHDeltaDing,InB1,InH1,InB2,InH2,InRCount,InHCount,InFaceGearObj,pTmpRHTable)
    !    call GenModifyFaceSurfByRH_Tan(InRHTable,InFaceGearObj,OutOptPointTable=pTmpMeasureSurf,InOptIsExportNormal=1)
    !    allocate(pTmpPointDevTable(3,tmpRCount,tmpHCount))
    !    do k=1,size(InBarDevList)
    !        i=(k-1)/tmpHCount+1
    !        j=mod(k-1,tmpHCount)+1
    !        if(j==0) then
    !            j=tmpHCount
    !        end if
    !        pTmpPointDevTable(1:3,i,j)=InBarDevList(k)*InFaceGearObj%MeasurePointTable(4:6,i,j)+InFaceGearObj%MeasurePointTable(1:3,i,j)
    !    end do
    !    if(present(OutOptDevSurf)) then
    !        call BuildCubicSurfObject_Tan(InFaceGearObj%MeasurePointTable(7,:,1),InFaceGearObj%MeasurePointTable(8,1,:),pTmpPointDevTable,OutOptDevSurf)
    !    else
    !        call BuildCubicSurfObject_Tan(InFaceGearObj%MeasurePointTable(7,:,1),InFaceGearObj%MeasurePointTable(8,1,:),pTmpPointDevTable,InFaceGearObj%DevSurf)
    !    end if        
    !    deallocate(pTmpPointDevTable)
    !    return
    !end subroutine
    
    
    !!!生成测量齿面点
    !subroutine GenFaceGearMeasurePointByRH_Tan(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount,InFaceGearObj,OutOptPointTable)
    !    use TAN_BasicFunction
    !    use TAN_NumericAlgebra
    !    use TAN_InvGear
    !    implicit none
    !    real::InRmin,InRMax,InHMin,InHMax
    !    integer::InRCount,InHCount
    !    type(FaceGear_TAN),target::InFaceGearObj        
    !    REAL,optional,target::OutOptPointTable(:,:,:)
    !    real,pointer::tmpPointTable(:,:,:)
    !    real,pointer::pTmpRList(:),pTmpHList(:)
    !    integer::i,j
    !    call BuildArithmeticListAndCreatSpace_Tan(InRmin,InRMax,InRCount+2,pTmpRList)
    !    call BuildArithmeticListAndCreatSpace_Tan(InHMin,InHMax,InHCount+2,pTmpHList)
    !    if(present(OutOptPointTable)) then
    !        tmpPointTable=>OutOptPointTable            
    !    else
    !        if(allocated(InFaceGearObj%MeasurePointTable)) then
    !            deallocate(InFaceGearObj%MeasurePointTable)
    !        end if
    !        allocate(InFaceGearObj%MeasurePointTable(8,InRCount,InHCount))
    !        tmpPointTable=>InFaceGearObj%MeasurePointTable
    !        InFaceGearObj%MeasureSurfRCount=InRCount
    !        InFaceGearObj%MeasureSurfHCount=InHCount
    !    end if
    !    !循环得到差曲面
    !    do i=1,InRCount
    !        do j=1,InHCount
    !            call InFaceGearObj%Surf%CalPoint(pTmpRList(i+1),pTmpHList(j+1),tmpPointTable(1:3,i,j))
    !            call InFaceGearObj%Surf%CalNormal(pTmpRList(i+1),pTmpHList(j+1),tmpPointTable(4:6,i,j))
    !        end do
    !    end do
    !    tmpPointTable(7,1:InRCount,1)=pTmpRList(2:(InRCount+1))
    !    tmpPointTable(8,1,1:InHCount)=pTmpHList(2:(InHCount+1))
    !    if(InFaceGearObj%SideNotation==-1) then
    !        tmpPointTable(4:6,:,:)=-tmpPointTable(4:6,:,:)
    !    end if
    !    deallocate(pTmpRList)
    !    deallocate(pTmpHList)
    !    !deallocate(pTmpFydTable)
    !    return        
    !end subroutine
    !
    !
    !!根据条形偏差量生成误差曲面
    !subroutine GenFaceGearDevSurfObjByDevVector_Tan(InBarDevList,InFaceGearObj,OutOptDevSurf)
    !    implicit none        
    !    type(FaceGear_TAN),target::InFaceGearObj
    !    real,intent(in)::InBarDevList(:)
    !    type(CubicSurf_TAN),optional,target::OutOptDevSurf
    !    real,allocatable::TmpPointDevTable(:,:,:)
    !    !real::TestDistTable(9,5)
    !    integer::i,j,k
    !    real::tmpR,tmpH,tmpL,tmpAlpha
    !    !if(size(InBarDevList)/2/=size(OutPointDevTable,1)) then
    !    !    print*, "Error in MapBarDevToMeasurePoint_Tan: size of InBarDevList and OutPointDevTable do not match!"
    !    !    stop
    !    !end if
    !    
    !    !if(present(OutOptPointDevTable)) then
    !    !    TmpPointDevTable=>OutOptPointDevTable
    !    !else
    !    !    if(allocated(InFaceGearObj%DevPointTable)) then
    !    !        deallocate(InFaceGearObj%DevPointTable)
    !    !    end if
    !    !    allocate(InFaceGearObj%DevPointTable(3,InFaceGearObj%MeasureSurfRCount,InFaceGearObj%MeasureSurfHCount))
    !    !    TmpPointDevTable=>InFaceGearObj%DevPointTable
    !    !end if        
    !    !tmpColumnCount=size(InFaceGearObj%MeasurePointTable,3)
    !    allocate(TmpPointDevTable(3,InFaceGearObj%MeasureSurfRCount,InFaceGearObj%MeasureSurfHCount))
    !    do k=1,size(InBarDevList)
    !        i=(k-1)/InFaceGearObj%MeasureSurfHCount+1
    !        j=mod(k-1,InFaceGearObj%MeasureSurfHCount)+1
    !        if(j==0) then
    !            j=InFaceGearObj%MeasureSurfHCount
    !        end if
    !        TmpPointDevTable(1:3,i,j)=InBarDevList(k)*InFaceGearObj%MeasurePointTable(4:6,i,j)+InFaceGearObj%MeasurePointTable(1:3,i,j)
    !    end do
    !    if(present(OutOptDevSurf)) then
    !        call BuildCubicSurfObject_Tan(InFaceGearObj%MeasurePointTable(7,:,1),InFaceGearObj%MeasurePointTable(8,1,:),TmpPointDevTable,OutOptDevSurf)
    !    else
    !        call BuildCubicSurfObject_Tan(InFaceGearObj%MeasurePointTable(7,:,1),InFaceGearObj%MeasurePointTable(8,1,:),TmpPointDevTable,InFaceGearObj%DevSurf)
    !    end if        
    !    deallocate(TmpPointDevTable)
    !    return
    !end subroutine
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
  !  !为了向量化误差对面齿轮啮合影响的敏感度，构建距离向量函数
  !  subroutine AuxiliaryCalDevCoefToFaceSurfDist_TAN(InDevList, OutDistVector, InFFuncObjPrtList)
  !  implicit none
  !  real :: InDevList(:)
  !  real :: OutDistVector(:)
  !  type(c_ptr),optional:: InFFuncObjPrtList(:)
  !  type(FaceGear_TAN),pointer::TmpFaceGear
  !  real,pointer::TmpRHPara(:)
  !  type(FaceMachineDev_TAN),pointer::pTmpMachineDevObj
  !  integer::i,j,k
  !  !real,pointer::TmpRmin,TmpRMax,TmpHMin,TmpHMax
  !  integer::TmpRCount,TmpHCount        
  !  call c_f_pointer(InFFuncObjPrtList(1), TmpFaceGear)
  !  call c_f_pointer(InFFuncObjPrtList(2), TmpRHPara,[6])
  !  TmpRCount=int(TmpRHPara(3))
  !  TmpHCount=int(TmpRHPara(6))
  !  allocate(pTmpMachineDevObj)
  !  pTmpMachineDevObj%ThetaCX=InDevList(1)
  !  pTmpMachineDevObj%CUX=InDevList(2)
  !  pTmpMachineDevObj%CUY=InDevList(3)
  !  pTmpMachineDevObj%CUZ=InDevList(4)
  !  pTmpMachineDevObj%betaCorrect=InDevList(5)
  !  !得到差曲面
  !  call GenDevVarVector_TAN(TmpRHPara(1),TmpRHPara(2),TmpRCount,TmpRHPara(4),TmpRHPara(5),TmpHCount,TmpFaceGear,pTmpMachineDevObj,OutDistVector)
  !  deallocate(pTmpMachineDevObj)
  !  return
  !  end subroutine AuxiliaryCalDevCoefToFaceSurfDist_TAN
  !
  !  !生成误差敏感矩阵
  !!  !转置后才为标准误差敏感矩阵
  !  subroutine GenSensitiveMatrixForOneSide_TAN(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount, InObj1, ResultMatrix)
  !  use TAN_NumericDiff
  !  implicit none
  !  real, intent(in) :: InRmin,InRMax,InHMin,InHMax
  !  integer, intent(in) :: InRCount,InHCount
  !  type(FaceGear_TAN), intent(in),target :: InObj1
  !  real, intent(out) :: ResultMatrix(:,:)    
  !  integer :: i
  !  type(c_ptr),allocatable:: pTmpFFuncObjPrtList(:)
  !  real,allocatable::pTmpDevVar(:,:)
  !  real,allocatable,target::pTmpRHPara(:)
  !  allocate(pTmpFFuncObjPrtList(2))
  !  allocate(pTmpDevVar(5,2))!5个误差变量，第二维为差分值
  !  !allocate(pTmpDevVarIndex(InObj1%DevCount))
  !  allocate(pTmpRHPara(6))
  !  pTmpRHPara=[InRmin,InRMax,real(InRCount),InHMin,InHMax,real(InHCount)]
  !  pTmpFFuncObjPrtList(1)=c_loc(InObj1)
  !  pTmpFFuncObjPrtList(2)=c_loc(pTmpRHPara)   
  !  !pTmpDevVarIndex=[2,3,5]    
  !  pTmpDevVar=0d0
  !  pTmpDevVar(1:size(InObj1%DevVar),2)=InObj1%DevVar
  !  do i=1,size(InObj1%DevIndex)
  !      call FPartialDeriveVectorFunctionByCentralDiff_Tan(pTmpDevVar(:,1),AuxiliaryCalDevCoefToFaceSurfDist_TAN,InObj1%DevIndex(i),ResultMatrix(:,i),pTmpFFuncObjPrtList,pTmpDevVar(i,2))
  !  end do
  !  deallocate(pTmpFFuncObjPrtList)
  !  deallocate(pTmpDevVar)
  !  deallocate(pTmpRHPara)    
  !  end subroutine GenSensitiveMatrixForOneSide_TAN
  !  !!生成测量齿面点
  !  subroutine GenFaceGearMeasurePointByRH_Tan(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount,InFaceGearObj,OutOptPointTable)
  !      use TAN_BasicFunction
  !      use TAN_NumericAlgebra
  !      use TAN_InvGear
  !      implicit none
  !      real::InRmin,InRMax,InHMin,InHMax
  !      integer::InRCount,InHCount
  !      type(FaceGear_TAN),target::InFaceGearObj        
  !      REAL,optional,target::OutOptPointTable(:,:,:)
  !      real,pointer::tmpPointTable(:,:,:)
  !      real,pointer::pTmpRList(:),pTmpHList(:)
  !      integer::i,j
  !      call BuildArithmeticListAndCreatSpace_Tan(InRmin,InRMax,InRCount+2,pTmpRList)
  !      call BuildArithmeticListAndCreatSpace_Tan(InHMin,InHMax,InHCount+2,pTmpHList)
  !      if(present(OutOptPointTable)) then
  !          tmpPointTable=>OutOptPointTable            
  !      else
  !          if(allocated(InFaceGearObj%MeasurePointTable)) then
  !              deallocate(InFaceGearObj%MeasurePointTable)
  !          end if
  !          allocate(InFaceGearObj%MeasurePointTable(8,InRCount,InHCount))
  !          tmpPointTable=>InFaceGearObj%MeasurePointTable
  !          InFaceGearObj%MeasureSurfRCount=InRCount
  !          InFaceGearObj%MeasureSurfHCount=InHCount
  !      end if
  !      !循环得到差曲面
  !      do i=1,InRCount
  !          do j=1,InHCount
  !              call InFaceGearObj%Surf%CalPoint(pTmpRList(i+1),pTmpHList(j+1),tmpPointTable(1:3,i,j))
  !              call InFaceGearObj%Surf%CalNormal(pTmpRList(i+1),pTmpHList(j+1),tmpPointTable(4:6,i,j))
  !          end do
  !      end do
  !      tmpPointTable(7,1:InRCount,1)=pTmpRList(2:(InRCount+1))
  !      tmpPointTable(8,1,1:InHCount)=pTmpHList(2:(InHCount+1))
  !      if(InFaceGearObj%SideNotation==-1) then
  !          tmpPointTable(4:6,:,:)=-tmpPointTable(4:6,:,:)
  !      end if
  !      deallocate(pTmpRList)
  !      deallocate(pTmpHList)
  !      !deallocate(pTmpFydTable)
  !      return        
  !  end subroutine
    
    
    !FGetFaceSurfPointByRHInterp

  !  subroutine CalFaceGear1PointByRHMachineObj_Tan( this,InRR,InHH,InMachineDev,OutVec)
  !      implicit none
  !      class(FaceGear_TAN),intent(in)::this
  !      real,intent(in)::InRR,InHH                
  !      type(FaceMachineDev_TAN),intent(in) ::InMachineDev        
  !      real,intent(out)::OutVec(3)
  !      call CalFaceGear1PointByRHMachine_Tan( InRR,InHH,this%InvGearPtr,this,InMachineDev,OutVec)
  !      return
  !  end subroutine CalFaceGear1PointByRHMachineObj_Tan
  !  !计算面齿轮节点转到Y轴原点所需的转角
  !  real function FFaceGearRotAngleMachine_Tan(InFaceGearObj,InMachineDev) result(ans)
  !      use TAN_NumericAlgebra        
  !      implicit none
  !      type(FaceGear_TAN)::InFaceGearObj
  !      type(FaceMachineDev_TAN),intent(in) ::InMachineDev
  !      REAL,allocatable::pTmpCoor(:)
  !      allocate(pTmpCoor(3))
  !      InFaceGearObj%RotAngForMachine=0d0
  !      call InFaceGearObj%CalRH1PointMachine(InFaceGearObj%RMean,-InFaceGearObj%InvGearPtr%rm1,InMachineDev,pTmpCoor)
  !      ans=FGetRotAngToYOrigin(pTmpCoor(1),pTmpCoor(2))        
  !      deallocate(pTmpCoor)
  !      return
  !  end function
  !  subroutine CalFaceGearRotAngleMachineObj_Tan(this,InMachineDev)
  !      use TAN_NumericAlgebra        
  !      implicit none
  !      class(FaceGear_TAN)::this
  !      type(FaceMachineDev_TAN),intent(in) ::InMachineDev
  !      this%RotAngForMachine=FFaceGearRotAngleMachine_Tan(this,InMachineDev)        
  !      return
  !  end subroutine CalFaceGearRotAngleMachineObj_Tan
  !  !生成误差曲面
  !  !误差曲面会往里面收缩段距离，误差曲面点第一维度为5维，后2维为求解距离需要的初值
  !  subroutine GenDevFaceSurfByRH_Tan(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount,InFaceGearObj,InMachineDevObj,OutPointTable)
  !      use TAN_BasicFunction
  !      use TAN_NumericAlgebra
  !      use TAN_InvGear
  !      implicit none
  !      real::InRmin,InRMax,InHMin,InHMax
  !      integer::InRCount,InHCount
  !      type(FaceGear_TAN)::InFaceGearObj
  !      type(FaceMachineDev_TAN)::InMachineDevObj
  !      REAL::OutPointTable(:,:,:)
  !      real,pointer::pTmpRList(:),pTmpHList(:)
  !      integer::i,j
  !      call BuildArithmeticListAndCreatSpace_Tan(InRmin,InRMax,InRCount+2,pTmpRList)
  !      call BuildArithmeticListAndCreatSpace_Tan(InHMin,InHMax,InHCount+2,pTmpHList)
  !      !计算转角
  !      call InFaceGearObj%CalRotAngMachine(InMachineDevObj)
  !      !循环得到差曲面
  !      do i=1,InRCount
  !          do j=1,InHCount
  !              call InFaceGearObj%CalRH1PointMachine(pTmpRList(i+1),pTmpHList(j+1),InMachineDevObj,OutPointTable(1:3,i,j))
  !              OutPointTable(4,i,j)=pTmpRList(i+1)
  !              OutPointTable(5,i,j)=pTmpHList(j+1)
  !          end do
  !      end do
  !      deallocate(pTmpRList)
  !      deallocate(pTmpHList)
  !      !deallocate(pTmpFydTable)
  !      return
  !  end subroutine
  !  !生成误差敏感矩阵
  !  !生成误差向量
  !  subroutine GenDevVarVector_TAN(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount,InFaceGearObj,InMachineDevObj,OutDevVarVector)
  !  implicit none
  !  real::InRmin,InRMax,InHMin,InHMax
  !  integer::InRCount,InHCount
  !  type(FaceGear_TAN)::InFaceGearObj
  !  type(FaceMachineDev_TAN)::InMachineDevObj    
  !  real,allocatable::pTmpPointTable(:,:,:)
  !  real::OutDevVarVector(:)
  !  real,allocatable::pTmpUV(:)
  !  integer::i,j,k
  !  allocate(pTmpPointTable(5,InRCount,InHCount))
  !  allocate(pTmpUV(2))
  !  call GenDevFaceSurfByRH_Tan(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount,InFaceGearObj,InMachineDevObj,pTmpPointTable)
  !  k=1
  !  do i=1,size(pTmpPointTable,2)
  !      do j=1,size(pTmpPointTable,3)
  !          pTmpUV(1:2)=pTmpPointTable(4:5,i,j)
  !          OutDevVarVector(k)=FindPointToCubicSurfMinL2DirectedDistance_Tan(pTmpPointTable(1:3,i,j),InFaceGearObj%Surf, InFaceGearObj%MachineNormalNotation,pTmpUV)
  !          k=k+1
  !      end do
  !  end do
  !  deallocate(pTmpPointTable)
  !  deallocate(pTmpUV)
  !  return
  !  end subroutine GenDevVarVector_TAN
  !  !为了向量化误差对面齿轮啮合影响的敏感度，构建距离向量函数
  !  subroutine AuxiliaryCalDevCoefToFaceSurfDist_TAN(InDevList, OutDistVector, InFFuncObjPrtList)
  !  implicit none
  !  real :: InDevList(:)
  !  real :: OutDistVector(:)
  !  type(c_ptr),optional:: InFFuncObjPrtList(:)
  !  type(FaceGear_TAN),pointer::TmpFaceGear
  !  real,pointer::TmpRHPara(:)
  !  type(FaceMachineDev_TAN),pointer::pTmpMachineDevObj
  !  integer::i,j,k
  !  !real,pointer::TmpRmin,TmpRMax,TmpHMin,TmpHMax
  !  integer::TmpRCount,TmpHCount        
  !  call c_f_pointer(InFFuncObjPrtList(1), TmpFaceGear)
  !  call c_f_pointer(InFFuncObjPrtList(2), TmpRHPara,[6])
  !  TmpRCount=int(TmpRHPara(3))
  !  TmpHCount=int(TmpRHPara(6))
  !  allocate(pTmpMachineDevObj)
  !  pTmpMachineDevObj%ThetaCX=InDevList(1)
  !  pTmpMachineDevObj%CUX=InDevList(2)
  !  pTmpMachineDevObj%CUY=InDevList(3)
  !  pTmpMachineDevObj%CUZ=InDevList(4)
  !  pTmpMachineDevObj%betaCorrect=InDevList(5)
  !  !得到差曲面
  !  call GenDevVarVector_TAN(TmpRHPara(1),TmpRHPara(2),TmpRCount,TmpRHPara(4),TmpRHPara(5),TmpHCount,TmpFaceGear,pTmpMachineDevObj,OutDistVector)
  !  deallocate(pTmpMachineDevObj)
  !  return
  !  end subroutine AuxiliaryCalDevCoefToFaceSurfDist_TAN
  !
  !  !生成误差敏感矩阵
  !!  !转置后才为标准误差敏感矩阵
  !  subroutine GenSensitiveMatrixForOneSide_TAN(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount, InObj1, ResultMatrix)
  !  use TAN_NumericDiff
  !  implicit none
  !  real, intent(in) :: InRmin,InRMax,InHMin,InHMax
  !  integer, intent(in) :: InRCount,InHCount
  !  type(FaceGear_TAN), intent(in),target :: InObj1
  !  real, intent(out) :: ResultMatrix(:,:)    
  !  integer :: i
  !  type(c_ptr),allocatable:: pTmpFFuncObjPrtList(:)
  !  real,allocatable::pTmpDevVar(:,:)
  !  real,allocatable,target::pTmpRHPara(:)
  !  allocate(pTmpFFuncObjPrtList(2))
  !  allocate(pTmpDevVar(5,2))!5个误差变量，第二维为差分值
  !  !allocate(pTmpDevVarIndex(InObj1%DevCount))
  !  allocate(pTmpRHPara(6))
  !  pTmpRHPara=[InRmin,InRMax,real(InRCount),InHMin,InHMax,real(InHCount)]
  !  pTmpFFuncObjPrtList(1)=c_loc(InObj1)
  !  pTmpFFuncObjPrtList(2)=c_loc(pTmpRHPara)   
  !  !pTmpDevVarIndex=[2,3,5]    
  !  pTmpDevVar=0d0
  !  pTmpDevVar(1:size(InObj1%DevVar),2)=InObj1%DevVar
  !  do i=1,size(InObj1%DevIndex)
  !      call FPartialDeriveVectorFunctionByCentralDiff_Tan(pTmpDevVar(:,1),AuxiliaryCalDevCoefToFaceSurfDist_TAN,InObj1%DevIndex(i),ResultMatrix(:,i),pTmpFFuncObjPrtList,pTmpDevVar(i,2))
  !  end do
  !  deallocate(pTmpFFuncObjPrtList)
  !  deallocate(pTmpDevVar)
  !  deallocate(pTmpRHPara)    
  !  end subroutine GenSensitiveMatrixForOneSide_TAN
  !  !!生成测量齿面点
  !  subroutine GenFaceGearMeasurePointByRH_Tan(InRmin,InRMax,InRCount,InHMin,InHMax,InHCount,InFaceGearObj,OutOptPointTable)
  !      use TAN_BasicFunction
  !      use TAN_NumericAlgebra
  !      use TAN_InvGear
  !      implicit none
  !      real::InRmin,InRMax,InHMin,InHMax
  !      integer::InRCount,InHCount
  !      type(FaceGear_TAN),target::InFaceGearObj        
  !      REAL,optional,target::OutOptPointTable(:,:,:)
  !      real,pointer::tmpPointTable(:,:,:)
  !      real,pointer::pTmpRList(:),pTmpHList(:)
  !      integer::i,j
  !      call BuildArithmeticListAndCreatSpace_Tan(InRmin,InRMax,InRCount+2,pTmpRList)
  !      call BuildArithmeticListAndCreatSpace_Tan(InHMin,InHMax,InHCount+2,pTmpHList)
  !      if(present(OutOptPointTable)) then
  !          tmpPointTable=>OutOptPointTable            
  !      else
  !          if(allocated(InFaceGearObj%MeasurePointTable)) then
  !              deallocate(InFaceGearObj%MeasurePointTable)
  !          end if
  !          allocate(InFaceGearObj%MeasurePointTable(8,InRCount,InHCount))
  !          tmpPointTable=>InFaceGearObj%MeasurePointTable
  !          InFaceGearObj%MeasureSurfRCount=InRCount
  !          InFaceGearObj%MeasureSurfHCount=InHCount
  !      end if
  !      !循环得到差曲面
  !      do i=1,InRCount
  !          do j=1,InHCount
  !              call InFaceGearObj%Surf%CalPoint(pTmpRList(i+1),pTmpHList(j+1),tmpPointTable(1:3,i,j))
  !              call InFaceGearObj%Surf%CalNormal(pTmpRList(i+1),pTmpHList(j+1),tmpPointTable(4:6,i,j))
  !          end do
  !      end do
  !      tmpPointTable(7,1:InRCount,1)=pTmpRList(2:(InRCount+1))
  !      tmpPointTable(8,1,1:InHCount)=pTmpHList(2:(InHCount+1))
  !      if(InFaceGearObj%SideNotation==-1) then
  !          tmpPointTable(4:6,:,:)=-tmpPointTable(4:6,:,:)
  !      end if
  !      deallocate(pTmpRList)
  !      deallocate(pTmpHList)
  !      !deallocate(pTmpFydTable)
  !      return        
  !  end subroutine
  !
  !  
  !  !根据条形偏差量生成误差曲面
  !  subroutine GenFaceGearDevSurfObjByDevVector_Tan(InBarDevList,InFaceGearObj,OutOptDevSurf)
  !      implicit none        
  !      type(FaceGear_TAN),target::InFaceGearObj
  !      real,intent(in)::InBarDevList(:)
  !      type(CubicSurf_TAN),optional,target::OutOptDevSurf
  !      real,allocatable::TmpPointDevTable(:,:,:)
  !      !real::TestDistTable(9,5)
  !      integer::i,j,k
  !      real::tmpR,tmpH,tmpL,tmpAlpha
  !      !if(size(InBarDevList)/2/=size(OutPointDevTable,1)) then
  !      !    print*, "Error in MapBarDevToMeasurePoint_Tan: size of InBarDevList and OutPointDevTable do not match!"
  !      !    stop
  !      !end if
  !      
  !      !if(present(OutOptPointDevTable)) then
  !      !    TmpPointDevTable=>OutOptPointDevTable
  !      !else
  !      !    if(allocated(InFaceGearObj%DevPointTable)) then
  !      !        deallocate(InFaceGearObj%DevPointTable)
  !      !    end if
  !      !    allocate(InFaceGearObj%DevPointTable(3,InFaceGearObj%MeasureSurfRCount,InFaceGearObj%MeasureSurfHCount))
  !      !    TmpPointDevTable=>InFaceGearObj%DevPointTable
  !      !end if        
  !      !tmpColumnCount=size(InFaceGearObj%MeasurePointTable,3)
  !      allocate(TmpPointDevTable(3,InFaceGearObj%MeasureSurfRCount,InFaceGearObj%MeasureSurfHCount))
  !      do k=1,size(InBarDevList)
  !          i=(k-1)/InFaceGearObj%MeasureSurfHCount+1
  !          j=mod(k-1,InFaceGearObj%MeasureSurfHCount)+1
  !          if(j==0) then
  !              j=InFaceGearObj%MeasureSurfHCount
  !          end if
  !          TmpPointDevTable(1:3,i,j)=InBarDevList(k)*InFaceGearObj%MeasurePointTable(4:6,i,j)+InFaceGearObj%MeasurePointTable(1:3,i,j)
  !      end do
  !      if(present(OutOptDevSurf)) then
  !          call BuildCubicSurfObject_Tan(InFaceGearObj%MeasurePointTable(7,:,1),InFaceGearObj%MeasurePointTable(8,1,:),TmpPointDevTable,OutOptDevSurf)
  !      else
  !          call BuildCubicSurfObject_Tan(InFaceGearObj%MeasurePointTable(7,:,1),InFaceGearObj%MeasurePointTable(8,1,:),TmpPointDevTable,InFaceGearObj%DevSurf)
  !      end if        
  !      deallocate(TmpPointDevTable)
  !      return
  !  end subroutine
  !  
  !  !生成相对速度矩阵，对应V12InS2FaceToothCorrect
  !  subroutine GenV12InS2FaceToothCorrectMatrix_TAN(theta1, i21, beta, FaceGearRMean, ThetaCX,  CUX,CUY, CUZ, betaCorrect,  M)
  !      use TAN_BasicFunction
  !      implicit none
  !      REAL, INTENT(IN) :: i21, beta, betaCorrect, ThetaCX, theta1, CUY, CUZ, FaceGearRMean, CUX
  !      REAL:: M(3,4)
  !      REAL:: cb, sb, ct, st, cbt, sbt, ci, si  ! 预计算中间变量
  !      ! 计算常用中间变量（优化计算速度）
  !      cb = COS(beta)
  !      sb = SIN(beta)
  !      ct = COS(ThetaCX)
  !      st = SIN(ThetaCX)
  !      cbt = COS(beta + betaCorrect)
  !      sbt = SIN(beta + betaCorrect)
  !      ci = COS(i21 * theta1)
  !      si = SIN(i21 * theta1)
  !      ! 初始化矩阵为0
  !      M = 0.0D0
  !      ! 第1行元素
  !      M(1,1) = 0.0D0
  !      M(1,2) = -i21 + cbt * ct
  !      M(1,3) = ct * sbt * si + ci * st
  !      M(1,4) = -cbt * ci * (CUY * ct + (CUZ + FaceGearRMean) * st) + CUX * (ct * si + ci * sbt * st)
  !      ! 第2行元素（利用反对称性）
  !      M(2,1) = -M(1,2)  ! = i21 - cbt * ct
  !      M(2,2) = 0.0D0
  !      M(2,3) = ci * ct * sbt - si * st
  !      M(2,4) = CUX * ci * ct + si * (-CUX * sbt * st + cbt * (CUY * ct + (CUZ + FaceGearRMean) * st))
  !      ! 第3行元素（利用反对称性）
  !      M(3,1) = -M(1,3)  ! = -ct * sbt * si - ci * st
  !      M(3,2) = -M(2,3)  ! = -ci * ct * sbt + si * st
  !      M(3,3) = 0.0D0
  !      M(3,4) = CUX * cbt * st + sbt * (CUY * ct + (CUZ + FaceGearRMean) * st)
  !      ! 第4行元素（全为0）
  !      ! M(4,1:4) = 0.0D0  ! 已初始化
  !      return
  !      end subroutine GenV12InS2FaceToothCorrectMatrix_TAN
  !      !生成相对速度矩阵，对应V12InS2FaceToothCorrect
  !      subroutine GenV12InS2FaceToothCorrectMatrixByObj_TAN(theta1, InFaceObj, InDevObj,  OutMatrix)
  !      implicit none
  !      REAL, INTENT(IN) :: theta1
  !      type(FaceGear_TAN),intent(in)::InFaceObj
  !      type(FaceMachineDev_TAN),intent(in)::InDevObj
  !      real, intent(out) :: OutMatrix(3,4)
  !      call GenV12InS2FaceToothCorrectMatrix_TAN(theta1, InFaceObj%i21, InFaceObj%beta, InFaceObj%RMean, InDevObj%ThetaCX,  InDevObj%CUX,InDevObj%CUY, InDevObj%CUZ, InDevObj%betaCorrect,  OutMatrix)
  !      return
  !  end subroutine GenV12InS2FaceToothCorrectMatrixByObj_TAN
  !  !计算文本4，根据机床反调量进一步求渐开线齿轮偏差
  !  !对应MeshEquFaceToothCorrect[theta1, RR, HH]
  !  !啮合方程
  !  real function MesheEquFaceToothCorrect(theta1,InRR,InHH,InDevSurfObj, InMachineDevObj, InFaceGearObj ) result(ans)  
  !  use TAN_NumericAlgebra
  !  implicit none
  !  real::theta1,InRR,InHH
  !  type(CubicSurf_TAN)::InDevSurfObj
  !  type(FaceMachineDev_TAN):: InMachineDevObj
  !  type(FaceGear_Tan):: InFaceGearObj
  !  real,allocatable::Vec(:),NVec(:)
  !  real,allocatable::V12Matrix(:,:)
  !  !申请内存空间存放点向量和法向量
  !  allocate(Vec(3),NVec(3))
  !  allocate(V12Matrix(3,4))
  !  !!计算法向量和点向量
  !  call InDevSurfObj%CalPoint(InRR,InHH,Vec)
  !  call InDevSurfObj%CalNormal(InRR,InHH,NVec)
  !  call GenV12InS2FaceToothCorrectMatrixByObj_TAN(theta1, InFaceGearObj, InMachineDevObj,V12Matrix)
  !  call CalMatrixMultiVector_Tan(V12Matrix(1:3,1:3),Vec,Vec)
  !  Vec=Vec+V12Matrix(1:3,4)
  !  ans=FCalDotProduct_Tan(NVec,Vec)
  !  !释放内存
  !  deallocate(Vec,NVec)
  !  deallocate(V12Matrix)
  !  return
  !  end function MesheEquFaceToothCorrect
  !  !计算反求渐开线Z坐标
  !  real function GetInvSurfByFaceToothCorrectZ_TAN(theta1,InRR,InHH,InDevSurfObj, InMachineDevObj, InFaceGearObj) result(OutZ)
  !  IMPLICIT NONE
  !  type(CubicSurf_TAN), INTENT(IN) :: InDevSurfObj
  !  TYPE(FaceMachineDev_TAN), INTENT(IN) :: InMachineDevObj
  !  TYPE(FaceGear_Tan), INTENT(IN) :: InFaceGearObj
  !  REAL,INTENT(IN) :: theta1,InRR,InHH
  !  REAL,allocatable :: Vec(:)  ! 三维向量
  !  ! 局部变量
  !  REAL :: ThetaCX, CUY, CUZ, betaCorrect
  !  REAL :: i21, beta, FaceGearRMean
  !  REAL :: cbt, sbt, ci1, si1, ct, st
  !  REAL :: temp1, temp2, temp3
  !  allocate(Vec(3))
  !  call InDevSurfObj%CalPoint(InRR,InHH,Vec)
  !  ! 从派生类型中提取参数
  !  ThetaCX = InMachineDevObj%ThetaCX
  !  CUY = InMachineDevObj%CUY
  !  CUZ = InMachineDevObj%CUZ
  !  betaCorrect = InMachineDevObj%betaCorrect
  !  i21 = InFaceGearObj%i21
  !  beta = InFaceGearObj%beta
  !  FaceGearRMean = InFaceGearObj%RMean
  !  ! 预计算常用三角函数值
  !  cbt = COS(beta + betaCorrect)
  !  sbt = SIN(beta + betaCorrect)
  !  ci1 = COS(i21 * theta1)
  !  si1 = SIN(i21 * theta1)
  !  ct = COS(ThetaCX)
  !  st = SIN(ThetaCX)
  !  ! 计算表达式各部分
  !  temp1 = CUZ + FaceGearRMean - cbt * Vec(3) + sbt * (-ci1 * Vec(1) + Vec(2) * si1)
  !  temp2 = CUY - ci1 * Vec(2) - Vec(1) * si1
  !  ! 最终结果计算
  !  OutZ = -ct * temp1 + temp2 * st
  !  deallocate(Vec)
  !  return
  !  end function GetInvSurfByFaceToothCorrectZ_TAN
  !  !基于theta1,InRR,InHH的反求渐开线齿面方程
  !  subroutine CalInvSurfByFaceToothCorrect1Point_Tan(theta1,InRR,InHH,InDevSurfObj, InMachineDevObj, InFaceGearObj, ResultVec)    
  !  implicit none
  !  real,INTENT(IN) :: theta1,InRR,InHH
  !  type(CubicSurf_TAN) :: InDevSurfObj
  !  TYPE(FaceMachineDev_TAN):: InMachineDevObj
  !  TYPE(FaceGear_Tan) :: InFaceGearObj
  !  REAL:: ResultVec(3)
  !  real,allocatable::Vec(:)    
  !  REAL:: t1,ct1,st1,cth,sth,cb,ci1,si1
  !  allocate(Vec(3))
  !  call InDevSurfObj%CalPoint(InRR,InHH,Vec)
  !  t1 = InFaceGearObj%i21*theta1
  !  ct1 = COS(theta1)
  !  st1 = SIN(theta1)
  !  cth = COS(InMachineDevObj%ThetaCX)
  !  sth = SIN(InMachineDevObj%ThetaCX)
  !  cb = COS(InFaceGearObj%beta+InMachineDevObj%betaCorrect)
  !  ci1 = COS(t1)
  !  si1 = SIN(t1)
  !  ResultVec(1) = -ct1*(InMachineDevObj%CUX+Vec(3)*SIN(InFaceGearObj%beta+InMachineDevObj%betaCorrect)+cb*(-ci1*Vec(1)+Vec(2)*si1))+st1*(cth*(-InMachineDevObj%CUY+ci1*Vec(2)+Vec(1)*si1)-(InFaceGearObj%RMean+InMachineDevObj%CUZ-cb*Vec(3)+SIN(InFaceGearObj%beta+InMachineDevObj%betaCorrect)*(-ci1*Vec(1)+Vec(2)*si1))*sth)
  !  ResultVec(2) = st1*(InMachineDevObj%CUX+Vec(3)*SIN(InFaceGearObj%beta+InMachineDevObj%betaCorrect)+cb*(-ci1*Vec(1)+Vec(2)*si1))+ct1*(cth*(-InMachineDevObj%CUY+ci1*Vec(2)+Vec(1)*si1)-(InFaceGearObj%RMean+InMachineDevObj%CUZ-cb*Vec(3)+SIN(InFaceGearObj%beta+InMachineDevObj%betaCorrect)*(-ci1*Vec(1)+Vec(2)*si1))*sth)
  !  ResultVec(3) = -cth*(InFaceGearObj%RMean+InMachineDevObj%CUZ-cb*Vec(3)+SIN(InFaceGearObj%beta+InMachineDevObj%betaCorrect)*(-ci1*Vec(1)+Vec(2)*si1))+(InMachineDevObj%CUY-ci1*Vec(2)-Vec(1)*si1)*sth
  !  deallocate(Vec)
  !  end subroutine CalInvSurfByFaceToothCorrect1Point_Tan
  !  
  !  !构建辅助函数以求解theta1和RR
  !  real function AuxiliaryCalTheta1AndRR_TAN(InVarList, InFFuncObjPrtList) result(ans)
  !  implicit none
  !  real :: InVarList(:)!对应theta1和RR
  !  type(c_ptr),optional:: InFFuncObjPrtList(:)
  !  real::Equ1,Equ2
  !  real,pointer::tmpHH
  !  type(CubicSurf_TAN),pointer::tmpDevSurfObj
  !  type(FaceMachineDev_TAN),pointer:: tmpMachineDevObj
  !  type(FaceGear_Tan),pointer:: tmpFaceGearObj
  !  real,pointer::tmpZ
  !  call c_f_pointer(InFFuncObjPrtList(1), tmpHH)
  !  call c_f_pointer(InFFuncObjPrtList(2), tmpDevSurfObj)
  !  call c_f_pointer(InFFuncObjPrtList(3), tmpMachineDevObj)
  !  call c_f_pointer(InFFuncObjPrtList(4), tmpFaceGearObj)
  !  call c_f_pointer(InFFuncObjPrtList(5), tmpZ)
  !  Equ1=MesheEquFaceToothCorrect(InVarList(1),InVarList(2),tmpHH,tmpDevSurfObj, tmpMachineDevObj, tmpFaceGearObj )
  !  Equ2=GetInvSurfByFaceToothCorrectZ_TAN(InVarList(1),InVarList(2),tmpHH,tmpDevSurfObj, tmpMachineDevObj, tmpFaceGearObj )-tmpZ
  !  ans=Equ1*Equ1+Equ2*Equ2
  !  return
  !  end function AuxiliaryCalTheta1AndRR_TAN
  !  !基于最优化方法，根据误差曲面和机床反调量，反求渐开线齿轮的theta1和RR
  !  subroutine CalTheta1AndRRByFaceToothCorrect_TAN(InInitialTheta1RR,InHH,InInvZ,InDevSurfObj, InMachineDevObj, InFaceGearObj,OutTheta1RR)
  !  use TAN_NumericOptimization
  !  implicit none
  !  real::InInitialTheta1RR(2)!输入输出参数，输入为初值
  !  real,target::InHH,InInvZ
  !  type(CubicSurf_TAN),target::InDevSurfObj
  !  type(FaceMachineDev_TAN),target:: InMachineDevObj
  !  type(FaceGear_Tan),target:: InFaceGearObj
  !  type(c_ptr),allocatable,target:: pTmpFFuncObjPrtList(:)
  !  real::OutTheta1RR(2)
  !  real,allocatable::pTmpVarList(:)    
  !  allocate(pTmpVarList(2))
  !  pTmpVarList(1:2)=InInitialTheta1RR(1:2)
  !  allocate(pTmpFFuncObjPrtList(5))
  !  pTmpFFuncObjPrtList(1)=c_loc(InHH)
  !  pTmpFFuncObjPrtList(2)=c_loc(InDevSurfObj)
  !  pTmpFFuncObjPrtList(3)=c_loc(InMachineDevObj)
  !  pTmpFFuncObjPrtList(4)=c_loc(InFaceGearObj)
  !  pTmpFFuncObjPrtList(5)=c_loc(InInvZ)
  !  OutTheta1RR(1)=FindMinValueWithoutConstrain_Tan(AuxiliaryCalTheta1AndRR_TAN,pTmpVarList,pTmpFFuncObjPrtList)
  !  OutTheta1RR(1:2)=pTmpVarList(1:2)
  !  deallocate(pTmpVarList)
  !  deallocate(pTmpFFuncObjPrtList)
  !  return
  !  end subroutine CalTheta1AndRRByFaceToothCorrect_TAN
  !  !构建辅助函数以求解对应渐开线坐标的theta1、RR和HH
  !  real function AuxiliaryCalTheta1RRHHByInvRRAndZ_TAN(InVarList, InFFuncObjPrtList) result(ans)
  !  implicit none
  !  real :: InVarList(:)!对应theta1和RR
  !  type(c_ptr),optional:: InFFuncObjPrtList(:)
  !  real::Equ1,Equ2,Equ3
  !  real,pointer::tmpInvRR
  !  type(CubicSurf_TAN),pointer::tmpDevSurfObj
  !  type(FaceMachineDev_TAN),pointer:: tmpMachineDevObj
  !  type(FaceGear_Tan),pointer:: tmpFaceGearObj
  !  real,pointer::tmpZ
  !  real,allocatable::tmpInvPoint(:)
  !  call c_f_pointer(InFFuncObjPrtList(1), tmpInvRR)
  !  call c_f_pointer(InFFuncObjPrtList(2), tmpDevSurfObj)
  !  call c_f_pointer(InFFuncObjPrtList(3), tmpMachineDevObj)
  !  call c_f_pointer(InFFuncObjPrtList(4), tmpFaceGearObj)
  !  call c_f_pointer(InFFuncObjPrtList(5), tmpZ)
  !  allocate(tmpInvPoint(3))
  !  call CalInvSurfByFaceToothCorrect1Point_Tan(InVarList(1),InVarList(2),InVarList(3),tmpDevSurfObj, tmpMachineDevObj, tmpFaceGearObj ,tmpInvPoint)
  !  Equ1=tmpInvPoint(1)**2+tmpInvPoint(2)**2-(tmpInvRR**2)
  !  Equ2=tmpInvPoint(3)-tmpZ
  !  Equ3=MesheEquFaceToothCorrect(InVarList(1),InVarList(2),InVarList(3),tmpDevSurfObj, tmpMachineDevObj, tmpFaceGearObj )
  !  ans=Equ1*Equ1+Equ2*Equ2+Equ3*Equ3
  !  deallocate(tmpInvPoint)
  !  return
  !  end function AuxiliaryCalTheta1RRHHByInvRRAndZ_TAN
  !  !基于最优化方法，根据误差曲面和机床反调量，由渐开线半径Z坐标,反求渐开线齿轮的theta1和RR
  !  subroutine CalTheta1AndRRHHByFaceToothCorrect_TAN(InInitialTheta1RR,InInvR,InInvZ,InDevSurfObj, InMachineDevObj, InFaceGearObj,OutTheta1RR)
  !  use TAN_NumericOptimization
  !  implicit none
  !  real::InInitialTheta1RR(3)!输入输出参数，输入为初值
  !  real,target::InInvR,InInvZ
  !  type(CubicSurf_TAN),target::InDevSurfObj
  !  type(FaceMachineDev_TAN),target:: InMachineDevObj
  !  type(FaceGear_Tan),target:: InFaceGearObj
  !  type(c_ptr),allocatable,target:: pTmpFFuncObjPrtList(:)
  !  real::OutTheta1RR(3)
  !  real,allocatable::pTmpVarList(:)    
  !  allocate(pTmpVarList(3))
  !  pTmpVarList(1:3)=InInitialTheta1RR(1:3)
  !  allocate(pTmpFFuncObjPrtList(5))
  !  pTmpFFuncObjPrtList(1)=c_loc(InInvR)
  !  pTmpFFuncObjPrtList(2)=c_loc(InDevSurfObj)
  !  pTmpFFuncObjPrtList(3)=c_loc(InMachineDevObj)
  !  pTmpFFuncObjPrtList(4)=c_loc(InFaceGearObj)
  !  pTmpFFuncObjPrtList(5)=c_loc(InInvZ)
  !  OutTheta1RR(1)=FindMinValueWithoutConstrain_Tan(AuxiliaryCalTheta1RRHHByInvRRAndZ_TAN,pTmpVarList,pTmpFFuncObjPrtList)
  !  OutTheta1RR(1:3)=pTmpVarList(1:3)
  !  deallocate(pTmpVarList)
  !  deallocate(pTmpFFuncObjPrtList)
  !  return
  !  end subroutine CalTheta1AndRRHHByFaceToothCorrect_TAN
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
    
    !输出克林贝格齿轮测量基本文件
    subroutine ExportKLGearMeasureBasicGeometryFile_TAN(InFaceGearObj,InFileName)
    use TAN_BasicFunction
    implicit none
    type(FaceGear_TAN),intent(in)::InFaceGearObj
    character(len=*),intent(in)::InFileName
        open(unit=510,file=InFileName,status='replace',ENCODING='UTF-8')
        WRITE(510,*) 'GLEASON  EINGABESCHNITTSTELLE'
        WRITE(510,*) 'S10C.66.1020-508'
        WRITE(510,*) 'DATUM / ZEIT         :', trim(get_datetime_string())
        WRITE(510,*) ''
        WRITE(510,*) 'ZEICHNUNGSNUMMER     :         0'
        WRITE(510,*) 'Z嶩NEZAHL            :   ', num_to_str(NINT(InFaceGearObj%z2))!齿数
        WRITE(510,*)'MODUL (nur Info)     : ', num_to_str(NINT(InFaceGearObj%mmn))!模数（仅供参考）
        WRITE(510,*)'SPIRALWINKEL(- links): ', num_to_str(0.,4)!螺旋角（左旋）
        WRITE(510,*)'EINGRIFFSWINKEL KX   : ',num_to_str(abs(InFaceGearObj%alphan/degree),4)!齿轮轴向方向的啮合角（压力角）
        WRITE(510,*)'EINGRIFFSWINKEL KV   : ',num_to_str(abs(InFaceGearObj%alphan/degree),4)!分度圆处的啮合角（通常为标准 20°）
        WRITE(510,*)'KOPFKEGELWINKEL      : ',num_to_str(abs(InFaceGearObj%beta/degree),4)!顶锥角
        WRITE(510,*)'TEILKEGELWINKEL      : ',num_to_str(abs(InFaceGearObj%beta/degree),4)!分锥角
        WRITE(510,*)'FUSSKEGELWINKEL      : ',num_to_str(abs(InFaceGearObj%beta/degree),4)!根锥角
        WRITE(510,*)'KOPFKREISDURCHMESSER : ',num_to_str(abs(InFaceGearObj%RMax*2),4)!齿轮齿顶圆的直径（外径）
        WRITE(510,*)'KEGELKANTE INNEN     : ',num_to_str(abs(InFaceGearObj%RMin),4)!内锥距
        WRITE(510,*)'KEGELKANTE AUSSEN    : ',num_to_str(abs(InFaceGearObj%RMax),4)!外锥距 
        WRITE(510,*)'TEILKSP BIS X-PKT    : ',num_to_str(abs(0.),4)!分度点（节圆）到参考点 X 的距离
        WRITE(510,*)'KOPFKSP BIS X-PKT    : ',num_to_str(abs(0.),4)!齿顶圆位置到参考点 X 的距离
        WRITE(510,*)'FUSSKSP BIS X-PKT    : ',num_to_str(abs(0.),4)!齿根圆位置到参考点 X 的距离
        WRITE(510,*)'ZAHNGESAMTH橦E       : ',num_to_str(abs(InFaceGearObj%HMax-InFaceGearObj%HMin),4)!分度点（节圆）到参考点 X 的距离
        close(510)
        !deallocate(tmpVec)
        return
    end subroutine ExportKLGearMeasureBasicGeometryFile_TAN


    
    
    
    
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
    !导入克林贝格齿轮测量偏差文件,不直接输出齿面
    !OutErrorNotation=1,测量文件点数与输入点数不符
    subroutine ImportKLGearMeasurePointCloudFileObj_TAN(InFileName,InWidthCount,InHeightCount,OutDevVector,OutErrorNotation,OutOptDevSurf)
        use TAN_ImportData
        use TAN_BasicFunction
        implicit none
        character(len=*),intent(in)::InFileName
        real,allocatable::OutDevVector(:)
        integer,parameter::tmpOpenFileIndexNum=511
        integer::InWidthCount,InHeightCount
        integer::iUnit,i,j,iCount,jCount
        integer::TotalPointCount
        integer::OutErrorNotation
        type(CubicSurf_TAN),optional::OutOptDevSurf
        character(len=256)::tmpReadLine
        real,allocatable::pTmpReadTable(:,:,:),pTmpDevSurfTable(:,:,:),pTmpRList(:),pTmpHList(:),pTmpVector(:)
        integer::iIndex,jInDex
        real::a1,a2,a3,a4,a5,a6,a7
        real :: tmpR,tmpH
        if(allocated(OutDevVector)) then
            deallocate(OutDevVector)
        end if
        !进行文本读取
        open (UNIT=tmpOpenFileIndexNum,FILE=InFileName,FORM='FORMATTED')
        OutErrorNotation=0
        TotalPointCount=CalDatFileRowNumByIndex(tmpOpenFileIndexNum)
        TotalPointCount=TotalPointCount-8
        if((InWidthCount*InHeightCount).ne.(TotalPointCount)) then
            OutErrorNotation=1
            close(tmpOpenFileIndexNum)
            return
        end if
        allocate(OutDevVector(TotalPointCount))        
        allocate(pTmpReadTable(7,InWidthCount,InHeightCount))
        do i=1,8
            read(tmpOpenFileIndexNum,*)
        end do        
        pTmpReadTable=0d0
        !pTmpReadTable(i,InHeightCount-j+1)
        do i=1,InWidthCount
            do j=1,InHeightCount
                !read(tmpOpenFileIndexNum, *) iIndex, jInDex,a1,a2,a3,a4,a5,a6,a7
                read(tmpOpenFileIndexNum, *) iIndex, jInDex, pTmpReadTable(1,InWidthCount-i+1,j), pTmpReadTable(2,InWidthCount-i+1,j), pTmpReadTable(3,InWidthCount-i+1,j), pTmpReadTable(4,InWidthCount-i+1,j), pTmpReadTable(5,InWidthCount-i+1,j),pTmpReadTable(6,InWidthCount-i+1,j), pTmpReadTable(7,InWidthCount-i+1,j)
                !read(trim(tmpReadLine), *) pTmpReadTable(i,InHeightCount-j+1)
            end do
        end do
        do i=1,InWidthCount
            do j=1,InHeightCount
                OutDevVector(j+(i-1)*InHeightCount)=pTmpReadTable(7,i,j)
            end do
        end do
        if(present(OutOptDevSurf)) then
            allocate(pTmpDevSurfTable(3,InWidthCount,InHeightCount))
            allocate(pTmpRList(InWidthCount))
            allocate(pTmpHList(InHeightCount))
            allocate(pTmpVector(6))
            pTmpRList(1)=sqrt(pTmpReadTable(1,1,1)**2+pTmpReadTable(2,1,1)**2)
            pTmpHList(1)=pTmpReadTable(3,1,1)
            pTmpRList(InWidthCount)=sqrt(pTmpReadTable(1,1,1)**2+pTmpReadTable(2,1,1)**2)
            pTmpHList(InHeightCount)=pTmpReadTable(3,1,1)
            do i=1,InWidthCount
                do j=1,InHeightCount
                    !进行坐标变换，将测量坐标转换到理论坐标系
                    pTmpVector=-pTmpReadTable([2,1,3,5,4,6],i,j)
                    pTmpDevSurfTable(1:3,i,j)=pTmpReadTable(7,i,j)*pTmpVector(4:6)+pTmpVector(1:3)                
                    !!TmpPointDevTable(1:3,i,j)=InBarDevList(k)*InFaceGearObj%MeasurePointTable(4:6,i,j)+InFaceGearObj%MeasurePointTable(1:3,i,j)                
                    tmpR=sqrt(pTmpVector(1)**2+pTmpVector(2)**2)
                    tmpH=pTmpVector(3)
                    if(tmpR < pTmpRList(1)) then
                        pTmpRList(1)=tmpR
                    end if
                    if(tmpR > pTmpRList(InWidthCount)) then
                        pTmpRList(InWidthCount)=tmpR
                    end if
                    if(tmpH < pTmpHList(1)) then
                        pTmpHList(1)=tmpH
                    end if
                    if(tmpH > pTmpHList(InHeightCount)) then
                        pTmpHList(InHeightCount)=tmpH
                    end if
                end do
            end do
            call BuildArithmeticList_Tan(pTmpRList(1),pTmpRList(InWidthCount),pTmpRList)
            call BuildArithmeticList_Tan(pTmpHList(1),pTmpHList(InHeightCount),pTmpHList)
            !生成差曲面对象
            call BuildCubicSurfObject_Tan(pTmpRList,pTmpHList,pTmpDevSurfTable,OutOptDevSurf)
            deallocate(pTmpDevSurfTable)
            deallocate(pTmpRList)
            deallocate(pTmpHList)
            deallocate(pTmpVector)            
        end if
        !生成差曲面        
        deallocate(pTmpReadTable)
        close(tmpOpenFileIndexNum)
        return
    end subroutine
    !生成修形状齿面克林贝格测量点
    subroutine GenAndExportKLGearMeasurePointCloudFileForModify_TAN(InDeltaRIn,InDeltaROut,InHDeltaGen,InHDeltaDing,InB1,InH1,InB2,InH2,InRCount,InHCount, InFaceGearObj,InFileName)
        use TAN_BasicFunction
        use TAN_GeometryLine
        implicit none
        real::InDeltaRIn,InDeltaROut,InHDeltaGen,InHDeltaDing,InB1,InH1,InB2,InH2
        integer::InRCount,InHCount
        type(FaceGear_TAN)::InFaceGearObj
        character(len=*),intent(in)::InFileName
        real,allocatable::pTmpRHTable(:,:,:),pTmpMeasureSurf(:,:,:)
        call GenInterpDevMeasureRH_TAN(InDeltaRIn,InDeltaROut,InHDeltaGen,InHDeltaDing,InB1,InH1,InB2,InH2,InRCount,InHCount,InFaceGearObj,pTmpRHTable,1)
        call GenModifyFaceSurfByRH_Tan(pTmpRHTable,InFaceGearObj,OutOptPointTable=pTmpMeasureSurf,InOptIsExportNormal=1)
        call ExportKLGearMeasurePointCloudFile_TAN(pTmpMeasureSurf,InFileName)        
        deallocate(pTmpRHTable)
        deallocate(pTmpMeasureSurf)
        return
    end subroutine GenAndExportKLGearMeasurePointCloudFileForModify_TAN
    
    !过渡曲线对应mathematica的TestTransitionLineTheta1
    !求解过渡曲线的辅助函数
    !InVarList(1),theta1
    real function AuxiliaryGenTransitionCurve_TAN(InVarList, InFFuncObjPrtList) result(ans)
        implicit none
        real :: InVarList(:)!
        type(c_ptr),optional:: InFFuncObjPrtList(:)
        type(FaceGear_TAN),pointer::FaceObjPtr
        real,pointer::InvT,TmpFaceR
        call c_f_pointer(InFFuncObjPrtList(1), FaceObjPtr)
        call c_f_pointer(InFFuncObjPrtList(2), InvT)
        call c_f_pointer(InFFuncObjPrtList(3), TmpFaceR)
        ! 求解过渡曲线的辅助函数
        ! Additional code goes here to implement the function logic
        ans=FaceGearREquForInterp(FaceObjPtr,InVarList(1),InvT) -TmpFaceR        
        return
    end function AuxiliaryGenTransitionCurve_TAN
    !生成过渡曲线
    !生成过渡曲线,TestTransitionLine,TestTransitionLine
    subroutine GenTransitionCurvePoint_TAN(InFaceGearObj,OutCurvePointList,OutOptRList)
        use TAN_BasicFunction
        use TAN_NumericSolveEqu
        implicit none
        type(FaceGear_TAN),intent(in),target::InFaceGearObj
        real :: OutCurvePointList(:,:)
        real,optional,target::OutOptRList(:)
        real,allocatable,target::pTmpRList(:)
        type(c_ptr),allocatable:: pTmpFFuncObjPrtList(:)
        integer :: i, pointCount
        real,allocatable::pTmpTheta1(:)
        real,target::tmpTheta1,tmpThetaG
        pointCount=size(OutCurvePointList,2)
        allocate(pTmpFFuncObjPrtList(3))
        allocate(pTmpTheta1(2))
        !通过解方程求得theta1
        tmpThetaG=InFaceGearObj%InvGearPtr%TipTheta1
        pTmpTheta1(1)=InFaceGearObj%SideNotation*0.3
        pTmpFFuncObjPrtList(1)=c_loc(InFaceGearObj)
        pTmpFFuncObjPrtList(2)=c_loc(tmpThetaG)
        if(present(OutOptRList)) then
            call BuildArithmeticList_Tan(InFaceGearObj%RMin,InFaceGearObj%RMax,OutOptRList)
            do i=1,pointCount
                pTmpFFuncObjPrtList(3)=c_loc(OutOptRList(i))
                call FindScalarEquRootByIteration_Tan(AuxiliaryGenTransitionCurve_TAN,pTmpTheta1,pTmpFFuncObjPrtList)
                call ExplicitFaceGearSurfForInterp(InFaceGearObj,pTmpTheta1(1),tmpThetaG, OutCurvePointList(:,i))
            end do            
        else
            allocate(pTmpRList(pointCount))
            call BuildArithmeticList_Tan(InFaceGearObj%RMin,InFaceGearObj%RMax,pTmpRList)
            do i=1,pointCount
                pTmpFFuncObjPrtList(3)=c_loc(pTmpRList(i))
                call FindScalarEquRootByIteration_Tan(AuxiliaryGenTransitionCurve_TAN,pTmpTheta1,pTmpFFuncObjPrtList)
                call ExplicitFaceGearSurfForInterp(InFaceGearObj,pTmpTheta1(1),tmpThetaG, OutCurvePointList(:,i))
            end do
            deallocate(pTmpRList)
        end if
        deallocate(pTmpTheta1)
        deallocate(pTmpFFuncObjPrtList)
        return
    end subroutine GenTransitionCurvePoint_TAN
    !生成过渡曲线
    subroutine GenTransitionCurve_TAN(InFaceGearObj,InPointCount,OutCurve,OutOptRHCurve) 
        implicit none
        type(FaceGear_TAN),intent(in)::InFaceGearObj
        type(Spline_Tan)::OutCurve
        type(Spline_Tan),optional::OutOptRHCurve
        integer::InPointCount
        real,allocatable::pTmpCurvePointList(:,:),pTmpRList(:)
        allocate(pTmpCurvePointList(3,InPointCount))
        allocate(pTmpRList(InPointCount))
        call GenTransitionCurvePoint_TAN(InFaceGearObj,pTmpCurvePointList,pTmpRList)
        call BuildCubicSplineObject_Tan(pTmpRList,pTmpCurvePointList,OutCurve)      
        if(present(OutOptRHCurve)) then
            call BuildCubicSplineObject_Tan(pTmpRList,pTmpCurvePointList(3:3,:),OutOptRHCurve)        
        end if        
        deallocate(pTmpRList)
        deallocate(pTmpCurvePointList)        
        return
    end subroutine GenTransitionCurve_TAN

    !过渡曲面点
    ! Ftheta1ByFaceHForTransitionSurf第一个解,已验证
    function Ftheta1ByFaceHForTransitionSurfSolve1(InHH, h, beta, x, y) result(theta)
        implicit none
        real, intent(in) :: x, y, h, beta, InHH
        real :: theta
        real :: sin_beta, cos_beta, csc_beta, cot_beta
        real :: term1, term2, sqrt_term, denominator    
        ! 计算三角函数
        sin_beta = sin(beta)
        cos_beta = cos(beta)
        csc_beta = 1.0_8 / sin_beta
        cot_beta = cos_beta / sin_beta
        sqrt_term = y**2 * (x**2 + y**2 - (h * cot_beta - InHH * csc_beta)**2) * sin_beta**4
        sqrt_term = sqrt(sqrt_term)    
        ! 计算分母
        denominator = x**2 + y**2
        ! 计算ArcTan的第一个参数
        term1 = -csc_beta * (InHH * x - h * x * cos_beta + csc_beta * sqrt_term) / denominator
        term2 = csc_beta * (y**2 * (InHH - h * cos_beta) - x * csc_beta * sqrt_term) / (y * denominator)    
        ! 计算反正切（注意Fortran的ATAN2参数顺序是y, x）
        theta = ATAN2(term2, term1)
        return
    end function Ftheta1ByFaceHForTransitionSurfSolve1
    ! Ftheta1ByFaceHForTransitionSurf第二个解,已验
    function Ftheta1ByFaceHForTransitionSurfSolve2(InHH,h, beta, x, y) result(theta)
        real, intent(in) :: x, y, h, beta, InHH
        real :: theta        
        real :: sin_beta, cos_beta, csc_beta, cot_beta
        real :: h_cot_beta, InHH_csc_beta, denom, sqrt_arg
        real :: sqrt_term, x_arg, y_arg
        ! 1. 计算基本三角函数
        sin_beta = sin(beta)
        cos_beta = cos(beta)
        ! 计算余割和余切
        csc_beta = 1.0d0 / sin_beta
        cot_beta = cos_beta / sin_beta        
        ! 2. 计算常用组合项
        h_cot_beta = h * cot_beta
        InHH_csc_beta = InHH * csc_beta        
        ! 3. 计算平方根内的参数
        ! 原始Mathematica表达式: y^2 (x^2+y^2-(h Cot[beta]-InHH Csc[beta])^2) Sin[beta]^4
        sqrt_arg = y**2 * (x**2 + y**2 - (h_cot_beta - InHH_csc_beta)**2) * sin_beta**4        
        sqrt_term = sqrt(sqrt_arg)
        ! 4. 计算公共分母
        denom = x**2 + y**2
        ! 5. 计算ArcTan的第一个参数 (x分量)
        ! 原始Mathematica表达式: (h x Cot[beta]+Csc[beta] (-InHH x+Csc[beta] Sqrt[...]))/(x^2+y^2)
        x_arg = (h * x * cot_beta + csc_beta * (-InHH * x + csc_beta * sqrt_term)) / denom        
        ! 6. 计算ArcTan的第二个参数 (y分量)
        ! 原始Mathematica表达式: (Csc[beta] (y^2 (InHH-h Cos[beta])+x Csc[beta] Sqrt[...]))/(y (x^2+y^2))
        y_arg = csc_beta * (y**2 * (InHH - h * cos_beta) + x * csc_beta * sqrt_term) / (y * denom)        
        ! 7. 计算反正切值
        ! Fortran的ATAN2参数顺序是(y, x)，对应Mathematica的ArcTan[x, y]
        theta = ATAN2(y_arg, x_arg)
        return
    end function Ftheta1ByFaceHForTransitionSurfSolve2
    !
    real function Ftheta1ByFaceHForTransitionSurfSolve(InHH,h, beta, x, y,InSideNotation) result(ans)
        implicit none
        real, intent(in) :: x, y, h, beta, InHH
        integer::InSideNotation
        ans=Ftheta1ByFaceHForTransitionSurfSolve1(InHH, h, beta, x, y) !不管怎样都只用第一个解
        !if(InSideNotation==1) then
        !    ans=Ftheta1ByFaceHForTransitionSurfSolve1(InHH, h, beta, x, y) 
        !else
        !    ans=Ftheta1ByFaceHForTransitionSurfSolve2(InHH, h, beta, x, y) 
        !end if
        return
    end function Ftheta1ByFaceHForTransitionSurfSolve
    
    !半径方程，FaceGearSurfForInterpForTransitionLineR,已经验证
    function FaceGearSurfForInterpForTransitionLineR(theta1, h, beta, x, y) result(sqrt_val)
        implicit none
        real, intent(in) :: x, y, h, beta, theta1
        real :: sqrt_val    
        real :: sin_beta, cos_beta, sin_theta1, cos_theta1
        real :: inner_expr    
        ! 计算三角函数
        sin_beta = sin(beta)
        cos_beta = cos(beta)
        sin_theta1 = sin(theta1)
        cos_theta1 = cos(theta1)    
        ! 直接计算完整的平方根内表达式
        inner_expr = (y**2 + x**2 * cos_beta**2) * cos_theta1**2 + &
                     h**2 * sin_beta**2 - &
                     2.0d0 * h * y * cos_beta * sin_beta * sin_theta1 + &
                     (x**2 + y**2 * cos_beta**2) * sin_theta1**2 + &
                     2.0d0 * x * cos_theta1 * sin_beta * &
                     (h * cos_beta + y * sin_beta * sin_theta1)    
        ! 计算平方根
        sqrt_val = sqrt(inner_expr)
        return
    end function FaceGearSurfForInterpForTransitionLineR
    !求过渡曲面点的辅助函数，FaceGearTransitionSurfhEqu
    real function AuxiliaryFaceGearTransitionSurfhEqu(InVarList, InFFuncObjPrtList) result(ans)
        implicit none
        real::InVarList(:)
        type(c_ptr),optional:: InFFuncObjPrtList(:)
        real,pointer::Tmpbeta,tmpX,tmpY,tmpHH,tmpRR
        integer,pointer::tmpSideNotation
        real::tmpTheta1
        call c_f_pointer(InFFuncObjPrtList(1), Tmpbeta)
        call c_f_pointer(InFFuncObjPrtList(2), tmpX)
        call c_f_pointer(InFFuncObjPrtList(3), tmpY)
        call c_f_pointer(InFFuncObjPrtList(4), tmpHH)
        call c_f_pointer(InFFuncObjPrtList(5), tmpRR)
        call c_f_pointer(InFFuncObjPrtList(6), tmpSideNotation)
        tmpTheta1=Ftheta1ByFaceHForTransitionSurfSolve(tmpHH, InVarList(1), tmpbeta, tmpX, tmpY,tmpSideNotation)!注意，这里可能针对不同面要选择Ftheta1ByFaceHForTransitionSurfSolve1或Ftheta1ByFaceHForTransitionSurfSolve2函数。经检验，只有Ftheta1ByFaceHForTransitionSurfSolve1符合要求
        ans=FaceGearSurfForInterpForTransitionLineR(tmpTheta1, InVarList(1), tmpbeta, tmpX, tmpY)-tmpRR   
        return
    end function AuxiliaryFaceGearTransitionSurfhEqu
    !在过渡曲面区根据RH求Theta1和h，FaceGearTransitionSurfForRH
    subroutine FaceGearGetTheta1AndhbyRH(this,InRR, InHH,OutTheta1,Outh)
        use TAN_NumericSolveEqu
        implicit none
        type(FaceGear_TAN),intent(in),target::this
        real,target::InRR, InHH
        real::OutTheta1,Outh
        type(c_ptr),allocatable:: pTmpFFuncObjPrtList(:)
        real::TmpTheta1
        real,allocatable::pTmphList(:)
        allocate(pTmpFFuncObjPrtList(6))
        pTmpFFuncObjPrtList(1)=c_loc(this%beta)
        pTmpFFuncObjPrtList(2)=c_loc(this%InvGearPtr%TipX)!x
        pTmpFFuncObjPrtList(3)=c_loc(this%InvGearPtr%TipY)!y
        pTmpFFuncObjPrtList(4)=c_loc(InHH)
        pTmpFFuncObjPrtList(5)=c_loc(InRR)
        pTmpFFuncObjPrtList(6)=c_loc(this%SideNotation)
        allocate(pTmphList(2))
        pTmphList(1)=InRR
        call  FindScalarEquRootByIteration_Tan(AuxiliaryFaceGearTransitionSurfhEqu,pTmphList,pTmpFFuncObjPrtList)
        OutTheta1=Ftheta1ByFaceHForTransitionSurfSolve(InHH, pTmphList(1), this%beta, this%InvGearPtr%TipX, this%InvGearPtr%TipY,this%SideNotation)!注意，这里可能针对不同面要选择Ftheta1ByFaceHForTransitionSurfSolve1或Ftheta1ByFaceHForTransitionSurfSolve2函数。经检验，只有Ftheta1ByFaceHForTransitionSurfSolve1符合要求
        Outh=pTmphList(1)
        !call FaceGearSurfForInterp(TmpTheta1,pTmphList(1),this%beta,this%i21, this%InvGearPtr%TipX, this%InvGearPtr%TipY,OutVector)        
        deallocate(pTmphList)
        deallocate(pTmpFFuncObjPrtList)
        return
    end subroutine FaceGearGetTheta1AndhbyRH
    !求过渡曲面点，FaceGearTransitionSurfForRH
    subroutine FaceGearTransitionSurfForRH(this,InRR, InHH,OutVector)
        use TAN_NumericSolveEqu
        implicit none
        type(FaceGear_TAN),intent(in),target::this
        real,target::InRR, InHH
        real::OutVector(:)
        real::TmpTheta1,Tmph
        call FaceGearGetTheta1AndhbyRH(this,InRR, InHH,TmpTheta1,Tmph)
        call FaceGearSurfForInterp(TmpTheta1,Tmph,this%beta,this%i21, this%InvGearPtr%TipX, this%InvGearPtr%TipY,OutVector)        
        !deallocate(pTmphList)
        !deallocate(pTmpFFuncObjPrtList)
        return
    end subroutine
    !!判定一个H是否在过渡区
    !logical IsPointInTheTransitionRegion(this,InRR,InHH) result(ans)
    !implicit none
    
    !求取啮合角度
    subroutine GetTheoryThetaG2RangeInterp_TAN(InFaceGearObj,OutOptThetaG2Range,OutOptWormZRange)
    use TAN_NumericOptimization
    implicit none
    type(FaceGear_TAN),target::InFaceGearObj
    real,optional::OutOptThetaG2Range(:)    
    real,optional::OutOptWormZRange(:)
    type(c_ptr),allocatable,target:: pTmpFFuncObjPrtList(:)
    real,allocatable::pTmpVarList(:),pTmpVector(:,:),pTmpMatrix(:,:)
    real::TmpThetaG2,Tmph,tmpT
    allocate(pTmpVarList(5))
    allocate(pTmpVector(4,2))
    allocate(pTmpMatrix(4,4))
    !啮合齿面点,最大齿面点
    call FaceGearTheta1AndTEquByRHForInterp(InFaceGearObj,InFaceGearObj%RMax,InFaceGearObj%HMax,tmpThetaG2,tmpT)    
    if(present(OutOptWormZRange)) then
        call ExplicitFaceGearSurfForInterp(InFaceGearObj,tmpThetaG2,tmpT, pTmpVector(:,2),1)
        call FaceGear_M02_Matrix(tmpThetaG2,InFaceGearObj%beta,InFaceGearObj%i21,pTmpMatrix)
        pTmpVector(:,1)=MatMul(pTmpMatrix,pTmpVector(:,2))
        pTmpVarList(3)=pTmpVector(2,1)
    end if
    pTmpVarList(1)=tmpThetaG2
    !第二个点
    !必定在过渡区
    call CalCubicSplineInterpVector_Tan(InFaceGearObj%RMin,InFaceGearObj%TransitionRHLineByR,pTmpVarList(5:5))
    call FaceGearGetTheta1AndhbyRH(InFaceGearObj,InFaceGearObj%RMin, pTmpVarList(5),TmpThetaG2,Tmph)
    if(present(OutOptWormZRange)) then
        call FaceGearSurfForInterp(TmpThetaG2,Tmph,InFaceGearObj%beta,InFaceGearObj%i21, InFaceGearObj%InvGearPtr%TipX, InFaceGearObj%InvGearPtr%TipY,pTmpVector(:,2))
        pTmpVector(:,1)=MatMul(pTmpMatrix,pTmpVector(:,2))
        pTmpVarList(4)=pTmpVector(2,1)
        OutOptWormZRange(1)=minval(pTmpVarList(3:4))
        OutOptWormZRange(2)=maxval(pTmpVarList(3:4))
    end if    
    pTmpVarList(2)=tmpThetaG2
    if(present(OutOptThetaG2Range)) then
        OutOptThetaG2Range(1)=minval(pTmpVarList(1:2))
        OutOptThetaG2Range(2)=maxval(pTmpVarList(1:2))
    end if
    deallocate(pTmpMatrix)
    deallocate(pTmpVector)
    deallocate(pTmpVarList)
    return
    end subroutine GetTheoryThetaG2RangeInterp_TAN
    !输出端面曲线集
    subroutine ExportFaceGearEndCurveSet(InFaceGearObj,InRowCount,InColCount,OutFileDirct)
    use TAN_BasicFunction
    use TAN_NumericAlgebra
        implicit none
        type(FaceGear_TAN),intent(in)::InFaceGearObj
        integer::InRowCount,InColCount
        character(len=*),intent(in)::OutFileDirct
        real,allocatable::pTmpCurveYZPointList(:,:,:),pTmpPoint3D(:),pTmpRList(:),pTmpHList(:),pTmpRHTable(:,:,:)
        integer::i,j
        real::tmpRotAng
        allocate(pTmpCurveYZPointList(2,InRowCount,InColCount))
        allocate(pTmpPoint3D(3))
        !allocate(pTmpRList(InRowCount))
        !allocate(pTmpHList(InColCount))
        tmpRotAng=sign(2*pi/2/InFaceGearObj%z2-abs(InFaceGearObj%ThetaGForFaceAddAngle),-InFaceGearObj%ThetaGForFaceAddAngle)
        call GenModifyFaceRHTable(InFaceGearObj%RMin,InFaceGearObj%RMax,InRowCount,InFaceGearObj%HMin,InFaceGearObj%HMax,InColCount,InFaceGearObj,pTmpRList,pTmpHList,pTmpRHTable,0)
        do i=1,InRowCount
            do j=1,InColCount
                call CalCubicSurfValueWithLinearExtend_Tan(pTmpRHTable(1,i,j),pTmpRHTable(2,i,j),InFaceGearObj%ModifySurf,pTmpPoint3D)
                call RotVectorByAxis_Tan(tmpRotAng,pTmpPoint3D,[0.0,0.0,1.0],pTmpPoint3D)
                pTmpCurveYZPointList(1:2,i,j)= pTmpPoint3D(2:3)
                
                !call InFaceGearObj%FaceGearTransitionSurfForRH(pTmpRList(j), pTmpHList(i),pTmpPoint3D)
                !pTmpCurveYZPointList(1,i,j)=pTmpPoint3D(2)
                !pTmpCurveYZPointList(2,i,j)=pTmpPoint3D(3)
            end do
        end do
        do i=1,InRowCount
            call ExportUGCurvePoint_Tan(pTmpCurveYZPointList(1:2,i,:),trim(OutFileDirct)//'FaceEndCurve'//trim(num_to_str(i))//'.dat')
        end do
        
        deallocate(pTmpPoint3D)
        deallocate(pTmpCurveYZPointList)
        deallocate(pTmpRList)
        deallocate(pTmpHList)
        
        return
    end subroutine ExportFaceGearEndCurveSet
    
    
    
    
end module TAN_FaceGear