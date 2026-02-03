module TAN_InvGear
    use iso_c_binding, only: c_ptr, c_f_pointer,c_loc
    use TAN_BasicCoef
    use TAN_CubicSpline
    use TAN_FaceCutPara
    implicit none
    
    ! Merged InvGear_Tan class combining Inv_Tan and TheoryModifyInv_Tan
    type::InvGear_Tan
        ! Properties from Inv_Tan
        real::rb
        real::InitialAngle!初始转角
        real::z1=23
        real::haX=1.25
        real::hfX=1
        real::ha1,hf1,dm1,da1,df1,rm1,ra1,rf1
        real::tInDf1,tInDm1,tInDa1
        real::gearSm  ! 更改：从 SemiToothThickness 改名为 gearSm
        integer::SideNotation=1!面标识,1对应正向加工面，-1对应负向加工面
        real::delta!齿轮节锥角 (moved from delta1 in FaceGear_Tan)
        real::mmn=4!模数
        real::alphan=25*Degree!压力角
        real::BB=25!齿宽
        
        ! 添加新的成员变量
        real::DeltaS=0.0!齿厚修正量
        real::ThetaG2AddAngle=0.0!ThetaG2附加转角
        type(FaceCutPara_Tan)::ModifyCutPara!渐开线的修形参数
        ! Properties from TheoryModifyInv_Tan
        type(Spline_Tan)::Curve!2维曲线
        !为了和过渡区对应，最低点参数
        real::TipTheta1,TipX,TipY!过渡区对应渐开线的转角参数和点
        real,pointer::Surf(:,:,:) => null()!该齿面是齿宽方向基准坐标为0
        integer::NormalPlus=1
        integer::CreatMethod=0
        
    contains
        procedure :: GetPoint => InvGear_GetPoint
        procedure :: DefinePara=>InvGear_DefinePara_Tan
        procedure :: GetModifyPoint => CalInvInSgXYForTheoryModifySimpleByObj_Tan
        procedure :: CalcPara=>InvGear_CalcPara_Tan
        procedure :: DeleteSpace=>InvGear_DeleteSpace_Tan
        procedure :: CreateSpace=>InvGear_CreateSpace_Tan
        ! 添加新的函数
        procedure :: GetToothThick => InvGear_GetToothThick_Tan
        procedure :: GetToothThickAngle => InvGear_GetToothThickAngle_Tan!半齿厚对应转角访问
        procedure :: SetToothThickCorrection => InvGear_SetToothThickCorrection_Tan!该边对应的半齿厚转角
        final :: InvGear_Destructor_Tan
    end type InvGear_Tan
    
    contains
    
    !===================================================================
    ! InvGear_Tan (merged class) member functions
    !===================================================================
    
    !InvGear_Tan成员函数
    subroutine InvGear_GetPoint(this,InVar,vec)
    implicit none
    class(InvGear_Tan) :: this
    real::InVar
    real :: vec(2)
    call CalInvWithAngle_Tan(InVar,this%rb,this%InitialAngle,vec)
    end subroutine InvGear_GetPoint
    
    !定义渐开线齿轮参数
    subroutine InvGear_DefinePara_Tan(this,InSideNotation,Inalphan,InMn,InZ1,InHaX,InHfX,InBB)
    implicit none
    class(InvGear_Tan)::this
    integer::InSideNotation
    real::Inalphan,InMn,InZ1,InHaX,InHfX,InBB
    this%SideNotation=InSideNotation
    this%alphan=InSideNotation*abs(Inalphan)
    this%mmn=InMn
    this%z1=InZ1
    this%haX=InHaX
    this%hfX=InHfX
    this%BB=InBB
    

    return
    end subroutine InvGear_DefinePara_Tan
    !第一部分，理论渐开线齿轮参数计算

    !计算渐开线相关参数
    subroutine InvGear_CalcPara_Tan(this,InZ2,InBeta)
    use TAN_GeometryCone,only:FGetPitchAng_TAN
    implicit none
    class(InvGear_Tan)::this
    real::InZ2
    real::InBeta
    
    ! 计算渐开线相关参数
    this%delta=FGetPitchAng_TAN(this%z1,InZ2,InBeta)!面齿轮节锥角,目前只适用于90度的情况
    this%ha1=this%haX*this%mmn
    this%hf1=this%hfX*this%mmn
    this%dm1=this%z1 * this%mmn
    this%da1=this%dm1+2*this%ha1
    this%df1=this%dm1-2*this%hf1
    this%rm1=this%dm1/2
    this%ra1=this%da1/2
    this%rf1=this%df1/2
    this%rb=this%dm1/2*COS(this%alphan)    
    ! 计算渐开线参数
    this%tInDf1=GetInvParaByRadius_Tan(this%rf1, this%SideNotation*0.1, this%rb)
    this%tInDm1=GetInvParaByRadius_Tan(this%rm1, this%SideNotation*0.1, this%rb)
    this%tInDa1=GetInvParaByRadius_Tan(this%ra1, this%SideNotation*0.1, this%rb)
    this%InitialAngle=IniRotFor_Tan(this%rm1,this%rb,this%SideNotation)
    
    ! 计算半齿厚 - 更改：使用 gearSm 替代 SemiToothThickness
    this%gearSm=pi*this%rm1/this%z1
    !初始化修形参数
    call this%ModifyCutPara%init(this%rm1)  ! Initialize theoretical cut parameters
    ! 计算半齿厚对应转角范围
    call this%SetToothThickCorrection(this%DeltaS)
    return
    end subroutine InvGear_CalcPara_Tan
    
    !获得齿厚 - 对应Mathematica的FGetToothThick函数
    real function InvGear_GetToothThick_Tan(this, InDeltaS) result(ToothThickness)
    implicit none
    class(InvGear_Tan), intent(in) :: this
    real, intent(in) :: InDeltaS
    
    ! 根据Mathematica代码: tmpThickness=InMn*Pi/2; tmpThickness=tmpThickness-InDeltaS;
    ToothThickness = this%mmn * PI / 2.0
    ToothThickness = ToothThickness - InDeltaS
    
    end function InvGear_GetToothThick_Tan
    
    !齿厚对应转角 - 对应Mathematica的FGetToothThickAngle函数  
    subroutine InvGear_GetToothThickAngle_Tan(this, InDeltaS, AngleRange)
    implicit none
    class(InvGear_Tan), intent(in) :: this
    real, intent(in) :: InDeltaS
    real, intent(out) :: AngleRange(2)
    real :: tmpThickness, tmpAngleRange
    
    ! 根据Mathematica代码计算齿厚
    tmpThickness = this%mmn * PI / 2.0
    tmpThickness = tmpThickness - InDeltaS
    
    ! 计算对应的转角范围
    tmpAngleRange = tmpThickness / (this%dm1 / 2.0)
    
    ! 返回角度范围 {-tmpAngleRange/2, tmpAngleRange/2}
    AngleRange(1) = -tmpAngleRange / 2.0
    AngleRange(2) = tmpAngleRange / 2.0
    
    end subroutine InvGear_GetToothThickAngle_Tan
    
    !设置齿厚修正和ThetaG2AddAngle - 根据SideNotation条件设置
    subroutine InvGear_SetToothThickCorrection_Tan(this, InDeltaS)
    implicit none
    class(InvGear_Tan), intent(inout) :: this
    real, intent(in) :: InDeltaS
    real :: AngleRange(2), tmpAngleRange
    
    ! 设置DeltaS
    this%DeltaS = InDeltaS
    
    ! 计算齿厚对应的转角范围
    call this%GetToothThickAngle(InDeltaS, AngleRange)
    tmpAngleRange = AngleRange(2) - AngleRange(1)  ! 总转角范围
    
    ! 根据SideNotation条件设置ThetaG2AddAngle
    if (this%SideNotation == 1) then
        ! 当SideNotation==1时，ThetaG2AddAngle=tmpAngleRange
        this%ThetaG2AddAngle = tmpAngleRange/2.0
    else
        ! 否则ThetaG2AddAngle=-tmpAngleRange/2
        this%ThetaG2AddAngle = -tmpAngleRange / 2.0
    end if
    
    end subroutine InvGear_SetToothThickCorrection_Tan
    
    !第二部分，理论渐开线齿廓曲面计算
    !删除理论修正渐开线齿轮空间
    subroutine InvGear_DeleteSpace_Tan(this)  
    implicit none
    class(InvGear_Tan)::this
    call DeleteCubicSplineSpace(this%Curve)   
    if (this%CreatMethod .EQ. 1) then
        if (associated(this%Surf)) then
            deallocate (this%Surf)
            this%Surf => null()
        end if
    end if
    this%CreatMethod=0
    return
    end subroutine InvGear_DeleteSpace_Tan
    
    !创建理论修正渐开线齿轮空间
    subroutine InvGear_CreateSpace_Tan(this,InToothHightCount,InToothWidthCount)  
    implicit none
    class(InvGear_Tan)::this
    integer::InToothHightCount,InToothWidthCount
    call this%DeleteSpace()
    allocate(this%Surf(3,InToothHightCount,InToothWidthCount))
    call CreatCubicSplineSpace_Tan(2,InToothHightCount,this%Curve)
    this%CreatMethod=1
    return
    end subroutine InvGear_CreateSpace_Tan
    
    !析构函数
    subroutine InvGear_Destructor_Tan(this)
    implicit none
    type(InvGear_Tan), intent(inout) :: this
    call this%DeleteSpace()
    end subroutine InvGear_Destructor_Tan
    
    !===================================================================
    ! Standalone utility functions
    !===================================================================
    
    !曲线方程
    subroutine CalInvWithAngle_Tan(InVar,rb, InitialAngle, vec)
    implicit none
    real :: rb, InitialAngle, InVar
    real :: vec(:)
    real :: diff, cos_diff, sin_diff
    diff = InitialAngle - InVar
    cos_diff = cos(diff)
    sin_diff = sin(diff)
    vec(1) = rb * (-cos_diff + InVar * sin_diff)
    vec(2) = -rb * (InVar * cos_diff + sin_diff)
    end subroutine CalInvWithAngle_Tan
    
    
    
    subroutine InvCurve_Tan(InVar,Inrb,OutCoor)
    implicit none
    real::InVar,Inrb,OutCoor(:)
    real::tmpcos,tmpsin
    tmpcos=COS(InVar)
    tmpsin=SIN(InVar)
    OutCoor(1)=-(Inrb*(Cos(InVar) + InVar*Sin(InVar)))
    OutCoor(2)=Inrb*(-(InVar*Cos(InVar)) + Sin(InVar))    
    OutCoor(3)=0
    OutCoor(4)=1
    return
    end subroutine
    subroutine InvSurf_Tan(InVar,InH,Inrb,OutCoor)
    implicit none
    real::InVar,Inrb,InH,OutCoor(:)
    call InvCurve_Tan(InVar,Inrb,OutCoor)
    OutCoor(3)=InH
    return
    end subroutine
    
    !根据半径计算渐开线参数
    real function AuxiliaryGetInvRadius_Tan(InVar,InFuncObjPrtList) result (ans)
    implicit none
    real::InVar(:)
    type(c_ptr),optional::InFuncObjPrtList(:)  
    REAL,pointer::tmprb,tmpRadius
    real::tmpt,tmpcos,tmpsin
    !解包
    call c_f_pointer(InFuncObjPrtList(1), tmprb)  
    call c_f_pointer(InFuncObjPrtList(2), tmpRadius)
    tmpt=InVar(1)
    tmpcos=COS(tmpt)
    tmpsin=SIN(tmpt)        
    ans=tmprb**2*(tmpsin - tmpcos*tmpt)**2 + tmprb**2*(tmpcos + tmpsin*tmpt)**2-tmpRadius**2
    return
    end function
    
    real function GetInvParaByRadius_Tan(InRadius, Int0, Inrb) result (ans)
    use TAN_NumericSolveEqu
    implicit none
    real::Int0
    real,target::InRadius, Inrb
    real,pointer:: pVar(:)
    type(c_ptr),pointer::pTempFuncObjPrtList(:)
    if (InRadius<Inrb) then
        write(6,*) '求渐开线参数时，目标半径小于基圆半径'
        ans=0        
    else
        !封包
        allocate(pVar(1))
        allocate(pTempFuncObjPrtList(2))
        pTempFuncObjPrtList(1)=c_loc(Inrb)
        pTempFuncObjPrtList(2)=c_loc(InRadius)
        pVar(1)=Int0
        call FindScalarEquRootByIteration_Tan(AuxiliaryGetInvRadius_Tan,pVar,pTempFuncObjPrtList)
        ans=pVar(1)
        deallocate(pVar)
        deallocate(pTempFuncObjPrtList)
    end if
    return
    end function
    !渐开线齿面对应半径齿线转到X坐标为0位置时所需角度，两解分别对应左右齿面
    real function IniRotFor_Tan(InR,Inrb,InSideNotaiton) result (ans)
    use TAN_BasicMath
    implicit none
    real::InR,Inrb
    integer::InSideNotaiton
    if(InSideNotaiton==-1) then
        ans= -arcsec((Sqrt(2d0)*InR)/Sqrt(InR**2 - (InR**2 - 2*Inrb**2)*Cos((2*Sqrt((InR - Inrb)*(InR + Inrb)))/Inrb) + 2*Inrb*Sqrt((InR - Inrb)*(InR + Inrb))*Sin((2*Sqrt((InR - Inrb)*(InR + Inrb)))/Inrb)))
    else
        ans=arcsec((Sqrt(2d0)*InR)/Sqrt(InR**2 - (InR**2 - 2*Inrb**2)*Cos((2*Sqrt((InR - Inrb)*(InR + Inrb)))/Inrb) + 2*Inrb*Sqrt((InR - Inrb)*(InR + Inrb))*Sin((2*Sqrt((InR - Inrb)*(InR + Inrb)))/Inrb)))
    end if
    return
    end function
    !生成渐开线齿面点
    subroutine GenOneInvSurfPoint_Tan(InVar,InH,Inrb,OutCoor,InOptRotMatrix)
    use TAN_NumericAlgebra
    implicit none
    real::InVar,InH,inrb,OutCoor(:)
    real,optional::InOptRotMatrix(:,:)
    call InvSurf_Tan(InVar,InH,Inrb,OutCoor)
    if(PRESENT(InOptRotMatrix)) then
        call CalMatrixMultiVector_Tan(InOptRotMatrix,OutCoor,OutCoor)    
    end if
    return
    end subroutine
    subroutine GenInvSurfPointCloud_Tan(InVarList,InHList,Inrb,OutCoorTable,InOptRotAng)
    use TAN_NumericAlgebra
    implicit none
    real::InVarList(:),InHList(:),Inrb,OutCoorTable(:,:,:)
    real,optional::InOptRotAng
    real,pointer::ptmpRotMatrix(:,:)
    integer::i,j
    if(PRESENT(InOptRotAng)) then
        allocate(ptmpRotMatrix(4,4))
        call GenCoorTransMatrixByXYRotAng_Tan(-InOptRotAng,ptmpRotMatrix)    
        do i=1,SIZE(InVarList)
            do j=1,SIZE(InHList)
                call GenOneInvSurfPoint_Tan(InVarList(i),InHList(j),Inrb,OutCoorTable(:,i,j),ptmpRotMatrix)
            end do
        end do
        deallocate(ptmpRotMatrix)
    else
        do i=1,SIZE(InVarList)
            do j=1,SIZE(InHList)
                call GenOneInvSurfPoint_Tan(InVarList(i),InHList(j),Inrb,OutCoorTable(:,i,j))
            end do
        end do
    end if
    return
    end subroutine
    
  
    
    !第三部分，修形渐开线齿廓曲面计算
    !计算理论修整渐开线坐标，只由thetaG得到,单参数
    subroutine CalInvInSgXYForTheoryModifySimple_Tan(thetaG,alphan, CutPara,vec)
    use TAN_FaceCutPara
    implicit none
    real, intent(in) ::  alphan, thetaG
    real:: rm1
    type(FaceCutPara_Tan), intent(in) :: CutPara
    real :: vec(2), uz, uzd, term, cos_tg, sin_tg, cos_al, sin_al
    rm1=CutPara%ToothHeightAxisOffset
    uz = CutPara%GetUz(thetaG); uzd = CutPara%GetUzD1(thetaG)
    cos_tg = cos(thetaG); sin_tg = sin(thetaG)
    cos_al = cos(alphan); sin_al = sin(alphan)
    term = cos_al*(rm1 - uzd) + uz*sin_al
    vec(1) = cos_tg*(rm1 - cos_al*term) + uz*sin_tg - sin_al*term*sin_tg
    vec(2) = cos_tg*uz - cos_tg*sin_al*term - (rm1 - cos_al*term)*sin_tg
    end subroutine CalInvInSgXYForTheoryModifySimple_Tan
    subroutine CalInvInSgXYForTheoryModifySimpleByObj_Tan(this, thetaG, InCutPara,point) 
    implicit none
    class(InvGear_Tan), intent(in) :: this
    real, intent(in) :: thetaG! itg, a, alphan, cc
    type(FaceCutPara_Tan), intent(in) :: InCutPara
    real :: point(2)      
    call CalInvInSgXYForTheoryModifySimple_Tan(thetaG, this%alphan,InCutPara,point)
    point(1)=-point(1)
    end subroutine CalInvInSgXYForTheoryModifySimpleByObj_Tan  
    !修形渐开线齿轮半径方程，对应NFModifyInvRadius[thetaG, NFhbythetaG[thetaG, fy], fy] ==  InvHeightList[[j]]
    function FTheoryModifyInvRadius_Tan(thetaG, alphan,  InCutPara) result(res)
    implicit none
    real, intent(in) :: alphan, thetaG
    type(FaceCutPara_Tan), intent(in) :: InCutPara
    real::rm1
    real :: res, uz, uzD1, term
    rm1=InCutPara%ToothHeightAxisOffset
    uz = InCutPara%GetUz(thetaG); uzD1 = InCutPara%GetUzD1(thetaG)
    term = cos(alphan)*(rm1 - uzD1) + uz*sin(alphan)
    res = sqrt(rm1**2 + uz**2 - 2*rm1*cos(alphan)*term - 2*uz*sin(alphan)*term + term**2)
    end function FTheoryModifyInvRadius_Tan 
    
real function AuxiliaryGetModifyThetaGdByInvR_Tan(InVar,InFuncObjPrtList) result (ans)
    implicit none
    real::InVar(:)
    type(c_ptr),optional::InFuncObjPrtList(:) 
    type(FaceCutPara_Tan),pointer::CutPara
    REAL,pointer::tmpRadius,alphan
    call c_f_pointer(InFuncObjPrtList(1), tmpRadius)  
    call c_f_pointer(InFuncObjPrtList(2), alphan)
    call c_f_pointer(InFuncObjPrtList(3), CutPara)
    ans=FTheoryModifyInvRadius_Tan(InVar(1),alphan,CutPara)- tmpRadius
    return
    end function AuxiliaryGetModifyThetaGdByInvR_Tan
    real function GetModifyThetaGdByInvR_Tan(InRR,Inalphan,InCutPara) result(ans)
    use TAN_NumericSolveEqu
    implicit none
    real,target::InRR,Inalphan
    type(FaceCutPara_Tan),target::InCutPara
    real,pointer:: pVar(:)
    type(c_ptr),pointer::pTempFuncObjPrtList(:)
    allocate(pVar(1))
    allocate(pTempFuncObjPrtList(3))
    !封包
    pTempFuncObjPrtList(1)=c_loc(InRR)
    pTempFuncObjPrtList(2)=c_loc(Inalphan)
    pTempFuncObjPrtList(3)=c_loc(InCutPara)
    pVar(1)=-sign(0.5,Inalphan)
    !call FindScalarEquRootByIteration_Tan(AuxiliaryGetFydByFaceR_Tan,pVar,pTempFuncObjPrtList)
    call FindScalarEquRootByNewton_Tan(AuxiliaryGetModifyThetaGdByInvR_Tan,pVar,pTempFuncObjPrtList)
    ans=pVar(1)    
    deallocate(pVar)
    deallocate(pTempFuncObjPrtList)
    return
    end function GetModifyThetaGdByInvR_Tan
    !根据高度和齿高坐标生成修形齿轮点
    subroutine GenTheroyModifyInvSurfByRW_Tan(InRmin,InRMax,InRCount,InWMin,InWMax,InWCount,InCutPara,OutObj)
    use TAN_BasicFunction
    use TAN_NumericAlgebra
    implicit none
    real::InRmin,InRMax,InWMin,InWMax
    integer::InRCount,InWCount
    type(FaceCutPara_Tan)::InCutPara
    type(InvGear_Tan)::OutObj
    real,pointer::pTmpRList(:),pTmpWList(:),pTmpThetaGList(:),pTmpPoint(:,:,:)!,pTmpFydTable(:,:)
    integer::i,j
    call OutObj%CreateSpace(InRCount,InWCount)
    call BuildArithmeticListAndCreatSpace_Tan(InRmin,InRMax,InRCount,pTmpRList)
    call BuildArithmeticListAndCreatSpace_Tan(InWmin,InWMax,InWCount,pTmpWList)
    allocate(pTmpThetaGList(InRCount))
    i=1
    pTmpThetaGList(1)=GetModifyThetaGdByInvR_Tan(pTmpRList(i),OutObj%alphan,InCutPara)
    call OutObj%GetModifyPoint(pTmpThetaGList(i), InCutPara,OutObj%Surf(1:2,1,1)) 
    OutObj%TipTheta1=pTmpThetaGList(1)
    OutObj%TipX=OutObj%Surf(1,1,1)
    OutObj%TipY=OutObj%Surf(2,1,1)
    do i=2,InRCount        
         pTmpThetaGList(i)=GetModifyThetaGdByInvR_Tan(pTmpRList(i),OutObj%alphan,InCutPara)
         call OutObj%GetModifyPoint(pTmpThetaGList(i), InCutPara,OutObj%Surf(1:2,i,1)) 
    end do
    OutObj%Surf(3,:,1)=pTmpWList(1)
    do j=2,InWCount
        OutObj%Surf(3,:,j)=pTmpWList(j)
        OutObj%Surf(1:2,:,j)=OutObj%Surf(1:2,:,j-1)
    end do
    call BuildCubicSplineObject_Tan(pTmpThetaGList, OutObj%Surf(1:2,:,1), OutObj%Curve)
    deallocate(pTmpRList)
    deallocate(pTmpWList)
    deallocate(pTmpThetaGList)
    !deallocate(pTmpPoint)   
    return
    end subroutine GenTheroyModifyInvSurfByRW_Tan
    !曲线点计算法矢计算
    subroutine CalInvInterpCurvePointInS1_Tan(this, thetaG1, OutVec)
        implicit none
        type(InvGear_Tan)::this
        real, intent(in) :: thetaG1
        real,allocatable::pTmpPoint(:)
        real, intent(out) :: OutVec(:)
        allocate(pTmpPoint(2))
        call CalCubicSplineInterpVector_Tan(thetaG1,this%Curve,pTmpPoint)
        OutVec(1)=pTmpPoint(1)
        OutVec(2)=pTmpPoint(2)
        deallocate(pTmpPoint)
    end subroutine CalInvInterpCurvePointInS1_Tan
    !曲面法矢计算InvInterpSurfNormalInS1[thetaG1_]
    subroutine CalInvInterpSurfNormalInS1_Tan(this, thetaG1, OutNormal)
        implicit none
        type(InvGear_Tan)::this
        real, intent(in) :: thetaG1
        real,allocatable::pTmpPoint(:)
        real, intent(out) :: OutNormal(:)
        allocate(pTmpPoint(2))
        call CalCubicSplineInterpVector1Derive_Tan(thetaG1,this%Curve,pTmpPoint)
        OutNormal(1)=pTmpPoint(2)
        OutNormal(2)=-pTmpPoint(1)
        deallocate(pTmpPoint)
    end subroutine CalInvInterpSurfNormalInS1_Tan
    !修形运动参数计算
    !mathematica函数FGetTheoryThetaG[InTAtARadius_, InInitialRotAngle_, InAlphan_]
    !获取对应半径处的齿线啮合转角
    real function FGetTheoryThetaG(InTAtARadius, InInitialRotAngle, InAlphan) result(ans)
        implicit none
        real::InTAtARadius, InInitialRotAngle, InAlphan
        ans = InInitialRotAngle + InAlphan - InTAtARadius
        return
        end function FGetTheoryThetaG
    !FGetItgA1A2[thetaGMax_, DeltaUZ_, itg_]
    real function FGetA2(thetaGMax, DeltaUZ) result(ans)
        implicit none
        real::thetaGMax, DeltaUZ
        ans= DeltaUZ / thetaGMax**2
        return
    end function FGetA2
    !对应mathematica中(*传动比方程*)FiTUzByThetaGBase到FGetItgA1A2[thetaGInFaceDf, InvModifyTangentDist, itg /. partg]的计算过程
    !InvModifyNormalDist渐开线对应的法向最大修形量
    real function FGetA2ByObj(this, InvModifyNormalDist) result(ans)
        implicit none
        type(InvGear_Tan)::this
        real:: InvModifyNormalDist
        real:: InvModifyTangentDist,thetaGInFaceDa
        InvModifyTangentDist=InvModifyNormalDist/cos(this%alphan)
        !修形运动参数
        thetaGInFaceDa=FGetTheoryThetaG(this%tInDf1,this%InitialAngle,this%alphan)
        ans=FGetA2(thetaGInFaceDa, InvModifyTangentDist)
        return
    end function FGetA2ByObj
    
    end module