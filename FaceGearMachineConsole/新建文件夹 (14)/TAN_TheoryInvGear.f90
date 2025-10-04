module TAN_TheoryInvGear
    use iso_c_binding, only: c_ptr, c_f_pointer,c_loc
    use TAN_BasicCoef
    use TAN_CubicSpline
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
        real::SemiToothThickness
        integer::SideNotation=1!面标识,1对应正向加工面，-1对应负向加工面
        real::delta!齿轮节锥角 (moved from delta1 in FaceGear_Tan)
        real::mmn=4!模数
        real::alphan=25*Degree!压力角
        real::BB=25!齿宽
        
        ! Properties from TheoryModifyInv_Tan
        type(Spline_Tan)::Curve!2维曲线
        real,pointer::Surf(:,:,:) => null()
        integer::NormalPlus=1
        integer::CreatMethod=0
        
    contains
        procedure :: GetPoint => InvGear_GetPoint
        procedure :: DefinePara=>InvGear_DefinePara_Tan
        procedure :: CalcPara=>InvGear_CalcPara_Tan
        procedure :: DeleteSpace=>InvGear_DeleteSpace_Tan
        procedure :: CreateSpace=>InvGear_CreateSpace_Tan
        final :: InvGear_Destructor_Tan
    end type InvGear_Tan

    ! Keep old Inv_Tan type for backward compatibility if needed
    type::Inv_Tan
        real::rb
        real::InitialAngle!初始转角
        ! Properties moved from FaceGear_Tan
        real::z1=23
        real::haX=1.25
        real::hfX=1
        real::ha1,hf1,dm1,da1,df1,rm1,ra1,rf1
        real::tInDf1,tInDm1,tInDa1
        real::SemiToothThickness
        integer::SideNotation=1!面标识,1对应正向加工面，-1对应负向加工面
        real::delta!齿轮节锵角 (moved from delta1 in FaceGear_Tan)
        ! New properties moved from FaceGear_Tan
        real::mmn=4!模数
        real::alphan=25*Degree!压力角
        ! Parameter consistent with FaceGear_Tan
        real::BB=25!齿宽
    contains
    procedure :: GetPoint => Inv_GetPoint
    procedure :: DefinePara=>Inv_DefinePara_Tan
    procedure :: CalcPara=>Inv_CalcPara_Tan
    end type Inv_Tan

    
   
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
    this%alphan=Inalphan
    this%mmn=InMn
    this%z1=InZ1
    this%haX=InHaX
    this%hfX=InHfX
    this%BB=InBB
    return
    end subroutine InvGear_DefinePara_Tan
    
    !计算渐开线齿轮参数
    subroutine InvGear_CalcPara_Tan(this,InZ2)
    implicit none
    class(InvGear_Tan)::this
    real::InZ2
    
    ! 计算渐开线齿轮相关参数
    this%delta=ATAN(this%z1/InZ2)!面齿轮节锥角,目前只适用于90度的情况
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
    
    ! 计算半齿厚
    this%SemiToothThickness=pi*this%rm1/this%z1
    
    return
    end subroutine InvGear_CalcPara_Tan
    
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
    ! Legacy Inv_Tan member functions (for backward compatibility)
    !===================================================================
    
    !InvGear_Tan成员函数
    subroutine Inv_GetPoint(this,InVar,vec)
    implicit none
    class(Inv_Tan) :: this
    real::InVar
    real :: vec(2)
    call CalInvWithAngle_Tan(InVar,this%rb,this%InitialAngle,vec)
    end subroutine Inv_GetPoint
    
    !定义渐开线齿轮参数
    subroutine Inv_DefinePara_Tan(this,InSideNotation,Inalphan,InMn,InZ1,InHaX,InHfX,InBB)
    implicit none
    class(Inv_Tan)::this
    integer::InSideNotation
    real::Inalphan,InMn,InZ1,InHaX,InHfX,InBB
    this%SideNotation=InSideNotation
    this%alphan=Inalphan
    this%mmn=InMn
    this%z1=InZ1
    this%haX=InHaX
    this%hfX=InHfX
    this%BB=InBB
    return
    end subroutine Inv_DefinePara_Tan
    
    !计算渐开线齿轮参数
    subroutine Inv_CalcPara_Tan(this,InZ2)
    implicit none
    class(Inv_Tan)::this
    real::InZ2
    
    ! 计算渐开线齿轮相关参数
    this%delta=ATAN(this%z1/InZ2)!面齿轮节锥角,目前只适用于90度的情况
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
    
    ! 计算半齿厚
    this%SemiToothThickness=pi*this%rm1/this%z1
    
    return
    end subroutine Inv_CalcPara_Tan
    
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
    
    !===================================================================
    ! Compatibility wrapper functions for old interfaces
    !===================================================================
    
    ! Wrapper function to replace old DeleteTheoryModifyInvGearSpace_Tan
    subroutine DeleteTheoryModifyInvGearSpace_Tan(ObjName)  
    implicit none
    type(InvGear_Tan)::ObjName
    call ObjName%DeleteSpace()
    return
    end subroutine DeleteTheoryModifyInvGearSpace_Tan
    
    ! Wrapper function to replace old CreateTheoryModifyInvGearSpace_Tan
    subroutine CreateTheoryModifyInvGearSpace_Tan(InToothHightCount,InToothWidthCount,ObjName)  
    implicit none
    integer::InToothHightCount,InToothWidthCount
    type(InvGear_Tan)::ObjName
    call ObjName%CreateSpace(InToothHightCount,InToothWidthCount)
    return
    end subroutine CreateTheoryModifyInvGearSpace_Tan
    
    end module