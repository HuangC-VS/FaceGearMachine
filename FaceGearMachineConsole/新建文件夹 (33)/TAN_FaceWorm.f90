module TAN_FaceWorm
    use TAN_CubicSurf
    use vector_array_module
    use TAN_FaceCutPara
    use TAN_FaceRoller
    use TAN_InvGear
    implicit none
    
    type::FaceWorm_Tan        
        real::Da=0d0,Dm=0d0,Rm=0d0, XOffset=0d0  ! XOffset will be used for WormXOffset
        real::LeadAngle=0d0!导程角
        integer::SpiralNotation=-1!旋向标识，-1右旋，1左旋
        real::N=1  ! WormN -> N (moved from FaceGear_Tan)
        !传动比相关参数
        real::i1w=0
        real::i2w=0
        real::iw1=0
        real::iw2=0
        real::iwg2=0
        type(CubicSurf_Tan)::Surf
        
        real,pointer::CoorTable(:,:,:)!前三维坐标点，4-ThetaG1
        !type(vector_array_real)::InvProfile
        type(Spline_Tan)::WormInvCurve
        integer::CreatMethod=0
        !type(FaceCutPara_Tan)::CutPara
        type(FaceCutPara_Tan)::CutPara
        type(FaceRoller_Tan)::Roller
        type(InvGear_Tan),pointer::InvGearPtr=>null()
    contains
        !procedure DefinePara=>FaceWorm_DefinePara_Tan
        procedure DefinePara=>FaceWorm_DefineGeometryPara_Tan
        procedure CalcPara=>FaceWorm_CalcPara_Tan
        procedure M1SwForMachinePlusCoor
        procedure :: DeleteSpace=>FaceWorm_DeleteSpace_Tan
        procedure :: CreateSpace=>FaceWorm_CreateSpace_Tan        
        final :: FaceWorm_Destructor_Tan
    end type FaceWorm_Tan

contains
    !第一部分，蜗杆空间创建和参数定义
    !定义蜗杆参数
    subroutine FaceWorm_DefinePara_Tan(this,InWormN)
    implicit none
    class(FaceWorm_Tan)::this
    real::InWormN
    this%N=InWormN
    return
    end subroutine FaceWorm_DefinePara_Tan

    !定义蜗杆几何参数
    subroutine FaceWorm_DefineGeometryPara_Tan(this,InWormN,InDaWorm,InSpiralNotation)
    implicit none
    class(FaceWorm_Tan)::this
    real::InDaWorm
    real::InWormN
    integer::InSpiralNotation
    this%N=InWormN
    this%Da=InDaWorm
    this%SpiralNotation=InSpiralNotation
    return
    end subroutine FaceWorm_DefineGeometryPara_Tan

    !计算蜗杆参数
    subroutine FaceWorm_CalcPara_Tan(this,InvGear,InZ2)
    use TAN_InvGear
    implicit none
    class(FaceWorm_Tan)::this
    type(InvGear_Tan),target::InvGear
    real::InZ2
    type(FaceCutPara_Tan),target::InCutPara
    this%Dm=this%Da-2*InvGear%ha1
    this%Rm=this%Dm/2
    this%XOffset=InvGear%rm1-this%Rm
    this%i1w=this%N/InvGear%Z1
    this%i2w=this%N/InZ2
    this%iw1=1./this%i1w
    this%iw2=1./this%i2w
    this%iwg2=1/this%i1w*this%SpiralNotation
    this%LeadAngle=-this%SpiralNotation*atan(InvGear%rm1/(this%Rm)*this%i1w)  
    this%InvGearPtr=>InvGear
    !this%CutPara=>InCutPara
    call this%CutPara%init(InvGear%rm1)
    return
    end subroutine FaceWorm_CalcPara_Tan

    !删除蜗杆空间 (now as class method)
    subroutine FaceWorm_DeleteSpace_Tan(this)  
    implicit none
    class(FaceWorm_Tan)::this
    call DeleteCubicSurfSpace(this%Surf)   
    if (this%CreatMethod .EQ. 1) then
        if (associated(this%CoorTable)) then
            deallocate (this%CoorTable)
            this%CoorTable => null()
        end if
    end if
    !call this%InvProfile%destroy()
    this%CreatMethod=0
    return
    end subroutine FaceWorm_DeleteSpace_Tan
    
    !创建蜗杆空间 (now as class method)
    subroutine FaceWorm_CreateSpace_Tan(this,InThetaG2Count,InHCount)  
    implicit none
    class(FaceWorm_Tan)::this
    integer::InThetaG2Count,InHCount
    call this%DeleteSpace()
    call CreatCubicSurfSpace(3,InThetaG2Count,InHCount,this%Surf)
    allocate (this%CoorTable(4,InThetaG2Count,InHCount))
    !call this%InvProfile%init(4,100)
    this%CreatMethod=1
    return
    end subroutine FaceWorm_CreateSpace_Tan

    !析构函数
    subroutine FaceWorm_Destructor_Tan(this)
    implicit none
    type(FaceWorm_Tan), intent(inout) :: this
    call this%CutPara%destroy()
    call this%WormInvCurve%DeleteSpace()
    call this%DeleteSpace()
    end subroutine FaceWorm_Destructor_Tan

    !理论面齿轮空间创建 (legacy wrapper functions for backward compatibility)
    subroutine DeleteWormSpace_Tan(ObjName)  
    implicit none
    type(FaceWorm_Tan)::ObjName
    call ObjName%DeleteSpace()
    return
    end subroutine DeleteWormSpace_Tan
    
    subroutine CreateWormSpace_Tan(InThetaG2Count,InHCount,ObjName)  
    implicit none
    type(FaceWorm_Tan)::ObjName
    integer::InThetaG2Count,InHCount
    call ObjName%CreateSpace(InThetaG2Count,InHCount)
    return
    end subroutine CreateWormSpace_Tan
    !第二部分，滚轮修整蜗杆面计算
    function FfybythetaG1AndhForRoll_Tan(h,RRoll,rm1,CorrectAngle,Rollalphan,Uz,UzD1)result(angle)
    implicit none
    real,intent(in)::RRoll,rm1,CorrectAngle,Uz,UzD1,Rollalphan,h;real::angle
    real::cos_CorrectAngle,sin_CorrectAngle,sec_Rollalphan_sq,tan_Rollalphan,ratio,denom
    cos_CorrectAngle=cos(CorrectAngle);sin_CorrectAngle=sin(CorrectAngle)
    sec_Rollalphan_sq=1.0/cos(Rollalphan)**2;tan_Rollalphan=tan(Rollalphan)
    denom=-RRoll+h*sec_Rollalphan_sq+Uz*cos_CorrectAngle*tan_Rollalphan-rm1*sin_CorrectAngle*tan_Rollalphan+UzD1*sin_CorrectAngle*tan_Rollalphan
    if(abs(denom)<tiny(1.0))then;angle=huge(1.0);return;endif
    ratio=(-RRoll-rm1*cos_CorrectAngle+UzD1*cos_CorrectAngle-Uz*sin_CorrectAngle)/denom
    ratio=max(-1.0,min(1.0,ratio));
    if(Rollalphan>0.0) then
        angle=acos(ratio)
    else
        angle=-acos(ratio)
    end if  
    end function FfybythetaG1AndhForRoll_Tan
    
    !real function AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan(InVar,InFuncObjPrtList) result(val)
    !implicit none
    !real::InVar(:)!ThetaG1
    !type(c_ptr),optional::InFuncObjPrtList(:)  
    !real,pointer::thetaG2,h
    !type(FaceWorm_Tan),pointer::tmpWorm
    !real::RRoll,rm1,CorrectAngle,Rollalphan,iwg2,thetaG1,WormXOffset
    !real::uz,uzd,ca,sa,ra,secra2,tanra,tg1tg2,ca_tg1tg2,sa_tg1tg2,A,B,ratio,sqrt_term,part1,part2,part3,part4,part5,part6 
    !!解包
    !call c_f_pointer(InFuncObjPrtList(1), thetaG2)  
    !call c_f_pointer(InFuncObjPrtList(2), h)  
    !call c_f_pointer(InFuncObjPrtList(3), tmpWorm)  
    !RRoll=tmpWorm%Roller%rcm
    !rm1=tmpWorm%CutPara%ToothHeightAxisOffset
    !CorrectAngle=tmpWorm%Roller%CorrectAngle
    !Rollalphan=tmpWorm%Roller%alphan
    !WormXOffset=tmpWorm%XOffset
    !iwg2=tmpWorm%iwg2
    !thetaG1=InVar(1)    
    !uz=tmpWorm%CutPara%GetUz(thetaG1);uzd=tmpWorm%CutPara%GetUzD1(thetaG1)
    !ca=cos(CorrectAngle);sa=sin(CorrectAngle);ra=cos(Rollalphan);secra2=1.0/ra**2;tanra=tan(Rollalphan)
    !tg1tg2=thetaG1-thetaG2;ca_tg1tg2=cos(CorrectAngle-tg1tg2);sa_tg1tg2=sin(CorrectAngle-tg1tg2)
    !A=-RRoll-rm1*ca+ca*uzd-uz*sa
    !B=-RRoll+h*secra2+ca*uz*tanra-rm1*sa*tanra+uzd*sa*tanra
    !if(abs(B)<tiny(1.0))then;val=huge(1.0);return;endif
    !ratio=A/B;sqrt_term=sqrt(max(0.0,1.0-ratio**2))
    !part1=(-h*A*tanra/B+RRoll*A*tanra/B)
    !part2=(-ca*uz+rm1*sa-h*tanra+iwg2*(h-RRoll)*ca_tg1tg2*sqrt_term)
    !part3=(RRoll+rm1*ca+uz*sa+(h-RRoll)*A/B-iwg2*(h-RRoll)*sa_tg1tg2*sqrt_term)
    !part4=(h*(A/B)**2-RRoll*(A/B)**2+h*(1.0-(A/B)**2)-RRoll*(1.0-(A/B)**2))
    !part5=iwg2*(-h*tanra*sqrt_term+RRoll*tanra*sqrt_term)
    !part6=(WormXOffset-rm1*cos(tg1tg2)-uz*sin(tg1tg2)+h*sa_tg1tg2*tanra-ca_tg1tg2*(RRoll+(h-RRoll)*A/B))
    !val=part1*part2+part3*part4+part5*part6
    !return
    !end function AuxiliaryMeshEquForwtForthetaG1ForRollWithLessPara_Tan
    real function AuxiliaryMeshEquForwtForthetaG1ForRoll_Tan(InVar,InFuncObjPrtList) result(val)
    implicit none
    real::InVar(:)!ThetaG1
    type(c_ptr),optional::InFuncObjPrtList(:)  
    real,pointer::thetaG2,h
    type(FaceWorm_Tan),pointer::tmpWorm
    real::RRoll,rm1,CorrectAngle,Rollalphan,iwg2,thetaG1,WormXOffset
    real::uz,uzd,fy
    real :: cos_fy, sin_fy, cos_ca, sin_ca, tan_ra, cos_ca_tg, sin_ca_tg, cos_tg
    real :: part1, part2, part3, part4, part5, part6    
    !解包
    call c_f_pointer(InFuncObjPrtList(1), thetaG2)  
    call c_f_pointer(InFuncObjPrtList(2), h)  
    call c_f_pointer(InFuncObjPrtList(3), tmpWorm)  
    RRoll=tmpWorm%Roller%rcm
    rm1=tmpWorm%CutPara%ToothHeightAxisOffset
    CorrectAngle=tmpWorm%Roller%CorrectAngle
    Rollalphan=tmpWorm%Roller%alphan
    WormXOffset=tmpWorm%XOffset
    iwg2=tmpWorm%iwg2
    thetaG1=InVar(1)    
    uz=tmpWorm%CutPara%GetUz(thetaG1);uzd=tmpWorm%CutPara%GetUzD1(thetaG1)
    fy=FfybythetaG1AndhForRoll_Tan(h,RRoll,rm1,CorrectAngle,Rollalphan,uz,uzd)
    ! 预先计算三角函数
    cos_fy = cos(fy); sin_fy = sin(fy)
    cos_ca = cos(CorrectAngle); sin_ca = sin(CorrectAngle)
    tan_ra = tan(Rollalphan)
    cos_ca_tg = cos(CorrectAngle - thetaG1 + thetaG2)
    sin_ca_tg = sin(CorrectAngle - thetaG1 + thetaG2)
    cos_tg = cos(thetaG1 - thetaG2)
    ! 计算三个主要部分
    part1 = (h - RRoll) * (RRoll + rm1*cos_ca + (h - RRoll)*cos_fy + Uz*sin_ca - iwg2*(h - RRoll)*sin_fy*sin_ca_tg)
    part2 = (-Uz*cos_ca + rm1*sin_ca + iwg2*(h - RRoll)*cos_ca_tg*sin_fy - h*tan_ra) * (-h*cos_fy*tan_ra + RRoll*cos_fy*tan_ra)
    part3 = iwg2*(-h*sin_fy*tan_ra + RRoll*sin_fy*tan_ra) * (WormXOffset - rm1*cos_tg - (RRoll + (h - RRoll)*cos_fy)*cos_ca_tg - Uz*sin(thetaG1 - thetaG2) + h*sin_ca_tg*tan_ra)
    ! 组合结果
    val = part1 + part2 + part3
    return
    end function AuxiliaryMeshEquForwtForthetaG1ForRoll_Tan
    
    !通过已知蜗杆转角ThetaG2和刀具H，计算滚轮对应的ThetaG1
    real function GetRollerThetaG1ByThetaG2H_Tan(InThetaG2,InHH,InWormObj,InOptThetaG1) result(ans)
    use TAN_BasicCoef
    use TAN_NumericOptimization
    use TAN_NumericSolveEqu
    implicit none
    real,target::InThetaG2,InHH
    type(FaceWorm_Tan),target::InWormObj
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
    pTempFuncObjPrtList(3)=c_Loc(InWormObj)
    pTmpVar(2)=pTmpVar(1)+1.0
    pTmpVar(1)=pTmpVar(1)-1.0    
    pTmpVar(1)=FindScalarEquRootByBisection_Tan(AuxiliaryMeshEquForwtForthetaG1ForRoll_Tan,pTmpVar,pTempFuncObjPrtList)
    call FindScalarEquRootByNewton_Tan(AuxiliaryMeshEquForwtForthetaG1ForRoll_Tan,pTmpVar(1:1),pTempFuncObjPrtList)
    ans=pTmpVar(1)    
    deallocate(pTmpVar)    
    deallocate(pTempFuncObjPrtList)
    return
    end function GetRollerThetaG1ByThetaG2H_Tan
    !递推求解ThetaG1,1维列表
    subroutine SolveRollerThetaG1TableByThetaG2HByRecursion_Tan(InThetaG2List,InHHList,InStartRowIndex,InStartColumnIndex,InStartThetaG1,InWormObj,OutRootTable)
    implicit none
    real::InThetaG2List(:),InHHList(:)
    integer::InStartRowIndex,InStartColumnIndex
    type(FaceWorm_Tan)::InWormObj
    REAL::InStartThetaG1
    REAL::OutRootTable(:,:)    
    integer::n1,n2,i,j
    n1=SIZE(OutRootTable,1)
    n2=SIZE(OutRootTable,2)
    OutRootTable(InStartRowIndex,InStartColumnIndex)=GetRollerThetaG1ByThetaG2H_Tan(InThetaG2List(InStartRowIndex),InHHList(InStartColumnIndex),InWormObj,InStartThetaG1)
    !write(6,*)[InThetaG2List(InStartRowIndex),InHHList(InStartColumnIndex)]
    do i=InStartColumnIndex+1,n2
        OutRootTable(InStartRowIndex,i)=GetRollerThetaG1ByThetaG2H_Tan(InThetaG2List(InStartRowIndex),InHHList(i),InWormObj,OutRootTable(InStartRowIndex,i-1))
    end do 
    !write(6,*) OutRootTable(InStartRowIndex,:)
    do i=InStartColumnIndex-1,1,-1
        OutRootTable(InStartRowIndex,i)=GetRollerThetaG1ByThetaG2H_Tan(InThetaG2List(InStartRowIndex),InHHList(i),InWormObj,OutRootTable(InStartRowIndex,i+1))
    end do    
    do i=InStartRowIndex+1,n1
        do j=1,n2
            OutRootTable(i,j)=GetRollerThetaG1ByThetaG2H_Tan(InThetaG2List(i),InHHList(j),InWormObj,OutRootTable(i-1,j))
        end do
    end do
    do i=InStartRowIndex-1,1,-1
        do j=1,n2
            OutRootTable(i,j)=GetRollerThetaG1ByThetaG2H_Tan(InThetaG2List(i),InHHList(j),InWormObj,OutRootTable(i+1,j))
        end do
    end do
    return
    end subroutine SolveRollerThetaG1TableByThetaG2HByRecursion_Tan
    
    !!通过已知蜗杆转角ThetaG2和刀具H，计算滚轮对应的蜗杆展成点坐标
    !subroutine CalTheoryRollerWormPointByThetaGAndH_Tan(thetaG1,thetaG2,h,InWormObj,vec)
    !implicit none
    !real:: thetaG1,thetaG2, h
    !type(FaceWorm_Tan)::InWormObj
    !real:: RRoll, rm1, CorrectAngle,  Rollalphan, iwg2,  WormXOffset
    !real :: vec(3)
    !real :: uz, uzd, cos_ca, sin_ca, secra2, tanra, cos_iwg2t2, sin_iwg2t2, cos_tg, sin_tg, cos_ca_tg, sin_ca_tg, A, B, ratio, sqrt_term
    !uz = InWormObj%CutPara%GetUz(thetaG1); uzd = InWormObj%CutPara%GetUzD1(thetaG1)
    !RRoll=InWormObj%Roller%rcm
    !rm1=InWormObj%CutPara%ToothHeightAxisOffset
    !CorrectAngle=InWormObj%Roller%CorrectAngle
    !Rollalphan=InWormObj%Roller%alphan
    !WormXOffset=InWormObj%XOffset
    !iwg2=InWormObj%iwg2
    !cos_ca = cos(CorrectAngle); sin_ca = sin(CorrectAngle)
    !secra2 = 1.0/(cos(Rollalphan)**2); tanra = tan(Rollalphan)
    !cos_iwg2t2 = cos(iwg2*thetaG2); sin_iwg2t2 = sin(iwg2*thetaG2)
    !cos_tg = cos(thetaG1-thetaG2); sin_tg = sin(thetaG1-thetaG2)
    !cos_ca_tg = cos(CorrectAngle-thetaG1+thetaG2); sin_ca_tg = sin(CorrectAngle-thetaG1+thetaG2)
    !A = -RRoll - rm1*cos_ca + cos_ca*uzd - uz*sin_ca
    !B = -RRoll + h*secra2 + cos_ca*uz*tanra - rm1*sin_ca*tanra + uzd*sin_ca*tanra
    !if(abs(B) < tiny(1.0)) then; vec = [huge(1.0), huge(1.0), huge(1.0)]; return; endif
    !ratio = A/B; sqrt_term = sqrt(max(0.0, 1.0 - ratio**2))
    !vec(1) = cos_iwg2t2*uz*sin_tg + (h-RRoll)*sin_iwg2t2*sqrt_term + cos_iwg2t2*(-WormXOffset + rm1*cos_tg - h*sin_ca_tg*tanra + cos_ca_tg*(RRoll + (h-RRoll)*A/B))
    !vec(2) = (WormXOffset - rm1*cos_tg - uz*sin_tg)*sin_iwg2t2 + h*sin_iwg2t2*sin_ca_tg*tanra + (h-RRoll)*cos_iwg2t2*sqrt_term - cos_ca_tg*sin_iwg2t2*(RRoll + (h-RRoll)*A/B)
    !vec(3) = cos_tg*uz - rm1*sin_tg + h*cos_ca_tg*tanra + sin_ca_tg*(RRoll + (h-RRoll)*A/B)
    !end subroutine CalTheoryRollerWormPointByThetaGAndH_Tan
    subroutine CalTheoryRollerWormPointByThetaGAndH_Tan(thetaG1,thetaG2,h,InWormObj,vec)
    implicit none
    real:: thetaG1,thetaG2, h
    type(FaceWorm_Tan)::InWormObj
    real:: RRoll, rm1, CorrectAngle,  Rollalphan, iwg2,  WormXOffset
    real :: vec(3)
    real :: uz, uzd,fy
    real :: cos_iwg2t2, sin_iwg2t2, cos_tg1tg2, sin_tg1tg2, cos_ca_tg, sin_ca_tg, tan_ra
    real :: term1, term2, term3, term4, term5, term6
    uz = InWormObj%CutPara%GetUz(thetaG1); uzd = InWormObj%CutPara%GetUzD1(thetaG1)
    RRoll=InWormObj%Roller%rcm
    rm1=InWormObj%CutPara%ToothHeightAxisOffset
    CorrectAngle=InWormObj%Roller%CorrectAngle
    Rollalphan=InWormObj%Roller%alphan
    WormXOffset=InWormObj%XOffset
    iwg2=InWormObj%iwg2
    fy=FfybythetaG1AndhForRoll_Tan(h,RRoll,rm1,CorrectAngle,Rollalphan,uz,uzd)
    ! 预先计算三角函数
    cos_iwg2t2 = cos(iwg2*thetaG2)
    sin_iwg2t2 = sin(iwg2*thetaG2)
    cos_tg1tg2 = cos(thetaG1 - thetaG2)
    sin_tg1tg2 = sin(thetaG1 - thetaG2)
    cos_ca_tg = cos(CorrectAngle - thetaG1 + thetaG2)
    sin_ca_tg = sin(CorrectAngle - thetaG1 + thetaG2)
    tan_ra = tan(Rollalphan)
    ! 计算第一分量
    term1 = Uz*cos_iwg2t2*sin_tg1tg2
    term2 = (h - RRoll)*sin(fy)*sin_iwg2t2
    term3 = cos_iwg2t2*(-WormXOffset + rm1*cos_tg1tg2 + (RRoll + (h - RRoll)*cos(fy))*cos_ca_tg - h*sin_ca_tg*tan_ra)
    vec(1) = term1 + term2 + term3
    ! 计算第二分量
    term4 = (h - RRoll)*cos_iwg2t2*sin(fy)
    term5 = -(RRoll + (h - RRoll)*cos(fy))*cos_ca_tg*sin_iwg2t2
    term6 = (WormXOffset - rm1*cos_tg1tg2 - Uz*sin_tg1tg2 + h*sin_ca_tg*tan_ra)*sin_iwg2t2
    vec(2) = term4 + term5 + term6
    ! 计算第三分量
    vec(3) = Uz*cos_tg1tg2 - rm1*sin_tg1tg2 + (RRoll + (h - RRoll)*cos(fy))*sin_ca_tg + h*cos_ca_tg*tan_ra
    end subroutine CalTheoryRollerWormPointByThetaGAndH_Tan
    
    !通过已知蜗杆转角ThetaG2和刀具H，计算蜗杆面
    subroutine GenTheoryRollerWormSurfByThetaG2AndH_Tan(InThetaG2min,InThetaG2Max,InThetaG2Count,InHMin,InHMax,InHCount,InWormObj,OutWormObj)
    use TAN_BasicFunction
    use TAN_NumericAlgebra
    implicit none
    real::InThetaG2min,InThetaG2Max,InHMin,InHMax
    integer::InThetaG2Count,InHCount
    type(FaceWorm_Tan)::InWormObj
    type(FaceWorm_Tan)::OutWormObj
    real,pointer::pTmpThetaG2List(:),pTmpHList(:)!,pTmpThetaG1(:,:)!,pTmpFydTable(:,:)
    real::TmpThetaG1!,tmpInitialThetaG1
    integer::tmpIStart,tmpJStart
    integer::i,j
    !生成求解对象
    call BuildArithmeticListAndCreatSpace_Tan(InThetaG2min,InThetaG2Max,InThetaG2Count,pTmpThetaG2List)
    call BuildArithmeticListAndCreatSpace_Tan(InHMin,InHMax,InHCount,pTmpHList)
    call OutWormObj%CreateSpace(InThetaG2Count,InHCount)
    tmpIStart=FindFirstLargerValueIndex_Tan(0.,pTmpThetaG2List)
    tmpIStart=tmpIStart-1
    tmpJStart=FindFirstLargerValueIndex_Tan(0.,pTmpHList)
    tmpJStart=tmpJStart-1
    call SolveRollerThetaG1TableByThetaG2HByRecursion_Tan(pTmpThetaG2List,pTmpHList,tmpIStart,tmpJStart,GetRollerThetaG1ByThetaG2H_Tan(0.,0.,InWormObj,0.),InWormObj,OutWormObj%CoorTable(4,:,:))
    do i=1,InThetaG2Count
        do j=1,InHCount
            call CalTheoryRollerWormPointByThetaGAndH_Tan(OutWormObj%CoorTable(4,i,j),pTmpThetaG2List(i),pTmpHList(j),InWormObj,OutWormObj%CoorTable(1:3,i,j))
            !转动180度到加工坐标系
            OutWormObj%CoorTable(1:2,i,j)=-OutWormObj%CoorTable(1:2,i,j)
        end do
    end do    
    call BuildCubicSurfObject_Tan(pTmpThetaG2List,pTmpHList,OutWormObj%CoorTable(1:3,:,:),OutWormObj%Surf)
    deallocate(pTmpThetaG2List)
    deallocate(pTmpHList)
    return
    end subroutine GenTheoryRollerWormSurfByThetaG2AndH_Tan
    
    
    
    
    
    
    !第三部分，蜗杆修整加工参数反调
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
    class(FaceWorm_TAN)::this
    REAL::thetaW,coor(:),vec(:)
    call M1SwForMachinePlusCoor_Tan(thetaW, this%CutPara%ToothHeightAxisOffset,this%rm,this%i1w,this%LeadAngle,Coor,vec)
    end subroutine M1SwForMachinePlusCoor
    
    !!得到外包轮廓点有向距离，蜗杆转动一周
    subroutine GetWormMachineOuterProfileDist_Tan(InInvObj,InWormObj,InThetaGWCount,OutPointVector,OutWormInv)
    use convex_hull_graham
    use iqr_outlier_module
    use TAN_CubicSpline
    implicit none
    type(InvGear_Tan)::InInvObj
    type(FaceWorm_Tan),intent(InOut)::InWormObj
    integer::InThetaGWCount!蜗杆转角离散数
    type(vector_array_real)::OutPointVector
    type(Spline_Tan)::OutWormInv
    real,allocatable::pTmpRotVector(:)
    logical,allocatable::pTmpProfileMask(:)
    type(vector_array_real)::ptmpVectorList,pTmpProfileList
    real::tmpWormRotAng,tmpWormRotIncre
    integer::i,j,k
    real,allocatable::pTempXYRangeTable(:,:)
    real::tmpXMin,tmpXMax,tmpYMin,tmpYMax
    integer,allocatable::pTmpHullIndex(:)
    real::tmpInvVar
    !real,allocatable::pTmpHullPoint(:,:)
    !integer::tmpHullCount
    allocate(pTmpRotVector(SIZE(InWormObj%CoorTable,1)))
    !转动蜗杆并筛选点
    tmpWormRotAng=-pi
    tmpWormRotIncre=2*pi/(InThetaGWCount-1)
    tmpXMin=-InInvObj%ra1-1d0
    tmpXMax=-InInvObj%rf1+1d0
    call ptmpVectorList%init(SIZE(InWormObj%CoorTable,1),2000)
    call pTmpProfileList%init(SIZE(InWormObj%CoorTable,1)+2,100)!最后两维为理论齿廓点
    do i=1,InThetaGWCount
        do j=1,SIZE(InWormObj%CoorTable,2)
            do k=1,SIZE(InWormObj%CoorTable,3)
                call InWormObj%M1SwForMachinePlusCoor(tmpWormRotAng,InWormObj%CoorTable(:,j,k),pTmpRotVector)
                call ptmpVectorList%push_backInXYRange(tmpXMin,tmpXMax,-InInvObj%SemiToothThickness,InInvObj%SemiToothThickness,pTmpRotVector)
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
    allocate(pTempXYRangeTable(2,2))
    call InInvObj%GetPoint(InInvObj%tInDf1,pTmpRotVector)
    pTempXYRangeTable(1,1)=pTmpRotVector(1)
    pTempXYRangeTable(2,1)=pTmpRotVector(2)
    tmpXMax=pTmpRotVector(1)
    tmpYMin=pTmpRotVector(2)
    call InInvObj%GetPoint(InInvObj%tInDa1,pTmpRotVector)
    pTempXYRangeTable(1,2)=pTmpRotVector(1)
    pTempXYRangeTable(2,2)=pTmpRotVector(2)
    tmpXMin=minval(pTempXYRangeTable(1,:))
    tmpXMax=maxval(pTempXYRangeTable(1,:))
    tmpYMin=minval(pTempXYRangeTable(2,:))
    tmpYMax=maxval(pTempXYRangeTable(2,:))
    do i=1,SIZE(pTmpHullIndex)
        call pTmpProfileList%push_backInXYRange(tmpXMin,tmpXMax,tmpYMin,tmpYMax,ptmpVectorList%data(:,pTmpHullIndex(i)))
    end do
    !获取距离
    !call OutPointVector%shrink_to_fit()
    do i=1,pTmpProfileList%size
        tmpInvVar=pTmpProfileList%data(4,i)
        pTmpProfileList%data(3,i)=FindPointToCubicSplineMinL2DistancePower_Tan(pTmpProfileList%data(1:2,i),&
            InInvObj%Curve,&
            tmpInvVar,&
            InOptNormalPlus=InInvObj%NormalPlus)
        !计算标准对应轮廓点
        call InInvObj%Curve%CalPoint(tmpInvVar,pTmpProfileList%data(5:6,i))
        !write(6,*) [pTmpProfileList%data(4,i),pTmpProfileList%data(3,i)]
    end do
    call pTmpProfileList%shrink_to_fit()
    !剔除异常点
    call iqr_outlier_mask(pTmpProfileList%data, baseline_index=3, k=1.5d0, mask=pTmpProfileMask)
    !call OutPointVector%clear()
    call OutPointVector%init(size(pTmpProfileList%data,1),60)
    do i=1,pTmpProfileList%size
        if(pTmpProfileMask(i)) then
            call OutPointVector%push_back(pTmpProfileList%data(:,i))
        else
            write(6,*) '剔除异常点:',pTmpProfileList%data(:,i)
        end if        
    end do
    !pTmpProfileAfterMask(:,:)
    call OutPointVector%shrink_to_fit()
    !构建修整ThetaG1与标准渐开线坐标的插值函数
    !write(6,*) OutPointVector%data(5:6,57)
    call BuildCubicSplineObject_Tan(OutPointVector%data(4,:),OutPointVector%data(5:6,:),OutWormInv)
    !write(6,*) OutWormInv%Cscoef(:,2*OutWormInv%PointNum-1)
    !call convex_hull(ptmpVectorList%data,pTmpHullIndex,tmpHullCount)
    deallocate(pTempXYRangeTable)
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
    type(FaceCutPara_Tan)::InCutPara
    type(FaceCutPara_Tan)::OutCutPara
    !type(FaceCutPara_Tan),pointer::pTmpCutPara
    real,allocatable::pTmpEqu(:,:)
    integer::i
    !生成方程
    allocate(pTmpEqu(SIZE(InDistVector,2),4))
    pTmpEqu(:,4)=InDistVector(1,:)
    !allocate(pTmpCutPara)
    !生成系数矩阵    
    !write(6,*) '生成系数矩阵'
    !write(6,*) pTmpEqu(:,4)
    !call pTmpCutPara%deepcopy(InCutPara)
    do i=1,SIZE(InDistVector,2)
        !法线方向补偿量，是否考虑加工面的不同？
        !write(6,*) pTmpEqu(i,4)/cos(InAlphan)
        pTmpEqu(i,4)=pTmpEqu(i,4)/cos(InAlphan)
        pTmpEqu(i,4)=pTmpEqu(i,4)+InCutPara%GetUz(InDistVector(2,i))    
    end do
    pTmpEqu(:,1)=1d0
    pTmpEqu(:,2)=InDistVector(2,:)
    pTmpEqu(:,3)=InDistVector(2,:)**2
    !call PrintMatrixByDeviceNum_Tan(pTmpEqu(:,1:3),6)
    !最小二乘法求解
    call SolveLinearEquByLeastSquare_Tan(pTmpEqu(:,1:3),pTmpEqu(:,4),pTmpEqu(:,4))   
    call OutCutPara%deepcopy(InCutPara)
    OutCutPara%ItgCoef(1)=pTmpEqu(1,4)
    OutCutPara%ItgCoef(2)=pTmpEqu(2,4)
    OutCutPara%ItgCoef(3)=pTmpEqu(3,4)
    deallocate(pTmpEqu)
    !deallocate(pTmpCutPara)
    return
    end subroutine FitWormModifyPara_Tan
    !获取单齿面齿廓反调加工参数
    subroutine GetWormProfileCutPara_Tan(InInvObj,InWormObj,OutCutPara)
    implicit none
    type(InvGear_Tan)::InInvObj
    type(FaceWorm_Tan)::InWormObj
    type(FaceCutPara_Tan)::OutCutPara
    type(vector_array_real)::TmpPointDistVector
    call GetWormMachineOuterProfileDist_Tan(InInvObj,InWormObj,21,TmpPointDistVector,InWormObj%WormInvCurve)
    call FitWormModifyPara_Tan(InInvObj%alphan,TmpPointDistVector%data(3:4,:),InWormObj%CutPara,OutCutPara)
    return
    end subroutine GetWormProfileCutPara_Tan
    !根据误差曲面和机床反调量，得到反求的蜗杆加工参数
    subroutine GetWormProfileCutParaByFaceToothCorrect_TAN(InDevSurfObj, InMachineDevObj, InFaceGearObj,InFaceWormObj,OutCutPara)
    !use convex_hull_graham
    !use iqr_outlier_module
    use vector_array_module
    use TAN_BasicFunction
    use TAN_NumericAlgebra
    use TAN_FaceGear
    !use TAN_NumbericOptimization
    implicit none
    type(CubicSurf_TAN),target::InDevSurfObj
    type(FaceMachineDev_TAN),target:: InMachineDevObj
    type(FaceGear_Tan),target:: InFaceGearObj
    type(FaceWorm_TAN):: InFaceWormObj
    type(FaceCutPara_TAN)::OutCutPara
    type(vector_array_real)::pTmpProfileList
    integer::i
    real,allocatable::pTmpTheta1RRHH(:,:)!6维度，后3维为坐标值    
    real,allocatable::pTmpPitchVec(:,:)!3维度，后3维为坐标值
    real,allocatable::pTempXYRangeTable(:,:)
    real::TmpRotAngle,TmpXMin,TmpXMax
    real::TmpVar
    allocate(pTmpTheta1RRHH(6,15))
    allocate(pTmpPitchVec(3,2))
    call BuildArithmeticList_Tan(InDevSurfObj%vOriginParaList(1),InDevSurfObj%vOriginParaList(InDevSurfObj%vPointNum),pTmpTheta1RRHH(3,:))
    !找节点重合的转角
    pTmpPitchVec(3,1)=InFaceGearObj%HMean
    pTmpPitchVec(2,1)=InFaceGearObj%RMean
    call CalFaceGearTheta1TByRHMachine_Tan(pTmpPitchVec(2,1),pTmpPitchVec(3,1),InFaceGearObj%InvGearPtr,InFaceGearObj,InMachineDevObj,OutOptTheta1= pTmpPitchVec(1,1))
    call CalTheta1AndRRHHByFaceToothCorrect_TAN(pTmpPitchVec(1:3,1),InFaceGearObj%InvGearPtr%rm1,0.0,InDevSurfObj, InMachineDevObj, InFaceGearObj,pTmpPitchVec(1:3,1))
    call CalInvSurfByFaceToothCorrect1Point_Tan(pTmpPitchVec(1,1),pTmpPitchVec(2,1),pTmpPitchVec(3,1),InDevSurfObj, InMachineDevObj, InFaceGearObj, pTmpPitchVec(1:3,2))
    TmpRotAngle=FGetRotAngToYOrigin(pTmpPitchVec(1,2),pTmpPitchVec(2,2))
    !过滤序列
    call pTmpProfileList%init(4,size(pTmpTheta1RRHH,2))!只考虑XY坐标，后两维为距离和对应的蜗杆转角thetaG1
    !根据齿顶齿根进一步确定范围
    allocate(pTempXYRangeTable(2,2))
    pTempXYRangeTable(1:2,1)=InFaceWormObj%WormInvCurve%Cscoef(1:2,1)
    pTempXYRangeTable(1:2,2)=InFaceWormObj%WormInvCurve%Cscoef(1:2,(2*InFaceWormObj%WormInvCurve%PointNum-1))
    !call InFaceGearObj%InvGearPtr%GetPoint(InFaceGearObj%Inv,pTempXYRangeTable(:,1))
    !call InFaceGearObj%InvGearPtr%GetPoint(InFaceGearObj%InvGearPtr%tInDa1,pTempXYRangeTable(:,2))
    TmpXMin=minval(pTempXYRangeTable(1,:))
    TmpXMax=maxval(pTempXYRangeTable(1,:))    
    !生成Theta1RR值，得到渐开线轮廓点
    !初始值
    pTmpTheta1RRHH(2,:)=InFaceGearObj%RMean    
    do i=1,size(pTmpTheta1RRHH,2)
        call CalFaceGearTheta1TByRHMachine_Tan(pTmpTheta1RRHH(2,i),pTmpTheta1RRHH(3,i),InFaceGearObj%InvGearPtr,InFaceGearObj,InMachineDevObj,OutOptTheta1= pTmpTheta1RRHH(1,i))
        call CalTheta1AndRRByFaceToothCorrect_TAN(pTmpTheta1RRHH(1:2,i),pTmpTheta1RRHH(3,i),0.0,InDevSurfObj, InMachineDevObj, InFaceGearObj,pTmpTheta1RRHH(1:2,i))
        call CalInvSurfByFaceToothCorrect1Point_Tan(pTmpTheta1RRHH(1,i),pTmpTheta1RRHH(2,i),pTmpTheta1RRHH(3,i),InDevSurfObj, InMachineDevObj, InFaceGearObj, pTmpTheta1RRHH(4:6,i))
        call RotVectorByAxisAtXY_Tan(TmpRotAngle,pTmpTheta1RRHH(4:5,i),pTmpTheta1RRHH(4:5,i))
        !通过X坐标过滤
        call pTmpProfileList%push_backInXRange(tmpXMin,tmpXMax,pTmpTheta1RRHH(4:5,i))        
    end do
    !获取距离
    call pTmpProfileList%shrink_to_fit()
    do i=1,pTmpProfileList%size
        pTmpProfileList%data(4,i)=0.0
        pTmpProfileList%data(3,i)=FindPointToCubicSplineMinL2DistancePower_Tan(pTmpProfileList%data(1:2,i),&
            InFaceWormObj%WormInvCurve,&
            pTmpProfileList%data(4,i),&
            InOptNormalPlus=InFaceGearObj%InvGearPtr%NormalPlus)
    end do
    !反求蜗杆修整参数
    call FitWormModifyPara_Tan(InFaceGearObj%alphan,pTmpProfileList%data(3:4,:),InFaceWormObj%CutPara,OutCutPara)
    !获取修整坐标
    deallocate(pTmpTheta1RRHH)
    deallocate(pTmpPitchVec)
    deallocate(pTempXYRangeTable)
    call pTmpProfileList%destroy()
    !pTmpPitchVec(1)
    !找转角
    !call Find    
    return
    end subroutine GetWormProfileCutParaByFaceToothCorrect_TAN

end module TAN_FaceWorm