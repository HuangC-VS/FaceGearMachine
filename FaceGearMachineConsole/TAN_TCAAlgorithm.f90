
    !TCA分析算法
    module TAN_TCAAlgorithm
    contains
    !生成曲面UV
    subroutine GenSurfUVGrid_TAN(InUStart,InUEnd,InVStart,InVend,OutUVGrid)
    use TAN_BasicFunction
    use TAN_CubicSurf
    use blas95
    implicit none    
    real::InUStart,InUEnd,InVStart,InVend,OutUVGrid(:,:,:)
    !type(CubicSurf_Tan)::InSurfObj
    integer::TempUCount,TempVCount
    real::i,j
    real,pointer::pTempUList(:),pTempVList(:)
    TempUCount=size(OutUVGrid,2)
    TempVCount=size(OutUVGrid,3)
    allocate(pTempUList(TempUCount))
    allocate(pTempVList(TempVCount))
    call BuildArithmeticList_Tan(InUStart,InUEnd,pTempUList)
    call BuildArithmeticList_Tan(InVStart,InVend,pTempVList)
    do j=1,TempVCount
        call copy(pTempUList,OutUVGrid(1,:,j))
    end do
    do i=1,TempUCount
        call copy(pTempVList,OutUVGrid(2,i,:))
    end do
    !do j=1,InVCount
    !    do i=1,InUCount
    !        OutUVGrid(1,i,j)=InUStart+(i-1)*TempUIncr
    !        OutUVGrid(2,i,j)=InVStart+(j-1)*TempVIncr
    !    end do
    !end do    
    deallocate(pTempUList)
    deallocate(pTempVList)
    return
    end subroutine
    !计算准则距离
    real function FGet4ValueLimitValue_TAN(InVar1,InVar2,InVar3,InVar4,InDivNum) result(ans)
    implicit none
    real::InVar1,InVar2,InVar3,InVar4
    integer::InDivNum
    real,pointer::pTempValueList(:)
    allocate(pTempValueList(4))
    pTempValueList(1)=InVar1
    pTempValueList(2)=InVar2
    pTempValueList(3)=InVar3
    pTempValueList(4)=InVar4
    ans=(maxval(pTempValueList)-minval(pTempValueList))/InDivNum
    deallocate(pTempValueList)
    return
    end function
    !给出网格点的准则距离,用于确定网格点搜寻范围
    subroutine GenSingleGearLimitDist_TAN(InSurfPoints,InCritDirecIndexList,InDivNum,OutLimitDevList,InOptMultiCoef)
    implicit none
    real::InSurfPoints(:,:,:),OutLimitDevList(:)
    real,optional::InOptMultiCoef!可选的乘积系数
    integer::InCritDirecIndexList(:)!要计算的准则偏差坐标标识，1-x方向，2-y方向，3-z方向
    integer::InDivNum(:)!分割点数
    integer::i,TempUCount,TempVCount
    TempUCount=size(InSurfPoints,2)
    TempVCount=size(InSurfPoints,3)
    do i=1,size(InCritDirecIndexList)
        OutLimitDevList(i)=FGet4ValueLimitValue_TAN(InSurfPoints(InCritDirecIndexList(i),1,1),&
            InSurfPoints(InCritDirecIndexList(i),TempUCount,1),&
            InSurfPoints(InCritDirecIndexList(i),TempUCount,TempVCount),&
            InSurfPoints(InCritDirecIndexList(i),1,TempVCount),&
            InDivNum(i))
    end do
    if(present(InOptMultiCoef)) then
        OutLimitDevList=InOptMultiCoef*OutLimitDevList
    end if    
    return
    end subroutine
    !给出两点有向距离
    real function FCalTwoPointDirectedDist_Tan(InToPoint,InFromPoint,InFromPointDirect,InReviseIndexCoef) result(ans)
    use blas95
    implicit none
    real::InToPoint(:),InFromPoint(:),InFromPointDirect(:)
    integer::InReviseIndexCoef!<0 反向，>0不反向
    if (InReviseIndexCoef.le.0) then
        ans=dot(-InFromPointDirect,InToPoint-InFromPoint)

    else
        ans=dot(InFromPointDirect,InToPoint-InFromPoint)
    end if    
    return
    end function
    !给出点到点云距离,以单个FromPoint点为基准，可选是否有方向
    real function FFindSinglePointToPointCloudMinDist_TAN(InFromPoint,&
        InToPointTable,&
        InCritDevList,&
        OutToPointIndex,&
        InOptFromPointNormal,&
        InOptReviseNormalCoef,&
        InOptIsAbsDistNotation) result (ans)
    use TAN_BasicCoef,only:DefaultInfinity
    use TAN_NumericAlgebra,only:IsVectorDevNotBeyondLimit_Tan,FCalTwoPointsDistPower_Tan,FCalTwoPointsDirectedDist_Tan,FCalTwoPointsDist_Tan
    implicit none
    real::InFromPoint(:),InToPointTable(:,:,:)
    real::InCritDevList(:)
    integer::OutToPointIndex(2)
    real,optional::InOptFromPointNormal(:)
    integer,optional::InOptReviseNormalCoef
    integer,optional::InOptIsAbsDistNotation!投影是否是绝对长度标识，有输入则为绝对长度
    real::TempAns
    integer::TempUCount,TempVCount,i,j
    ans=DefaultInfinity
    TempUCount=size(InToPointTable,2)
    TempVCount=size(InToPointTable,3)
    OutToPointIndex(1)=0
    OutToPointIndex(2)=0
    do j=1,TempVCount
        do i=1,TempUCount
            if ((IsVectorDevNotBeyondLimit_Tan(InFromPoint,InToPointTable(:,i,j),InCritDevList))) then
                TempAns=FCalTwoPointsDistPower_Tan(InToPointTable(:,i,j),InFromPoint)
                if (TempAns<ans) then
                    ans=TempAns
                    OutToPointIndex(1)=i
                    OutToPointIndex(2)=j
                end if
            end if
        end do        
    end do
    !ans=sqrt(ans)
    if(ans<DefaultInfinity) then
        if (present(InOptFromPointNormal)) then
            ans=FCalTwoPointsDirectedDist_Tan(InToPointTable(:,OutToPointIndex(1),OutToPointIndex(2)),InFromPoint,InOptFromPointNormal,InOptReviseNormalCoef)
            if (present(InOptIsAbsDistNotation)) then
                ans=abs(ans)
            end if
        else
            ans=FCalTwoPointsDist_Tan(InToPointTable(:,OutToPointIndex(1),OutToPointIndex(2)),InFromPoint)
        end if        
    end if    
    !FCalTwoPointDirectedDist_Tan(InToPoint,InFromPoint,InFromPointDirect,InReviseIndexCoef)
    return
    end function
    !给出点云到点云有向距离
    real function FFindPointCloudToPointCloudMinDirecedDist_TAN(InFromPointTable,&
        InFromPointNormalTable,&
        InToPointTable,&
        InReviseIndexCoef,&
        InCritDevList,&
        OutFromPointIndex,&
        OutToPointIndex) result (ans)
    use TAN_BasicCoef,only:DefaultInfinity
    implicit none
    real::InFromPointTable(:,:,:),InFromPointNormalTable(:,:,:),InToPointTable(:,:,:)
    integer::InReviseIndexCoef
    real::InCritDevList(:)
    integer::OutFromPointIndex(2),OutToPointIndex(2)
    integer,pointer::pTempToPointIndex(:)
    real::TempAns    
    integer::TempUCount,TempVCount,i,j
    allocate(pTempToPointIndex(2))
    TempUCount=size(InFromPointTable,2)
    TempVCount=size(InFromPointTable,3)
    ans=DefaultInfinity
    OutFromPointIndex(1)=0
    OutFromPointIndex(2)=0
    do j=1,TempVCount
        do i=1,TempUCount
            TempAns=FFindSinglePointToPointCloudMinDist_TAN(InFromPointTable(:,i,j),&
                InToPointTable,&
                InCritDevList,&
                pTempToPointIndex,&
                InFromPointNormalTable(:,i,j),&
                InReviseIndexCoef)
            !TempAns=FFindSinglePointToPointCloudMinDist_TAN(InFromPointTable(:,i,j),&
            !    InToPointTable,&
            !    InCritDevList,&
            !    pTempToPointIndex)
            if (TempAns<ans) then
                ans=TempAns
                OutFromPointIndex(1)=i
                OutFromPointIndex(2)=j
                OutToPointIndex(1)=pTempToPointIndex(1)
                OutToPointIndex(2)=pTempToPointIndex(2)
            end if
        end do
    end do    
    return
    end function
    !生成带转角点云
    subroutine GenGearSurfPointCloudWithRotAng_Tan(InRotAng,InRotAxisAndApex,InUVTable,InSurfObj,OutPointTable)
    use TAN_CubicSurf
    use TAN_NumericAlgebra
    implicit none
    real::InRotAng,InRotAxisAndApex(6),InUVTable(:,:,:),OutPointTable(:,:,:)
    type(CubicSurf_Tan)::InSurfObj
    integer::i,j
    do j=1,size(InUVTable,3)
        do i=1,size(InUVTable,2)
            call CalCubicSurfInterpValue_Tan(InUVTable(1,i,j),InUVTable(2,i,j),InSurfObj,OutPointTable(:,i,j))
            call RotVectorByAxisAndOrigin_Tan(InRotAng,OutPointTable(:,i,j),InRotAxisAndApex(1:3),InRotAxisAndApex(4:6),OutPointTable(:,i,j))
        end do
    end do    
    return
    end subroutine
    !生成带转角法方向表
    subroutine GenGearSurfNoramlCloudWithRotAng_Tan(InRotAng,InRotAxisAndApex,InUVTable,InSurfObj,OutNoramlTable)
    use TAN_CubicSurf
    use TAN_NumericAlgebra
    implicit none
    real::InRotAng,InRotAxisAndApex(6),InUVTable(:,:,:),OutNoramlTable(:,:,:)
    type(CubicSurf_Tan)::InSurfObj
    integer::i,j
    do j=1,size(InUVTable,3)
        do i=1,size(InUVTable,2)
            call CalCubicSurfNormalVector_Tan(InUVTable(1,i,j),InUVTable(2,i,j),InSurfObj,OutNoramlTable(:,i,j))
            call RotVectorByAxis_Tan(InRotAng,OutNoramlTable(:,i,j),InRotAxisAndApex(1:3),OutNoramlTable(:,i,j))
        end do
    end do    
    return
    end subroutine
    !找网格范围内最近点
    real function SearchMinDirecedDistUVBySingleGrid_TAN(InPinionUVRange,&
        InGearUVRange,&
        InPinionUVDivCount,&
        InGearUVDivCount,&
        InPinionRotAng,&
        InPinionRotAxisAndApex,&
        InGearRotAng,&
        InGearRotAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        InNoramlReviseIndexCoef,&
        OutPinionUV,&
        OutGearUV) result(ans)
    use TAN_CubicSurf,only:CubicSurf_Tan
    implicit none
    real::InPinionUVRange(2,2),InGearUVRange(2,2),InPinionRotAng,InPinionRotAxisAndApex(:),InGearRotAng,InGearRotAxisAndApex(:)
    type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
    integer::InPinionUVDivCount(2),InGearUVDivCount(2),InNoramlReviseIndexCoef
    real::OutPinionUV(2),OutGearUV(2)
    real,pointer::pTempPinionUVGrid(:,:,:),pTempGearUVGrid(:,:,:)
    real,pointer::pTempPinionPoint(:,:,:),pTempGearPoint(:,:,:),pTempGearNormal(:,:,:)
    real,pointer::pTempDevCrit(:)
    integer,pointer::pTempXYZCountList(:),pTempMinDistUVIndex(:,:)
    allocate(pTempPinionUVGrid(2,InPinionUVDivCount(1),InPinionUVDivCount(2)))
    allocate(pTempGearUVGrid(2,InGearUVDivCount(1),InGearUVDivCount(2)))
    allocate(pTempPinionPoint(3,InPinionUVDivCount(1),InPinionUVDivCount(2)))
    allocate(pTempGearPoint(3,InGearUVDivCount(1),InGearUVDivCount(2)))
    allocate(pTempGearNormal(3,InGearUVDivCount(1),InGearUVDivCount(2)))
    allocate(pTempDevCrit(3))
    allocate(pTempXYZCountList(3))
    allocate(pTempMinDistUVIndex(2,2))
    !生成UV网格
    call GenSurfUVGrid_TAN(InPinionUVRange(1,1),InPinionUVRange(2,1),InPinionUVRange(1,2),InPinionUVRange(2,2),pTempPinionUVGrid)
    call GenSurfUVGrid_TAN(InGearUVRange(1,1),InGearUVRange(2,1),InGearUVRange(1,2),InGearUVRange(2,2),pTempGearUVGrid)
    call GenGearSurfPointCloudWithRotAng_Tan(InPinionRotAng,InPinionRotAxisAndApex,pTempPinionUVGrid,InPinionSurfObj,pTempPinionPoint)
    call GenGearSurfPointCloudWithRotAng_Tan(InGearRotAng,InGearRotAxisAndApex,pTempGearUVGrid,InGearSurfObj,pTempGearPoint)
    call GenGearSurfNoramlCloudWithRotAng_Tan(InGearRotAng,InGearRotAxisAndApex,pTempGearUVGrid,InGearSurfObj,pTempGearNormal)
    pTempXYZCountList(1:2)=InGearUVDivCount(1)
    pTempXYZCountList(3)=InGearUVDivCount(2)
    call GenSingleGearLimitDist_TAN(pTempGearPoint,[1,2,3],pTempXYZCountList,pTempDevCrit,3.)
    pTempDevCrit=maxval(pTempDevCrit)
    if(pTempDevCrit(1)<1d0) then
        pTempDevCrit=1d0
    end if    
    ans=FFindPointCloudToPointCloudMinDirecedDist_TAN(pTempGearPoint,&
            pTempGearNormal,&
            pTempPinionPoint,&
            InNoramlReviseIndexCoef,&
            pTempDevCrit,&
            pTempMinDistUVIndex(:,1),&
            pTempMinDistUVIndex(:,2))
    OutPinionUV=pTempPinionUVGrid(:,pTempMinDistUVIndex(1,2),pTempMinDistUVIndex(2,2))
    OutGearUV=pTempGearUVGrid(:,pTempMinDistUVIndex(1,1),pTempMinDistUVIndex(2,1))
    deallocate(pTempPinionUVGrid)
    deallocate(pTempGearUVGrid)
    deallocate(pTempPinionPoint)
    deallocate(pTempGearPoint)
    deallocate(pTempGearNormal)
    deallocate(pTempDevCrit)
    deallocate(pTempXYZCountList)
    deallocate(pTempMinDistUVIndex)
    end function
    !多层网格搜索
  
    real function SearchMinDirecedDistUVByMultiGrid_TAN(InPinionUVRange,&
        InGearUVRange,&
        InPinionUVDivCount,&
        InGearUVDivCount,&
        InPinionRotAng,&
        InPinionRotAxisAndApex,&
        InGearRotAng,&
        InGearRotAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        InNoramlReviseIndexCoef,&
        OutPinionUV,&
        OutGearUV,&
        InOptSearchLayerCount,&
        InOptSearchRangeDivCoefTable) result(ans)
    use TAN_CubicSurf,only:CubicSurf_Tan
    use TAN_BasicFunction,only:GenValueRangeByCenterAndIncre_TAN
    implicit none
    real::InPinionUVRange(2,2),InGearUVRange(2,2),InPinionRotAng,InPinionRotAxisAndApex(:),InGearRotAng,InGearRotAxisAndApex(:)
    type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
    integer::InPinionUVDivCount(2),InGearUVDivCount(2),InNoramlReviseIndexCoef
    real::OutPinionUV(2),OutGearUV(2)
    integer,optional::InOptSearchLayerCount
    real,optional::InOptSearchRangeDivCoefTable(2,2)
    integer::TempSearchLayerCount
    real,pointer::TempSearchDivCoefTable(:,:)
    integer::i
    real,parameter::TempMinValueLimit=0d0,TempMaxValueLimit=1d0
    !real,pointer::pTempPinionUVGrid(:,:,:),pTempGearUVGrid(:,:,:)
    !real,pointer::pTempPinionPoint(:,:,:),pTempGearPoint(:,:,:),pTempGearNormal(:,:,:)
    !real,pointer::pTempDevCrit(:)
    !integer,pointer::pTempXYZCountList(:),pTempMinDistUVIndex(:,:)
    real,pointer::pTempStorage(:,:)
    real,pointer::TempUVIncre(:,:)!记录每一步搜寻范围
    real,pointer::TempPinionUVRange(:,:)
    real,pointer::TempGearUVRange(:,:)
    allocate(pTempStorage(2,8))
    TempUVIncre=>pTempStorage(1:2,1:2)!尾标1-小轮，2-大轮
    TempPinionUVRange=>pTempStorage(1:2,3:4)
    TempGearUVRange=>pTempStorage(1:2,5:6)
    TempSearchDivCoefTable=>pTempStorage(1:2,7:8)
    if (present(InOptSearchLayerCount)) then
        TempSearchLayerCount=InOptSearchLayerCount
    else
        TempSearchLayerCount=1
    end if
    if (present(InOptSearchRangeDivCoefTable)) then
        TempSearchDivCoefTable=InOptSearchRangeDivCoefTable
    else
        TempSearchDivCoefTable(1,1)=(InPinionUVDivCount(1)-1)
        TempSearchDivCoefTable(2,1)=(InPinionUVDivCount(2)-1)
        TempSearchDivCoefTable(1,2)=(InGearUVDivCount(1)-1)
        TempSearchDivCoefTable(2,2)=(InGearUVDivCount(2)-1)
    end if
    TempPinionUVRange=InPinionUVRange
    TempGearUVRange=InGearUVRange
    do i=1,TempSearchLayerCount
        ans=SearchMinDirecedDistUVBySingleGrid_TAN(TempPinionUVRange,&
                TempGearUVRange,&
                InPinionUVDivCount,&
                InGearUVDivCount,&
                InPinionRotAng,&
                InPinionRotAxisAndApex,&
                InGearRotAng,&
                InGearRotAxisAndApex,&
                InPinionSurfObj,&
                InGearSurfObj,&
                InNoramlReviseIndexCoef,&
                OutPinionUV,&
                OutGearUV)
        TempUVIncre(1,1)=(TempPinionUVRange(2,1)-TempPinionUVRange(1,1))/TempSearchDivCoefTable(1,1)
        TempUVIncre(2,1)=(TempPinionUVRange(2,2)-TempPinionUVRange(1,2))/TempSearchDivCoefTable(2,1)
        TempUVIncre(1,2)=(TempGearUVRange(2,1)-TempGearUVRange(1,1))/TempSearchDivCoefTable(1,2)
        TempUVIncre(2,2)=(TempGearUVRange(2,2)-TempGearUVRange(1,2))/TempSearchDivCoefTable(2,2)
        call GenValueRangeByCenterAndIncre_TAN(OutPinionUV(1),TempUVIncre(1,1),TempPinionUVRange(:,1),TempMinValueLimit,TempMaxValueLimit)
        call GenValueRangeByCenterAndIncre_TAN(OutPinionUV(2),TempUVIncre(2,1),TempPinionUVRange(:,2),TempMinValueLimit,TempMaxValueLimit)
        call GenValueRangeByCenterAndIncre_TAN(OutGearUV(1),TempUVIncre(1,2),TempGearUVRange(:,1),TempMinValueLimit,TempMaxValueLimit)
        call GenValueRangeByCenterAndIncre_TAN(OutGearUV(2),TempUVIncre(2,2),TempGearUVRange(:,2),TempMinValueLimit,TempMaxValueLimit)
    end do    
    deallocate(pTempStorage)
    return
    end function
    !网格进行搜寻,网格点和最优化混合的方式
    !通过最优化法计算单个网格最近有向距离，对小轮面进行离散
    real function SearchMinDirecedDistUVBySingleGridByOptimization_TAN(InPinionUVRange,&
        InGearUVRange,&
        InPinionUVDivCount,&!到达面离散点数,1维数组，1-U向分割数，2-V向分割数
        InPinionRotAng,&
        InPinionRotAxisAndApex,&
        InGearRotAng,&
        InGearRotAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        !InUVDivSurfNotation,& 离散面标识符，在哪个面离散
        InNoramlReviseIndexCoef,&
        OutPinionUV,&
        OutGearUV) result(ans)
    use TAN_CubicSurf,only:CubicSurf_Tan,FindPointToCubicSurfMinL2DirectedDistance_Tan
    use TAN_BasicCoef,only:DefaultInfinity
    implicit none
    real::InPinionUVRange(2,2),InGearUVRange(2,2),InPinionRotAng,InPinionRotAxisAndApex(:),InGearRotAng,InGearRotAxisAndApex(:)
    type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
    integer::InPinionUVDivCount(2),InNoramlReviseIndexCoef
    real::OutPinionUV(2),OutGearUV(2)
    real,pointer::pRealVecStorage(:)
    real,pointer::pTempPinionSurfUVGrid(:,:,:),pTempPinionSurfUVGridPoint(:,:,:)
    real,pointer::TempGearRotPara(:),TempGearUV(:),TempMinGearUV(:)
    real::TempMinDist
    integer::i,j
    allocate(pTempPinionSurfUVGrid(2,InPinionUVDivCount(1),InPinionUVDivCount(2)))
    allocate(pTempPinionSurfUVGridPoint(3,InPinionUVDivCount(1),InPinionUVDivCount(2)))
    allocate(pRealVecStorage(11))
    TempGearRotPara=>pRealVecStorage(1:7)
    TempGearRotPara(1)=InGearRotAng
    TempGearRotPara(2:7)=InGearRotAxisAndApex
    !求单点最短距离时，齿轮面UV的初值
    OutGearUV(1)=(InGearUVRange(1,1)+InGearUVRange(2,1))/2
    OutGearUV(2)=(InGearUVRange(1,2)+InGearUVRange(2,2))/2
    !生成UV参数网格
    call GenSurfUVGrid_TAN(InPinionUVRange(1,1),InPinionUVRange(2,1),InPinionUVRange(1,2),InPinionUVRange(2,2),pTempPinionSurfUVGrid)
    !应当用大轮齿面去搜寻？因为小轮齿面点较宽？
    call GenGearSurfPointCloudWithRotAng_Tan(InPinionRotAng,InPinionRotAxisAndApex,pTempPinionSurfUVGrid,InPinionSurfObj,pTempPinionSurfUVGridPoint)
    TempGearUV=>pRealVecStorage(8:9)
    TempMinGearUV=>pRealVecStorage(10:11)
    TempMinGearUV=OutGearUV
    ans=DefaultInfinity
    !TempMinDist=DefaultInfinity
    !根据UV参数网格依次搜寻最小有向距离点
    do j=1,InPinionUVDivCount(2)
        do i=1,InPinionUVDivCount(1)
            TempGearUV=OutGearUV
            TempMinDist=FindPointToCubicSurfMinL2DirectedDistance_Tan(pTempPinionSurfUVGridPoint(:,i,j),&
                InGearSurfObj,&
                InNoramlReviseIndexCoef,&
                TempGearUV,&
                InOptSurfRotParaList=TempGearRotPara,&
                InOptSurfSearchGrid=InGearUVRange)
            if (TempMinDist<ans) then
                ans=TempMinDist
                TempMinGearUV=TempGearUV
                OutPinionUV=pTempPinionSurfUVGrid(:,i,j)
            end if            
        end do
    end do
    OutGearUV=TempMinGearUV
    deallocate(pTempPinionSurfUVGrid)
    deallocate(pTempPinionSurfUVGridPoint)
    deallocate(pRealVecStorage)
    return
    end function
    !通过最优化法计算单个网格最近有向距离，对大轮面进行离散
    real function SearchMinDirecedDistUVBySingleGridByOptimizationGearBase_TAN(InPinionUVRange,&
        InGearUVRange,&
        InGearUVDivCount,&!起始面离散点数,1维数组，1-U向分割数，2-V向分割数
        InPinionRotAng,&
        InPinionRotAxisAndApex,&
        InGearRotAng,&
        InGearRotAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        !InUVDivSurfNotation,& 离散面标识符，在哪个面离散
        InPinionNoramlReviseIndexCoef,&
        OutPinionUV,&
        OutGearUV) result(ans)
    use TAN_CubicSurf,only:CubicSurf_Tan,FindPointToCubicSurfMinL2DirectedDistance_Tan
    use TAN_BasicCoef,only:DefaultInfinity
    implicit none
    real::InPinionUVRange(2,2),InGearUVRange(2,2),InPinionRotAng,InPinionRotAxisAndApex(:),InGearRotAng,InGearRotAxisAndApex(:)
    type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
    integer::InGearUVDivCount(2),InPinionNoramlReviseIndexCoef
    real::OutPinionUV(2),OutGearUV(2)
    real,pointer::pRealVecStorage(:)
    real,pointer::pTempGearSurfUVGrid(:,:,:),pTempGearSurfUVGridPoint(:,:,:)
    real,pointer::TempPinionRotPara(:),TempPinionUV(:),TempMinPinionUV(:)
    real::TempMinDist
    integer::i,j
    allocate(pTempGearSurfUVGrid(2,InGearUVDivCount(1),InGearUVDivCount(2)))
    allocate(pTempGearSurfUVGridPoint(3,InGearUVDivCount(1),InGearUVDivCount(2)))
    allocate(pRealVecStorage(11))
    TempPinionRotPara=>pRealVecStorage(1:7)
    TempPinionRotPara(1)=InPinionRotAng
    TempPinionRotPara(2:7)=InPinionRotAxisAndApex
    !求单点最短距离时，齿轮面UV的初值
    OutPinionUV(1)=(InPinionUVRange(1,1)+InPinionUVRange(2,1))/2
    OutPinionUV(2)=(InPinionUVRange(1,2)+InPinionUVRange(2,2))/2
    !生成UV参数网格
    call GenSurfUVGrid_TAN(InGearUVRange(1,1),InGearUVRange(2,1),InGearUVRange(1,2),InGearUVRange(2,2),pTempGearSurfUVGrid)
    !应当用大轮齿面去搜寻？因为小轮齿面点较宽？
    call GenGearSurfPointCloudWithRotAng_Tan(InGearRotAng,InGearRotAxisAndApex,pTempGearSurfUVGrid,InGearSurfObj,pTempGearSurfUVGridPoint)
    TempPinionUV=>pRealVecStorage(8:9)
    TempMinPinionUV=>pRealVecStorage(10:11)
    TempMinPinionUV=OutPinionUV
    ans=DefaultInfinity
    !TempMinDist=DefaultInfinity
    !根据UV参数网格依次搜寻最小有向距离点
    do j=1,InGearUVDivCount(2)
        do i=1,InGearUVDivCount(1)
            TempPinionUV=OutPinionUV
            TempMinDist=FindPointToCubicSurfMinL2DirectedDistance_Tan(pTempGearSurfUVGridPoint(:,i,j),&
                InPinionSurfObj,&
                InPinionNoramlReviseIndexCoef,&!本来应该离散到达面，但这里离散的是起始面，是否需要反向？
                TempPinionUV,&
                InOptSurfRotParaList=TempPinionRotPara,&
                InOptSurfSearchGrid=InPinionUVRange)
            if (TempMinDist<ans) then
                ans=TempMinDist
                TempMinPinionUV=TempPinionUV
                OutGearUV=pTempGearSurfUVGrid(:,i,j)
            end if            
        end do
    end do
    OutPinionUV=TempMinPinionUV
    deallocate(pTempGearSurfUVGrid)
    deallocate(pTempGearSurfUVGridPoint)
    deallocate(pRealVecStorage)
    return
    end function
    !多层网格搜索通过最优算法找最近点
    real function SearchMinDirecedDistUVByMultiGridByOptimization_TAN(InPinionUVRange,&
        InGearUVRange,&
        InUVDivCount,&
        InPinionRotAng,&
        InPinionRotAxisAndApex,&
        InGearRotAng,&
        InGearRotAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        InNoramlReviseIndexCoef,&
        OutPinionUV,&
        OutGearUV,&
        InOptSearchLayerCount,&
        InOptSearchRangeDivCoefTable,&!每轮搜寻小轮和大轮UV向缩减的比值，默认取小轮每一层的最小分割区间
        InOptDiscreteSurfNotation) & !离散面标识,0-小轮离散，大轮为源面；1-大轮离散，小轮为源面
        result(ans)
    use TAN_CubicSurf,only:CubicSurf_Tan
    use TAN_BasicFunction,only:GenValueRangeByCenterAndIncre_TAN
    implicit none    
    real::InPinionUVRange(2,2),InGearUVRange(2,2),InPinionRotAng,InPinionRotAxisAndApex(:),InGearRotAng,InGearRotAxisAndApex(:)
    type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
    integer::InUVDivCount(2),InNoramlReviseIndexCoef
    real::OutPinionUV(2),OutGearUV(2)
    integer,optional::InOptSearchLayerCount,InOptDiscreteSurfNotation
    real,optional::InOptSearchRangeDivCoefTable(2,2)
    integer::i,TempSearchLayerCount,TemptDiscreteSurfNotation
    real,pointer::pTempStorageTable(:,:)
    real,pointer::TempSearchDivCoefTable(:,:)
    real,pointer::TempPinionUVRange(:,:),TempGearUVRange(:,:),TempUVIncre(:,:)!每一层搜寻时的UV范围   
    real,parameter::TempMinValueLimit=0d0,TempMaxValueLimit=1d0!生成搜寻区间时UV的上下限
    
    !程序体
    allocate(pTempStorageTable(2,8))
    TempSearchDivCoefTable=>pTempStorageTable(1:2,1:2)
    TempPinionUVRange=>pTempStorageTable(:,3:4)
    TempGearUVRange=>pTempStorageTable(:,5:6)
    TempUVIncre=>pTempStorageTable(1:2,7:8)
    !定义搜寻层数
    if (present(InOptSearchLayerCount)) then
        TempSearchLayerCount=InOptSearchLayerCount
    else
        TempSearchLayerCount=1
    end if
    !定义每次搜寻缩减的比例系数
    if (present(InOptSearchRangeDivCoefTable)) then
        TempSearchDivCoefTable=InOptSearchRangeDivCoefTable
    else
        TempSearchDivCoefTable(1,1)=(InUVDivCount(1)-1)
        TempSearchDivCoefTable(2,1)=(InUVDivCount(2)-1)
        TempSearchDivCoefTable(1,2)=(InUVDivCount(1)-1)
        TempSearchDivCoefTable(2,2)=(InUVDivCount(2)-1)
    end if
    !定义离散面
    if(present(InOptDiscreteSurfNotation)) then
        TemptDiscreteSurfNotation=InOptDiscreteSurfNotation
    else
        TemptDiscreteSurfNotation=0
    end if 
    TempPinionUVRange=InPinionUVRange
    TempGearUVRange=InGearUVRange
    do i=1,TempSearchLayerCount
        if(TemptDiscreteSurfNotation==0) then
            ans = SearchMinDirecedDistUVBySingleGridByOptimization_TAN(TempPinionUVRange,&
                    TempGearUVRange,&
                    InUVDivCount,&
                    InPinionRotAng,&
                    InPinionRotAxisAndApex,&
                    InGearRotAng,&
                    InGearRotAxisAndApex,&
                    InPinionSurfObj,&
                    InGearSurfObj,&
                    InNoramlReviseIndexCoef,&
                    OutPinionUV,&
                    OutGearUV)
        else
            ans = SearchMinDirecedDistUVBySingleGridByOptimizationGearBase_TAN(TempPinionUVRange,&
                    TempGearUVRange,&
                    InUVDivCount,&
                    InPinionRotAng,&
                    InPinionRotAxisAndApex,&
                    InGearRotAng,&
                    InGearRotAxisAndApex,&
                    InPinionSurfObj,&
                    InGearSurfObj,&
                    InNoramlReviseIndexCoef,&
                    OutPinionUV,&
                    OutGearUV)
        end if
        TempUVIncre(1,1)=(TempPinionUVRange(2,1)-TempPinionUVRange(1,1))/TempSearchDivCoefTable(1,1)
        TempUVIncre(2,1)=(TempPinionUVRange(2,2)-TempPinionUVRange(1,2))/TempSearchDivCoefTable(2,1)
        TempUVIncre(1,2)=(TempGearUVRange(2,1)-TempGearUVRange(1,1))/TempSearchDivCoefTable(1,2)
        TempUVIncre(2,2)=(TempGearUVRange(2,2)-TempGearUVRange(1,2))/TempSearchDivCoefTable(2,2)
        call GenValueRangeByCenterAndIncre_TAN(OutPinionUV(1),TempUVIncre(1,1),TempPinionUVRange(:,1),TempMinValueLimit,TempMaxValueLimit)
        call GenValueRangeByCenterAndIncre_TAN(OutPinionUV(2),TempUVIncre(2,1),TempPinionUVRange(:,2),TempMinValueLimit,TempMaxValueLimit)
        call GenValueRangeByCenterAndIncre_TAN(OutGearUV(1),TempUVIncre(1,2),TempGearUVRange(:,1),TempMinValueLimit,TempMaxValueLimit)
        call GenValueRangeByCenterAndIncre_TAN(OutGearUV(2),TempUVIncre(2,2),TempGearUVRange(:,2),TempMinValueLimit,TempMaxValueLimit)
    end do  
    deallocate(pTempStorageTable)
    return
    !integer::TempSearchLayerCount
    !real,pointer::TempSearchDivCoefTable(:,:)
    !integer::i
    !real,parameter::TempMinValueLimit=0d0,TempMaxValueLimit=1d0
    !!real,pointer::pTempPinionUVGrid(:,:,:),pTempGearUVGrid(:,:,:)
    !!real,pointer::pTempPinionPoint(:,:,:),pTempGearPoint(:,:,:),pTempGearNormal(:,:,:)
    !!real,pointer::pTempDevCrit(:)
    !!integer,pointer::pTempXYZCountList(:),pTempMinDistUVIndex(:,:)
    !real,pointer::pTempStorage(:,:)
    !real,pointer::TempUVIncre(:,:)!记录每一步搜寻范围
    !real,pointer::TempPinionUVRange(:,:)
    !real,pointer::TempGearUVRange(:,:)
    !allocate(pTempStorage(2,8))
    !TempUVIncre=>pTempStorage(1:2,1:2)!尾标1-小轮，2-大轮
    !TempPinionUVRange=>pTempStorage(1:2,3:4)
    !TempGearUVRange=>pTempStorage(1:2,5:6)
    !TempSearchDivCoefTable=>pTempStorage(1:2,7:8)
    !if (present(InOptSearchLayerCount)) then
    !    TempSearchLayerCount=InOptSearchLayerCount
    !else
    !    TempSearchLayerCount=1
    !end if
    !if (present(InOptSearchRangeDivCoefTable)) then
    !    TempSearchDivCoefTable=InOptSearchRangeDivCoefTable
    !else
    !    TempSearchDivCoefTable(1,1)=(InPinionUVDivCount(1)-1)
    !    TempSearchDivCoefTable(2,1)=(InPinionUVDivCount(1)-1)
    !    TempSearchDivCoefTable(1,2)=(InPinionUVDivCount(1)-1)
    !    TempSearchDivCoefTable(2,2)=(InPinionUVDivCount(1)-1)
    !end if
    !TempPinionUVRange=InPinionUVRange
    !TempGearUVRange=InGearUVRange
    !do i=1,TempSearchLayerCount
    !    ans=SearchMinDirecedDistUVBySingleGrid_TAN(TempPinionUVRange,&
    !            TempGearUVRange,&
    !            InPinionUVDivCount,&
    !            InGearUVDivCount,&
    !            InPinionRotAng,&
    !            InPinionRotAxisAndApex,&
    !            InGearRotAng,&
    !            InGearRotAxisAndApex,&
    !            InPinionSurfObj,&
    !            InGearSurfObj,&
    !            InNoramlReviseIndexCoef,&
    !            OutPinionUV,&
    !            OutGearUV)
    !    TempUVIncre(1,1)=(TempPinionUVRange(2,1)-TempPinionUVRange(1,1))/TempSearchDivCoefTable(1,1)
    !    TempUVIncre(2,1)=(TempPinionUVRange(2,2)-TempPinionUVRange(1,2))/TempSearchDivCoefTable(2,1)
    !    TempUVIncre(1,2)=(TempGearUVRange(2,1)-TempGearUVRange(1,1))/TempSearchDivCoefTable(1,2)
    !    TempUVIncre(2,2)=(TempGearUVRange(2,2)-TempGearUVRange(1,2))/TempSearchDivCoefTable(2,2)
    !    call GenValueRangeByCenterAndIncre_TAN(OutPinionUV(1),TempUVIncre(1,1),TempPinionUVRange(:,1),TempMinValueLimit,TempMaxValueLimit)
    !    call GenValueRangeByCenterAndIncre_TAN(OutPinionUV(2),TempUVIncre(2,1),TempPinionUVRange(:,2),TempMinValueLimit,TempMaxValueLimit)
    !    call GenValueRangeByCenterAndIncre_TAN(OutGearUV(1),TempUVIncre(1,2),TempGearUVRange(:,1),TempMinValueLimit,TempMaxValueLimit)
    !    call GenValueRangeByCenterAndIncre_TAN(OutGearUV(2),TempUVIncre(2,2),TempGearUVRange(:,2),TempMinValueLimit,TempMaxValueLimit)
    !end do    
    !deallocate(pTempStorage)
    return
    end function
    !找1处最短距离并给出错误码
    subroutine CalOneAngContBySurfDist_Tan(InPinionRotAngAxisAndApex,&
        InGearRotAngAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        IOInitialUVPointList,&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
        OutErrorCode,&
        InOptIsReviseTarget)!是否更改源面与目标面,1-进行更改
    use TAN_CubicSurf
    implicit none
    real::InPinionRotAngAxisAndApex(:),InGearRotAngAxisAndApex(:)
    real::IOInitialUVPointList(:)
    integer,optional::InOptIsReviseTarget
    real,pointer::pTempUVPointList(:)
    integer::OutErrorCode
    type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
    allocate(pTempUVPointList(11))    
    !if(present(InOptIsReviseTarget)) then
    !    pTempUVPointList(2:3) = IOInitialUVPointList(4:5)
    !    pTempUVPointList(4:5) = IOInitialUVPointList(2:3)
    !    IOInitialUVPointList(1) = FindSurfToSurfMinL2DirectedDistance_Tan(InGearSurfObj,&
    !        InPinionSurfObj,&
    !        1,&
    !        pTempUVPointList(2:),&
    !        InGearRotAngAxisAndApex,&
    !        InPinionRotAngAxisAndApex,&
    !        OutErrorCode)
    !    !if (OutErrorCode==0) then
    !        IOInitialUVPointList(2:3)=pTempUVPointList(4:5)            
    !        IOInitialUVPointList(4:5)=pTempUVPointList(2:3)
    !        IOInitialUVPointList(6:8)=pTempUVPointList(9:11)
    !        IOInitialUVPointList(9:11)=pTempUVPointList(6:8)        
    !    !end if   
    !else
    !    !pTempUVPointList(2:5) = IOInitialUVPointList(2:5)
    !    !pTempUVPointList(1) = FindSurfToSurfMinL2DirectedDistance_Tan(InPinionSurfObj,&
    !    !    InGearSurfObj,&
    !    !    -1,&
    !    !    pTempUVPointList(2:),&
    !    !    InPinionRotAngAxisAndApex,&
    !    !    InGearRotAngAxisAndApex,&
    !    !    OutErrorCode)
    !    !IOInitialUVPointList(1:11) = pTempUVPointList
    !    IOInitialUVPointList(1) = FindSurfToSurfMinL2DirectedDistance_Tan(InPinionSurfObj,&
    !        InGearSurfObj,&
    !        1,&
    !        IOInitialUVPointList(2:),&
    !        InPinionRotAngAxisAndApex,&
    !        InGearRotAngAxisAndApex,&
    !        OutErrorCode)
    !    !!没有错误才赋值
    !    !if (OutErrorCode==0) then
    !    !    IOInitialUVPointList(1:11) = pTempUVPointList
    !    !end if   
    !end if    
    IOInitialUVPointList(1) = FindSurfToSurfMinL2DirectedDistance_Tan(InPinionSurfObj,&
    InGearSurfObj,&
    1,&
    IOInitialUVPointList(2:),&
    InPinionRotAngAxisAndApex,&
    InGearRotAngAxisAndApex,&
    OutErrorCode)
    !write(6,*) pTempUVPointList(1:3)
    deallocate(pTempUVPointList)
    return
    end subroutine
    !通过外延定初值
    subroutine CalInitialUVValueByLinearExtend_Tan(InRotAng2,InRotAng0,InRotAng1,InUV0,InUV1,OutUV2)
    use TAN_NumericSolveEqu
    use TAN_BasicFunction
    implicit none
    real::InRotAng2,InRotAng0,InRotAng1,InUV0(:),InUV1(:)
    real::OutUV2(:)
    integer::i
    call CalPredictExtendValueListByLinear_Tan(InRotAng2,InRotAng0,InRotAng1,InUV0,InUV1,OutUV2)    
    do i=1,size(InUV0)
        call SetUpAndDownLimitValue_Tan(0d0,1d0,OutUV2(i))
        !防止NaN值
        if (OutUV2(i) .ne. OutUV2(i)) then
            OutUV2(i)=InUV1(i)
        end if        
    end do
    return
    end subroutine

    !通过换源面与目标面去除错误
    subroutine CalOneAngContBySurfDistWithTargetModify_Tan(InPinionRotAngAxisAndApex,&
        InGearRotAngAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        IOInitialUVPointList,&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
        OutErrorCode)!是否更改源面与目标面,1-进行更改
    use TAN_CubicSurf
    implicit none
    real::InPinionRotAngAxisAndApex(:),InGearRotAngAxisAndApex(:)
    type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
    real::IOInitialUVPointList(:)    
    integer::OutErrorCode
    real,pointer::pTempUVPointList(:,:)
    allocate(pTempUVPointList(11,2))
    pTempUVPointList=0d0
    pTempUVPointList(:,1)=IOInitialUVPointList
    call CalOneAngContBySurfDist_Tan(InPinionRotAngAxisAndApex,&
        InGearRotAngAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        pTempUVPointList(:,1),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
        OutErrorCode)
    !write(6,*) InPinionRotAngAxisAndApex(1)
    !write(6,*) InGearRotAngAxisAndApex(1)
    if (OutErrorCode>0) then
        pTempUVPointList(:,2)=IOInitialUVPointList
        call CalOneAngContBySurfDist_Tan(InPinionRotAngAxisAndApex,&
            InGearRotAngAxisAndApex,&
            InPinionSurfObj,&
            InGearSurfObj,&
            pTempUVPointList(:,2),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
            OutErrorCode,&
            1)
        if (pTempUVPointList(1,2)<pTempUVPointList(1,1)) then
            IOInitialUVPointList=pTempUVPointList(:,2)
        else
            IOInitialUVPointList=pTempUVPointList(:,1)
        end if
    else
        IOInitialUVPointList=pTempUVPointList(:,1)
    end if
    !write(6,*) IOInitialUVPointList(1)
    deallocate(pTempUVPointList)
    return
    end subroutine      
    !基于两初始点迭代计算
    subroutine CalOneAngContBySurfDistWithTwoInitialPoint_Tan(InPinionRotAngAxisAndApex,&
        InGearRotAngAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        InRotAng0,&
        InRotAng1,&
        InInitialUV0,&
        InInitialUV1,&
        OutUVPointList,&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
        OutErrorCode)
    use TAN_CubicSurf
    implicit none
    real::InPinionRotAngAxisAndApex(:),InGearRotAngAxisAndApex(:)
    type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
    real::InRotAng0,InRotAng1,InInitialUV0(:),InInitialUV1(:)
    real::OutUVPointList(:)    
    integer::OutErrorCode
    real,pointer::pTempUVPointList(:)
    !找初值
    allocate(pTempUVPointList(11))
    call CalInitialUVValueByLinearExtend_Tan(InPinionRotAngAxisAndApex(1),InRotAng0,InRotAng1,InInitialUV0,InInitialUV1,pTempUVPointList(2:5))
    call CalOneAngContBySurfDistWithTargetModify_Tan(InPinionRotAngAxisAndApex,&
        InGearRotAngAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        pTempUVPointList,&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
        OutErrorCode)
    OutUVPointList=pTempUVPointList
    deallocate(pTempUVPointList)
    return
    end subroutine
    !边缘接触时TCA
    subroutine CalContPointOnEdge_TAN(InPinionRotAngAxisAndApex,&
        InGearRotAngAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        InEdgeNotation,&!边缘标识符号，10-小轮PinionSurf中u=0，11小轮PinionSurf中u=1，20-小轮PinionSurf中v=0，21-小轮PinionSurf中v=1，3-大轮u，4-大轮v
        OutUVPointList)!11维度，2-5维为初值
    use TAN_NumericAlgebra
    use TAN_CubicSurf
    use TAN_CubicSpline
    implicit none
    real,target::InPinionRotAngAxisAndApex(:),InGearRotAngAxisAndApex(:)
    type(CubicSurf_Tan),target::InPinionSurfObj,InGearSurfObj
    type(Spline_Tan)::TempEdgeSpline
    type(CubicSurf_Tan),pointer::TempSurfObjPtr
    integer::InEdgeNotation
    real::OutUVPointList(11)
    real,pointer::pTempSplineMinDistPara(:)
    integer::TempEdgeNotation
    type(CubicSurf_Tan),pointer::TempSplinePtr,TempOriginSurfPtr
    real,pointer::TempSplineRotPtr(:),TempSurfRotPtr(:)
    integer,pointer::pTempSplineToSurfParaMap(:)
    allocate(pTempSplineMinDistPara(9))
    allocate(pTempSplineToSurfParaMap(9))

    if(InEdgeNotation<23) then
        TempSplinePtr=>InPinionSurfObj
        TempOriginSurfPtr=>InGearSurfObj
        TempSplineRotPtr=>InPinionRotAngAxisAndApex
        TempSurfRotPtr=>InGearRotAngAxisAndApex
        TempEdgeNotation=InEdgeNotation
        pTempSplineToSurfParaMap(2:9)=[4,5,6,7,8,9,10,11]
        select case(InEdgeNotation)
        case(10)
            OutUVPointList(2)=0d0
            pTempSplineToSurfParaMap(1)=3
        case(11)
            OutUVPointList(2)=1d0
            pTempSplineToSurfParaMap(1)=3
        case(20)  
            OutUVPointList(3)=0d0
            pTempSplineToSurfParaMap(1)=2
        case(21)
            OutUVPointList(3)=1d0
            pTempSplineToSurfParaMap(1)=2
        end select
    else
        TempEdgeNotation=InEdgeNotation-20
        TempSplinePtr=>InGearSurfObj
        TempOriginSurfPtr=>InPinionSurfObj
        TempSplineRotPtr=>InGearRotAngAxisAndApex
        TempSurfRotPtr=>InPinionRotAngAxisAndApex
        pTempSplineToSurfParaMap(2:3)=[2,3]
        pTempSplineToSurfParaMap(4:6)=[9,10,11]
        pTempSplineToSurfParaMap(7:9)=[6,7,8]
        select case(TempEdgeNotation)
        case(10)
            OutUVPointList(4)=0d0
            pTempSplineToSurfParaMap(1)=5
        case(11)
            OutUVPointList(4)=1d0
            pTempSplineToSurfParaMap(1)=5
        case(20)  
            OutUVPointList(5)=0d0
            pTempSplineToSurfParaMap(1)=4
        case(21)
            OutUVPointList(5)=1d0
            pTempSplineToSurfParaMap(1)=4
        end select
    end if
    call CreatSplineObjBySurfEdge_TAN(TempEdgeNotation,TempSplinePtr,TempEdgeSpline)
    pTempSplineMinDistPara(1:3)=OutUVPointList(pTempSplineToSurfParaMap(1:3))
    OutUVPointList(1)=FindSplineToSurfMinL2Distance_Tan(TempEdgeSpline,&
        TempOriginSurfPtr,&
        pTempSplineMinDistPara,&
        TempSplineRotPtr,&
        TempSurfRotPtr)
    OutUVPointList(pTempSplineToSurfParaMap)=pTempSplineMinDistPara
    deallocate(pTempSplineToSurfParaMap)
    deallocate(pTempSplineMinDistPara)
    call DeleteCubicSplineSpace(TempEdgeSpline)
    return
    end subroutine
    !判断两面接触线是否在边缘并给出标识符
    integer function ReturnPointLocalteOnGearSurfNontationByUV_TAN(InPinonSurfUVList,InGearSurfUVList,InPinSurfObj,InGearSurfObj) result(ans)
    use TAN_CubicSurf
    implicit none
    real::InPinonSurfUVList(:),InGearSurfUVList(:)
    type(CubicSurf_Tan)::InPinSurfObj,InGearSurfObj
    real,parameter::TempSetDevRange=0.01
    ans=ReturnPointLocalteOnSurfNontationByUV_TAN(InGearSurfUVList,InGearSurfObj,TempSetDevRange)
    if(ans .eq. 0) then
        ans = ReturnPointLocalteOnSurfNontationByUV_TAN(InPinonSurfUVList,InPinSurfObj,TempSetDevRange)
    else
        ans = ans + 20
    end if    
    return
    end function
    
    !基于面与面最短距离的接触面计算,通过数据剔除及插值求解，应当从中点开始,小轮为目标面，大轮为源面
    subroutine  CalContLineBySurfDist_TAN(InPinionRotAngList,&
        InPinionRotAxisAndApex,&
        InGearRotAngList,&
        InGearRotAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        OutContDisUVPointList,&
        InOptPinionGearUVInitialValues)
    use TAN_CubicSurf
    use TAN_BasicFunction
    use TAN_BasicCoef
    implicit none
    real::InPinionRotAngList(:),InPinionRotAxisAndApex(:),InGearRotAngList(:),InGearRotAxisAndApex(:)
    type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
    real,target::OutContDisUVPointList(:,:)
    real,optional::InOptPinionGearUVInitialValues(:)!1维，第1-2-小轮，第3-4-大轮
    integer::i,TempAngCount
    real,pointer::pTempRotPara(:,:)!7x2，第1列-小轮，第2列-大轮
    real,pointer::pTempUVInitialValues(:,:)
    real,pointer::TempUVInitialValuesPtr1(:),TempUVInitialValuesPtr2(:)
    real::TempUVInitialRotAng0Init,TempUVInitialRotAng1Init,TempUVInitialRotAng0,TempUVInitialRotAng1,I21!传动比
    integer::TempStartIndex,TempError,TempEdgeNotation
    allocate(pTempRotPara(7,2))
    allocate(pTempUVInitialValues(11,2))
    pTempUVInitialValues=0d0
    TempAngCount=size(InPinionRotAngList)
    pTempRotPara(2:7,1)=InPinionRotAxisAndApex(1:6)
    pTempRotPara(2:7,2)=InGearRotAxisAndApex(1:6)
    !求初始点
    !计算迭代第一个基准点    
    I21=InGearRotAngList(1)/InPinionRotAngList(1)
    TempUVInitialRotAng0Init=0d0
    TempUVInitialRotAng0=0d0
    pTempRotPara(1,1)=TempUVInitialRotAng0
    pTempRotPara(1,2)=TempUVInitialRotAng0*I21
    TempStartIndex=FindShortestValueIndex_Tan(0d0,InPinionRotAngList) 
    if (present(InOptPinionGearUVInitialValues)) then
        pTempUVInitialValues(2:5,1)=InOptPinionGearUVInitialValues
    else
        pTempUVInitialValues(2:5,1)=5d-1
    end if
    call CalOneAngContBySurfDistWithTargetModify_Tan(pTempRotPara(:,1),&
        pTempRotPara(:,2),&
        InPinionSurfObj,&
        InGearSurfObj,&
        pTempUVInitialValues(:,1),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
        TempError)
    !write(6,*) TempError
    !计算迭代第二个基准点
    !write(6,*) '第二基准点计算'
    !第二个角度，不能和TempStartIndex所代表的角度一样，且应足够小,也不应该与0度一致，这里取小轮在0.1度的量级范围
    if(abs(InPinionRotAngList(TempStartIndex)-0.25*Degree)>0.000001) then
        TempUVInitialRotAng1Init=0.25*Degree
    else
        TempUVInitialRotAng1Init=0.5*Degree
    end if
    TempUVInitialRotAng1=TempUVInitialRotAng1Init
    pTempRotPara(1,1)=TempUVInitialRotAng1
    pTempRotPara(1,2)=TempUVInitialRotAng1*I21
    pTempUVInitialValues(:,2)=pTempUVInitialValues(:,1)    
    !write(6,*) pTempUVInitialValues(2:5,2)
    !write(6,*) TempStartIndex
    call CalOneAngContBySurfDistWithTargetModify_Tan(pTempRotPara(:,1),&
        pTempRotPara(:,2),&
        InPinionSurfObj,&
        InGearSurfObj,&
        pTempUVInitialValues(:,2),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
        TempError)    
    write(6,*)'前向迭代'
    TempUVInitialValuesPtr1=>pTempUVInitialValues(:,1)
    TempUVInitialValuesPtr2=>pTempUVInitialValues(:,2)
    !计算TempStartIndex的值
    pTempRotPara(1,1)=InPinionRotAngList(TempStartIndex)
    pTempRotPara(1,2)=InGearRotAngList(TempStartIndex)
    call CalOneAngContBySurfDistWithTwoInitialPoint_Tan(pTempRotPara(:,1),&
            pTempRotPara(:,2),&
            InPinionSurfObj,&
            InGearSurfObj,&
            TempUVInitialRotAng0,&
            TempUVInitialRotAng1,&
            TempUVInitialValuesPtr1(2:5),&
            TempUVInitialValuesPtr2(2:5),&
            OutContDisUVPointList(:,TempStartIndex),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
            TempError)
    TempUVInitialRotAng0=TempUVInitialRotAng1
    TempUVInitialRotAng1=InPinionRotAngList(TempStartIndex)
    TempUVInitialValuesPtr1=>TempUVInitialValuesPtr2
    TempUVInitialValuesPtr2=>OutContDisUVPointList(:,TempStartIndex)
    do i=TempStartIndex-1,1,-1
        pTempRotPara(1,1)=InPinionRotAngList(i)
        pTempRotPara(1,2)=InGearRotAngList(i)
        !判断上一步计算是否已经到边缘
        TempEdgeNotation=ReturnPointLocalteOnGearSurfNontationByUV_TAN( OutContDisUVPointList(2:3,i+1),&
            OutContDisUVPointList(4:5,i+1),&
            InPinionSurfObj,&
            InGearSurfObj)
        !如果到边缘则采用边缘线最短距离求法
        if  (TempEdgeNotation > 0 ) then
            !计算UV初值
            call CalInitialUVValueByLinearExtend_Tan(pTempRotPara(1,1),&
                TempUVInitialRotAng0,&
                TempUVInitialRotAng1,&
                TempUVInitialValuesPtr1(2:5),&
                TempUVInitialValuesPtr2(2:5),&
                OutContDisUVPointList(2:5,i))
            call CalContPointOnEdge_TAN(pTempRotPara(:,1),&
                pTempRotPara(:,2),&
                InPinionSurfObj,&
                InGearSurfObj,&
                TempEdgeNotation,&
                OutContDisUVPointList(:,i))
            !否则采用中部区域球阀
        else
            call CalOneAngContBySurfDistWithTwoInitialPoint_Tan(pTempRotPara(:,1),&
                pTempRotPara(:,2),&
                InPinionSurfObj,&
                InGearSurfObj,&
                TempUVInitialRotAng0,&
                TempUVInitialRotAng1,&
                TempUVInitialValuesPtr1(2:5),&
                TempUVInitialValuesPtr2(2:5),&
                OutContDisUVPointList(:,i),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
                TempError)
        end if
        TempUVInitialRotAng0=TempUVInitialRotAng1
        TempUVInitialRotAng1=InPinionRotAngList(i)
        TempUVInitialValuesPtr1=>TempUVInitialValuesPtr2
        TempUVInitialValuesPtr2=>OutContDisUVPointList(:,i)
    end do
    write(6,*)'后向迭代'
    TempUVInitialRotAng0=TempUVInitialRotAng0Init
    TempUVInitialRotAng1=TempUVInitialRotAng1Init
    TempUVInitialValuesPtr1=>pTempUVInitialValues(:,1)
    TempUVInitialValuesPtr2=>pTempUVInitialValues(:,2)
    !write(6,*) TempUVInitialValuesPtr1(2:5)
    do i=TempStartIndex+1,TempAngCount
        pTempRotPara(1,1)=InPinionRotAngList(i)
        pTempRotPara(1,2)=InGearRotAngList(i)
        !判断上一步计算是否已经到边缘
        TempEdgeNotation=ReturnPointLocalteOnGearSurfNontationByUV_TAN( OutContDisUVPointList(2:3,i-1),&
            OutContDisUVPointList(4:5,i-1),&
            InPinionSurfObj,&
            InGearSurfObj)
        !如果到边缘则采用边缘线最短距离求法
        if  (TempEdgeNotation > 0 ) then
            !计算UV初值
            call CalInitialUVValueByLinearExtend_Tan(pTempRotPara(1,1),&
                TempUVInitialRotAng0,&
                TempUVInitialRotAng1,&
                TempUVInitialValuesPtr1(2:5),&
                TempUVInitialValuesPtr2(2:5),&
                OutContDisUVPointList(2:5,i))
            call CalContPointOnEdge_TAN(pTempRotPara(:,1),&
                pTempRotPara(:,2),&
                InPinionSurfObj,&
                InGearSurfObj,&
                TempEdgeNotation,&
                OutContDisUVPointList(:,i))
            !否则采用中部区域球阀
        else
            call CalOneAngContBySurfDistWithTwoInitialPoint_Tan(pTempRotPara(:,1),&
                pTempRotPara(:,2),&
                InPinionSurfObj,&
                InGearSurfObj,&
                TempUVInitialRotAng0,&
                TempUVInitialRotAng1,&
                TempUVInitialValuesPtr1(2:5),&
                TempUVInitialValuesPtr2(2:5),&
                OutContDisUVPointList(:,i),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
                TempError)
        end if
        TempUVInitialRotAng0=TempUVInitialRotAng1
        TempUVInitialRotAng1=InPinionRotAngList(i)
        TempUVInitialValuesPtr1=>TempUVInitialValuesPtr2
        TempUVInitialValuesPtr2=>OutContDisUVPointList(:,i)
        !write(6,*) TempError
    end do
    deallocate(pTempUVInitialValues)
    deallocate(pTempRotPara)
    return
    end subroutine
    
    !!基于面与面最短距离的接触面计算,通过数据剔除及插值求解，应当从中点开始，大轮为目标面，小轮为源面
    !subroutine  CalContLineBySurfDist_TAN(InPinionRotAngList,&
    !    InPinionRotAxisAndApex,&
    !    InGearRotAngList,&
    !    InGearRotAxisAndApex,&
    !    InPinionSurfObj,&
    !    InGearSurfObj,&
    !    OutContDisUVPointList,&
    !    InOptPinionGearUVInitialValues)
    !use TAN_CubicSurf
    !use TAN_BasicFunction
    !use TAN_BasicCoef
    !implicit none
    !real::InPinionRotAngList(:),InPinionRotAxisAndApex(:),InGearRotAngList(:),InGearRotAxisAndApex(:)
    !type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
    !real::OutContDisUVPointList(:,:)
    !real,optional::InOptPinionGearUVInitialValues(:)!1维，第1-2-小轮，第3-4-大轮
    !integer::i,TempAngCount
    !real,pointer::pTempRotPara(:,:)!7x2，第1列-小轮，第2列-大轮
    !real,pointer::pTempUVInitialValues(:)
    !integer::TempStartIndex,TempError
    !allocate(pTempRotPara(7,2))
    !!allocate(pTempUVInitialValues(4))
    !TempAngCount=size(InPinionRotAngList)
    !pTempRotPara(2:6,1)=InGearRotAxisAndApex
    !pTempRotPara(2:6,2)=InPinionRotAxisAndApex
    !!迭代起始位置,未编
    !!求初始点
    !pTempRotPara(1,1)=0d0
    !pTempRotPara(1,2)=0d0
    !TempStartIndex=FindShortestValueIndex_Tan(0d0,InPinionRotAngList) 
    !if (present(InOptPinionGearUVInitialValues)) then
    !    OutContDisUVPointList(2:5,TempStartIndex)=InOptPinionGearUVInitialValues
    !else
    !    OutContDisUVPointList(2:5,TempStartIndex)=5d-1
    !end if
    !call CalOneAngContBySurfDist_Tan(pTempRotPara(:,1),&
    !    pTempRotPara(:,2),&
    !    InGearSurfObj,&
    !    InPinionSurfObj,&
    !    OutContDisUVPointList(:,TempStartIndex),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
    !    TempError)
    !write(6,*) '111'
    !write(6,*) TempError
    !!OutContDisUVPointList(1,TempStartIndex)=FindSurfToSurfMinL2DirectedDistance_Tan(InPinionSurfObj,&
    !!    InGearSurfObj,&
    !!    -1,&
    !!    OutContDisUVPointList(2:,TempStartIndex),&
    !!    pTempRotPara(:,1),&
    !!    pTempRotPara(:,2),TempError)
    !!OutContDisUVPointList(1,TempStartIndex)=FindSurfToSurfMinL2DirectedDistance_Tan(InPinionSurfObj,&
    !!    InGearSurfObj,&
    !!    -1,&
    !!    OutContDisUVPointList(2:,TempStartIndex),&
    !!    pTempRotPara(:,1),&
    !!    pTempRotPara(:,2),TempError)
    !pTempRotPara(1,1)=InGearRotAngList(TempStartIndex)
    !pTempRotPara(1,2)=InPinionRotAngList(TempStartIndex)
    !
    !call CalOneAngContBySurfDist_Tan(pTempRotPara(:,1),&
    !    pTempRotPara(:,2),&
    !    InGearSurfObj,&
    !    InPinionSurfObj,&
    !    OutContDisUVPointList(:,TempStartIndex),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
    !    TempError)
    !!OutContDisUVPointList(1,TempStartIndex)=FindSurfToSurfMinL2DirectedDistance_Tan(InPinionSurfObj,&
    !!    InGearSurfObj,&
    !!    -1,&
    !!    OutContDisUVPointList(2:,TempStartIndex),&
    !!    pTempRotPara(:,1),&
    !!    pTempRotPara(:,2))
    !!向前迭代
    !write(6,*)'前向迭代'
    !do i=TempStartIndex-1,1,-1
    !    pTempRotPara(1,1)=InGearRotAngList(i)
    !    pTempRotPara(1,2)=InPinionRotAngList(i)
    !    OutContDisUVPointList(2:5,i)=OutContDisUVPointList(2:5,i+1)
    !    if (i==8) then
    !       TempError=0
    !    end if
    !    
    !    call CalOneAngContBySurfDist_Tan(pTempRotPara(:,1),&
    !        pTempRotPara(:,2),&
    !        InGearSurfObj,&
    !        InPinionSurfObj,&
    !        OutContDisUVPointList(:,i),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
    !        TempError)
    !    !OutContDisUVPointList(1,i)=FindSurfToSurfMinL2DirectedDistance_Tan(InPinionSurfObj,&
    !    !    InGearSurfObj,&
    !    !    -1,&
    !    !    OutContDisUVPointList(2:,i),&
    !    !    pTempRotPara(:,1),&
    !    !    pTempRotPara(:,2),&
    !    !    TempError)
    !    write(6,*) TempError
    !end do
    !!向后迭代
    !write(6,*)'后向迭代'
    !do i=TempStartIndex+1,TempAngCount
    !    pTempRotPara(1,1)=InGearRotAngList(i)
    !    pTempRotPara(1,2)=InPinionRotAngList(i)
    !    OutContDisUVPointList(2:5,i)=OutContDisUVPointList(2:5,i-1)
    !    call CalOneAngContBySurfDist_Tan(pTempRotPara(:,1),&
    !        pTempRotPara(:,2),&
    !        InGearSurfObj,&
    !        InPinionSurfObj,&
    !        OutContDisUVPointList(:,i),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
    !        TempError)
    !    !OutContDisUVPointList(1,i)=FindSurfToSurfMinL2DirectedDistance_Tan(InPinionSurfObj,&
    !    !    InGearSurfObj,&
    !    !    -1,&
    !    !    OutContDisUVPointList(2:,i),&
    !    !    pTempRotPara(:,1),&
    !    !    pTempRotPara(:,2),&
    !    !    TempError)
    !    write(6,*) TempError
    !end do
    !
    !!do i=2,TempAngCount
    !!
    !!    OutContDisUVPointList(2:5,i)=OutContDisUVPointList(2:5,i-1)
    !!    OutContDisUVPointList(1,i)=FindSurfToSurfMinL2DirectedDistance_Tan(InPinionSurfObj,&
    !!        InGearSurfObj,&
    !!        -1,&
    !!        OutContDisUVPointList(2:,i),&
    !!        pTempRotPara(:,1),&
    !!        pTempRotPara(:,2))
    !!    !TestUVValue(:,1)=TestOptUVList(1:2)
    !!    !TestUVValue(:,2)=TestOptUVList(3:4)
    !!    !call CalCubicSurfInterpValue_Tan(TestUVValue(1,1),TestUVValue(2,1),TestHertzLTCAObj%Pinion%ToothSurface,TestPinionContLine(:,i))
    !!    !call CalCubicSurfInterpValue_Tan(TestUVValue(1,2),TestUVValue(2,2),TestHertzLTCAObj%Gear%ToothSurface,TestGearContLine(:,i))
    !!end do  
    !deallocate(pTempRotPara)
    !!deallocate(pTempUVInitialValues)
    !return
    !end subroutine

    end module