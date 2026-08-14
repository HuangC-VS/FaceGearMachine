    !TCA分析算法
    module TAN_TCAAlgorithmNew
    contains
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
    

    
    
    !边缘接触时TCA
    subroutine CalContPointOnEdge_TAN(InPinionRotAngAxisAndApex,&
        InGearRotAngAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        InEdgeNotation,&!边缘标识符号，10-小轮PinionSurf中u=0，11小轮PinionSurf中u=1，20-小轮PinionSurf中v=0，21-小轮PinionSurf中v=1，3-大轮u，4-大轮v
        OutUVPointList,&
        InOptNormalNotation)!11维度，2-5维为初值
    use TAN_NumericAlgebra
    use TAN_CubicSurf
    use TAN_CubicSpline
    implicit none
    real,target::InPinionRotAngAxisAndApex(:),InGearRotAngAxisAndApex(:)
    type(CubicSurf_Tan),target::InPinionSurfObj,InGearSurfObj
    type(Spline_Tan)::TempEdgeSpline
    type(CubicSurf_Tan),pointer::TempSurfObjPtr
    integer::InEdgeNotation
    integer,optional::InOptNormalNotation !法向标识符，1-不反向，-1-反向,0不考虑法方向    
    real::OutUVPointList(11)
    integer::TmpNormalNotation
    real,pointer::pTempSplineMinDistPara(:)
    integer::TempEdgeNotation
    type(CubicSurf_Tan),pointer::TempSplinePtr,TempOriginSurfPtr
    real,pointer::TempSplineRotPtr(:),TempSurfRotPtr(:)
    integer,pointer::pTempSplineToSurfParaMap(:)
    allocate(pTempSplineMinDistPara(9))
    allocate(pTempSplineToSurfParaMap(9))
    if (present(InOptNormalNotation)) then
        TmpNormalNotation=InOptNormalNotation
    else
        TmpNormalNotation=0
    end if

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
        TmpNormalNotation,&
        pTempSplineMinDistPara,&
        TempSplineRotPtr,&
        TempSurfRotPtr)
    OutUVPointList(pTempSplineToSurfParaMap)=pTempSplineMinDistPara
    deallocate(pTempSplineToSurfParaMap)
    deallocate(pTempSplineMinDistPara)
    call DeleteCubicSplineSpace(TempEdgeSpline)
    return
    end subroutine
    !获取点云到曲面的距离
    subroutine GetPointCloudToSurfaceDistanceUV_TAN(InPointCloud, FromSurface, OutDistUVTable,InOptNormalNotation,InOptToPointCloudRotPara,InOptFromSurfRotPara)
        use TAN_CubicSurf
        use iqr_outlier_module
        use TAN_BasicCoef
        implicit none
        real:: InPointCloud(:,:,:) !输入点云
        type(CubicSurf_Tan):: FromSurface !输入曲面
        real::OutDistUVTable(:,:,:)
        integer,optional:: InOptNormalNotation !法向标识符，1-不反向，-1-反向,0不考虑法方向
        real,optional,target:: InOptToPointCloudRotPara(:),InOptFromSurfRotPara(:) !点云旋转参数
        integer:: TempNormalNotation !临时法向标识符
        integer::i,j
        integer::tmpRowCount,tmpColCount
        integer::tmpMidRowIndex,tmpMidColIndex
        real,allocatable::pTemToPointCloudRotPara(:),pTempFromSurfRotPara(:)
        !logical,allocatable::pTmpMaskTable(:,:,:)!3元素，1，按行的掩码表，2按列的掩码表，3最终的掩码表
        !real,allocatable::pTmpInitUV(:,:,:)
        if (present(InOptNormalNotation)) then
            TempNormalNotation=InOptNormalNotation
        else
            TempNormalNotation=0
        end if
        allocate(pTemToPointCloudRotPara(7))
        if (present(InOptToPointCloudRotPara)) then
            pTemToPointCloudRotPara(1:7)=InOptToPointCloudRotPara(1:7)
        else
            pTemToPointCloudRotPara(1:7)=0d0
            pTemToPointCloudRotPara(4)=1d0
        end if
        allocate(pTempFromSurfRotPara(7))
        if (present(InOptFromSurfRotPara)) then
            pTempFromSurfRotPara(1:7)=InOptFromSurfRotPara(1:7)
        else
            pTempFromSurfRotPara(1:7)=0d0
            pTempFromSurfRotPara(4)=1d0
        end if
        tmpRowCount=size(InPointCloud,2)
        tmpColCount=size(InPointCloud,3)
        tmpMidRowIndex=tmpRowCount/2+1
        tmpMidColIndex=tmpColCount/2+1
        !allocate(pTmpInitUV(2,tmpRowCount,tmpColCount))
        !pTmpInitUV(:,2)=0.5
        OutDistUVTable=0d0
        OutDistUVTable(2:3,tmpMidRowIndex,tmpMidColIndex)=0.5
        OutDistUVTable(1,tmpMidRowIndex,tmpMidColIndex)=FindPointToCubicSurfMinL2DirectedDistance_Tan(InPointCloud(1:3,tmpMidRowIndex,tmpMidColIndex),FromSurface,TempNormalNotation,OutDistUVTable(2:3,tmpMidRowIndex,tmpMidColIndex),InOptPointRotParaList=pTemToPointCloudRotPara,InOptSurfRotParaList=pTempFromSurfRotPara)
        
        
        !中心递推
        i=tmpMidRowIndex
        do j=tmpMidColIndex+1,tmpColCount
            OutDistUVTable(2:3,i,j)=OutDistUVTable(2:3,i,j-1)
            OutDistUVTable(1,i,j)=FindPointToCubicSurfMinL2DirectedDistance_Tan(InPointCloud(1:3,i,j),&
                FromSurface,&
                TempNormalNotation,&
                OutDistUVTable(2:3,i,j),InOptNormalCheckCosCrit=cos(5*degree),&
                InOptPointRotParaList=pTemToPointCloudRotPara,InOptSurfRotParaList=pTempFromSurfRotPara)
            !write(6,*) OutDistUVTable(1,i,j)
        end do
        do j=tmpMidColIndex-1,1,-1
            OutDistUVTable(2:3,i,j)=OutDistUVTable(2:3,i,j+1)
            OutDistUVTable(1,i,j)=FindPointToCubicSurfMinL2DirectedDistance_Tan(InPointCloud(1:3,i,j),&
                FromSurface,&
                TempNormalNotation,&
                OutDistUVTable(2:3,i,j),InOptNormalCheckCosCrit=cos(5*degree),&
                InOptPointRotParaList=pTemToPointCloudRotPara,InOptSurfRotParaList=pTempFromSurfRotPara)
        end do
        do i=tmpMidRowIndex-1,1,-1
            OutDistUVTable(2:3,i,:)=OutDistUVTable(2:3,i+1,:)
            do j=1,tmpColCount
                OutDistUVTable(1,i,j)=FindPointToCubicSurfMinL2DirectedDistance_Tan(InPointCloud(1:3,i,j),&
                    FromSurface,&
                    TempNormalNotation,&
                    OutDistUVTable(2:3,i,j),InOptNormalCheckCosCrit=cos(5*degree),&
                    InOptPointRotParaList=pTemToPointCloudRotPara,InOptSurfRotParaList=pTempFromSurfRotPara)
            end do
        end do
        do i=tmpMidRowIndex+1,tmpRowCount
            OutDistUVTable(2:3,i,:)=OutDistUVTable(2:3,i-1,:)
            do j=1,tmpColCount
                OutDistUVTable(1,i,j)=FindPointToCubicSurfMinL2DirectedDistance_Tan(InPointCloud(1:3,i,j),&
                    FromSurface,&
                    TempNormalNotation,&
                    OutDistUVTable(2:3,i,j),InOptNormalCheckCosCrit=cos(5*degree),&
                    InOptPointRotParaList=pTemToPointCloudRotPara,InOptSurfRotParaList=pTempFromSurfRotPara)
            end do
        end do
        deallocate(pTemToPointCloudRotPara)
        deallocate(pTempFromSurfRotPara)
        !!标记异常点
        !allocate(pTmpMaskTable(3,tmpRowCount,tmpColCount))
        !pTmpMaskTable=.true.
        !do i=1,tmpRowCount
        !    call iqr_outlier_mask(OutDistUVTable(:,i,:), 1, 1.5, pTmpMaskTable(1,i,:)) 
        !end do
        !do j=1,tmpColCount
        !    call iqr_outlier_mask(OutDistUVTable(:,:,j), 1, 1.5, pTmpMaskTable(2,:,j)) 
        !end do
        !write(6,*) pTmpMaskTable(1:2,1,21)
        !do i=1,tmpRowCount
        !    do j=1,tmpColCount
        !        pTmpMaskTable(3,i,j)=pTmpMaskTable(1,i,j).and.pTmpMaskTable(2,i,j)
        !        if (.not.pTmpMaskTable(3,i,j)) then
        !            !异常点，重新设定距离
        !            !OutDistUVTable(1,i,j)=-OutDistUVTable(1,i,j)
        !            !OutDistUVTable(1,i,j)=100d0
        !        end if
        !    end do
        !end do
        !deallocate(pTmpMaskTable)
        return
    end subroutine GetPointCloudToSurfaceDistanceUV_TAN
    !寻找最小距离和UV
    subroutine GetDisPointsToSurfMinDistAndUV(InDistUVTable,OutDistUV,OutOptI,OutOptJ)
        implicit none
        real::InDistUVTable(:,:,:),OutDistUV(:)
        integer,optional::OutOptI,OutOptJ
        integer::i,j,tmpI,tmpJ
        OutDistUV=InDistUVTable(:,1,1)
        tmpI=1
        tmpJ=1
        do i=1,size(InDistUVTable,2)
            do j=1,size(InDistUVTable,3)
                if(OutDistUV(1)>InDistUVTable(1,i,j)) then
                    OutDistUV=InDistUVTable(:,i,j)
                    tmpI=i
                    tmpJ=j
                end if
            end do
        end do
        if(present(OutOptI)) then
            OutOptI=tmpI
        end if
        if(present(OutOptJ)) then
            OutOptJ=tmpJ
        end if
        return
    end subroutine
    !通过网格面得到初值
    subroutine GetMinDistUVInitialByGrid_TAN(InPinionSurfObj,InGearSurfObj,InNormalNotaition,OutInitialDistUVList,InOptPinionRotPara,InOptGearRotPara)
    use TAN_CubicSurf
    use TAN_NumericAlgebra
        implicit none
        type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
        real::OutInitialDistUVList(:)
        real,optional::InOptPinionRotPara(:),InOptGearRotPara(:)
        integer::InNormalNotaition
        real,allocatable::pTmpDistTable(:,:,:)
        integer::tmpRowCount,tmpColCount,tmpII,tmpJJ
        real,allocatable::pTempPinionRotPara(:),pTempGearRotPara(:)
        allocate(pTempPinionRotPara(7))
        if (present(InOptPinionRotPara)) then            
            pTempPinionRotPara(1:7)=InOptPinionRotPara(1:7)
        else            
            pTempPinionRotPara(1:7)=0d0
            pTempPinionRotPara(4)=1d0
        end if
        allocate(pTempGearRotPara(7))
        if (present(InOptGearRotPara)) then            
            pTempGearRotPara(1:7)=InOptGearRotPara(1:7)
        else
            pTempGearRotPara(1:7)=0d0
            pTempGearRotPara(4)=1d0
        end if
        tmpRowCount=size(InPinionSurfObj%SurfCoef(:,1::2,1::2),2)
        tmpColCount=size(InPinionSurfObj%SurfCoef(:,1::2,1::2),3)
        !InNormalNotaition=-1
        allocate(pTmpDistTable(3,tmpRowCount,tmpColCount))
        call GetPointCloudToSurfaceDistanceUV_TAN(InPinionSurfObj%SurfCoef(:,1::2,1::2),InGearSurfObj,pTmpDistTable,InNormalNotaition,pTempPinionRotPara,pTempGearRotPara)
        call GetDisPointsToSurfMinDistAndUV(pTmpDistTable,OutInitialDistUVList(3:5),tmpII,tmpJJ)
        OutInitialDistUVList(1)=pTmpDistTable(1,tmpII,tmpJJ)
        OutInitialDistUVList(2)=InPinionSurfObj%uOriginParaList(tmpII)
        OutInitialDistUVList(3)=InPinionSurfObj%vOriginParaList(tmpJJ)
        OutInitialDistUVList(6:8)=InPinionSurfObj%SurfCoef(:,2*tmpII-1,2*tmpJJ-1)
        call RotVectorByAxisAndOrigin_Tan(pTempPinionRotPara(1),OutInitialDistUVList(6:8),pTempPinionRotPara(2:4),pTempPinionRotPara(5:7),OutInitialDistUVList(6:8))
        call InGearSurfObj%CalPoint(OutInitialDistUVList(4),OutInitialDistUVList(5),OutInitialDistUVList(9:11))
        call RotVectorByAxisAndOrigin_Tan(pTempGearRotPara(1),OutInitialDistUVList(9:11),pTempGearRotPara(2:4),pTempGearRotPara(5:7),OutInitialDistUVList(9:11))
        deallocate(pTmpDistTable)        
        deallocate(pTempPinionRotPara)
        deallocate(pTempGearRotPara)
        return
    end subroutine
    !找1处最短距离并给出错误码
    subroutine CalOneAngContBySurfDist_Tan(InPinionRotAngAxisAndApex,&
        InGearRotAngAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        IOInitialUVPointList,&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
        OutErrorCode,&
        InOptIsReviseNoraml,&!是否更改源面法向,1-不反向，-1-反向,0不考虑法方向
        InOptIsReviseNoramlForPinion)!是否更改目标面法向,1-不反向，-1-反向,0不考虑法方向，交换了两面后，该面变成了源面
    use TAN_CubicSurf
    implicit none
    real::InPinionRotAngAxisAndApex(:),InGearRotAngAxisAndApex(:)
    real::IOInitialUVPointList(11)
    integer,optional::InOptIsReviseNoraml,InOptIsReviseNoramlForPinion
    integer::tmpReviseNormal,tmpReviseNormalForPinion
    real,pointer::pTempUVPointList(:,:)
    integer::OutErrorCode,i
    type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
    allocate(pTempUVPointList(11,3))    
    if (present(InOptIsReviseNoraml)) then
        tmpReviseNormal=InOptIsReviseNoraml
    else
        tmpReviseNormal=0
    end if
    if (present(InOptIsReviseNoramlForPinion)) then
        tmpReviseNormalForPinion=InOptIsReviseNoramlForPinion
    else
        tmpReviseNormalForPinion=0
    end if
    pTempUVPointList(:,1)=IOInitialUVPointList
    pTempUVPointList(:,2)=IOInitialUVPointList
    !tmpReviseNormal=-1
    !pTempUVPointList(:,1)=
    pTempUVPointList(1,2) = FindSurfToSurfMinL2DirectedDistance_Tan(InPinionSurfObj,&
                                InGearSurfObj,&
                                tmpReviseNormal,&
                                pTempUVPointList(2:,2),&
                                InPinionRotAngAxisAndApex,&
                                InGearRotAngAxisAndApex,&
                                OutErrorCode)
    !交换两面进行计算
    pTempUVPointList(2:5,3)=pTempUVPointList([4,5,2,3],1)
    !tmpReviseNormalForPinion=-1
    pTempUVPointList(1,3) = FindSurfToSurfMinL2DirectedDistance_Tan(InGearSurfObj,&
                                InPinionSurfObj,&
                                tmpReviseNormalForPinion,&
                                pTempUVPointList(2:,3),&
                                InGearRotAngAxisAndApex,&
                                InPinionRotAngAxisAndApex,&
                                OutErrorCode)
    IOInitialUVPointList=pTempUVPointList(:,1)
    do i=2,size(pTempUVPointList,2)
        if (IOInitialUVPointList(1) > pTempUVPointList(1,i)) then
            IOInitialUVPointList=pTempUVPointList(:,i)
        end if
    end do
    !write(6,*) pTempUVPointList(1:3)
    deallocate(pTempUVPointList)
    return
    end subroutine    
    
    !基于两初始点外延定初值，并进一步进行求解
    subroutine CalOneAngContBySurfDistWithTwoInitialPoint_Tan(InPinionRotAngAxisAndApex,&
        InGearRotAngAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        InRotAng0,&
        InRotAng1,&
        InInitialUV0,&
        InInitialUV1,&
        OutUVPointList,&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
        OutErrorCode,&
        InNormalNotation)
    use TAN_CubicSurf
    implicit none
    real::InPinionRotAngAxisAndApex(:),InGearRotAngAxisAndApex(:)
    type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
    real::InRotAng0,InRotAng1,InInitialUV0(:),InInitialUV1(:)
    real::OutUVPointList(:)    
    integer::OutErrorCode
    integer::InNormalNotation !法向标识符，1-不反向，-1-反向,0不考虑法方向
    real,pointer::pTempUVPointList(:)
    !找初值
    allocate(pTempUVPointList(11))
    call CalInitialUVValueByLinearExtend_Tan(InPinionRotAngAxisAndApex(1),InRotAng0,InRotAng1,InInitialUV0,InInitialUV1,pTempUVPointList(2:5))
    call CalOneAngContBySurfDist_Tan(InPinionRotAngAxisAndApex,&
        InGearRotAngAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        pTempUVPointList,&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
        OutErrorCode,&
        InNormalNotation)
    OutUVPointList=pTempUVPointList
    deallocate(pTempUVPointList)
    return
    end subroutine

    !!基于面与面最短距离的接触面计算,通过数据剔除及插值求解，应当从中点开始,小轮为目标面，大轮为源面
    !subroutine  CalContLineBySurfDist_TAN(InPinionRotAngList,&
    !    InPinionRotAxisAndApex,&
    !    InGearRotAngList,&
    !    InGearRotAxisAndApex,&
    !    InPinionSurfObj,&
    !    InGearSurfObj,&
    !    OutContDisUVPointList,&
    !    InOptPinionGearUVInitialValues,&
    !    InOptNormalNotation)
    !use TAN_CubicSurf
    !use TAN_BasicFunction
    !use TAN_BasicCoef
    !implicit none
    !real::InPinionRotAngList(:),InPinionRotAxisAndApex(:),InGearRotAngList(:),InGearRotAxisAndApex(:)
    !type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
    !real,target::OutContDisUVPointList(:,:)
    !real,optional::InOptPinionGearUVInitialValues(:)!1维，第1-2-小轮，第3-4-大轮
    !integer,optional::InOptNormalNotation!法向标识符，1-不反向，-1-反向,0不考虑法方向
    !integer::TempNormalNotation
    !integer::i,TempAngCount
    !real,pointer::pTempRotPara(:,:)!7x2，第1列-小轮，第2列-大轮
    !real,pointer::pTempUVInitialValues(:,:)
    !real,pointer::TempUVInitialValuesPtr1(:),TempUVInitialValuesPtr2(:)
    !real::TempUVInitialRotAng0Init,TempUVInitialRotAng1Init,TempUVInitialRotAng0,TempUVInitialRotAng1,I21!传动比    
    !real,allocatable::pTmpUVTable(:,:,:)!用于通过UV离散表计算距离  
    !integer::TempStartIndex,TempError,TempEdgeNotation    
    !allocate(pTmpUVTable(2,11,11))
    !allocate(pTempRotPara(7,2))
    !allocate(pTempUVInitialValues(11,2))
    !pTempUVInitialValues=0d0
    !if (present(InOptNormalNotation)) then
    !    TempNormalNotation=InOptNormalNotation
    !else
    !    TempNormalNotation=0
    !end if
    !TempAngCount=size(InPinionRotAngList)
    !pTempRotPara(2:7,1)=InPinionRotAxisAndApex(1:6)
    !pTempRotPara(2:7,2)=InGearRotAxisAndApex(1:6)
    !!求初始点
    !!计算迭代第一个基准点    
    !I21=InGearRotAngList(1)/InPinionRotAngList(1)
    !TempUVInitialRotAng0Init=0d0
    !TempUVInitialRotAng0=0d0
    !pTempRotPara(1,1)=TempUVInitialRotAng0
    !pTempRotPara(1,2)=TempUVInitialRotAng0*I21
    !TempStartIndex=FindShortestValueIndex_Tan(0d0,InPinionRotAngList) 
    !if (present(InOptPinionGearUVInitialValues)) then
    !    pTempUVInitialValues(2:5,1)=InOptPinionGearUVInitialValues(1:4)
    !else
    !    pTempUVInitialValues(2:5,1)=5d-1
    !end if
    !!通过网格搜寻得到初值
    !call GetMinDistUVInitialByGrid_TAN(InPinionSurfObj,InGearSurfObj,TempNormalNotation,pTempUVInitialValues(:,1),pTempRotPara(:,1),pTempRotPara(:,2))
    !call CalOneAngContBySurfDist_Tan(pTempRotPara(:,1),&
    !    pTempRotPara(:,2),&
    !    InPinionSurfObj,&
    !    InGearSurfObj,&
    !    pTempUVInitialValues(:,1),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
    !    TempError,&
    !    TempNormalNotation)
    !!write(6,*) TempError
    !!计算迭代第二个基准点
    !!write(6,*) '第二基准点计算'
    !!第二个角度，不能和TempStartIndex所代表的角度一样，且应足够小,也不应该与0度一致，这里取小轮在0.1度的量级范围
    !if(abs(InPinionRotAngList(TempStartIndex)-0.25*Degree)>0.000001) then
    !    TempUVInitialRotAng1Init=0.25*Degree
    !else
    !    TempUVInitialRotAng1Init=0.5*Degree
    !end if
    !TempUVInitialRotAng1=TempUVInitialRotAng1Init
    !pTempRotPara(1,1)=TempUVInitialRotAng1
    !pTempRotPara(1,2)=TempUVInitialRotAng1*I21
    !!pTempUVInitialValues(:,2)=pTempUVInitialValues(:,1)    
    !!write(6,*) pTempUVInitialValues(2:5,2)
    !!write(6,*) TempStartIndex
    !call GetMinDistUVInitialByGrid_TAN(InPinionSurfObj,InGearSurfObj,TempNormalNotation,pTempUVInitialValues(:,2),pTempRotPara(:,1),pTempRotPara(:,2))
    !call CalOneAngContBySurfDist_Tan(pTempRotPara(:,1),&
    !    pTempRotPara(:,2),&
    !    InPinionSurfObj,&
    !    InGearSurfObj,&
    !    pTempUVInitialValues(:,2),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
    !    TempError,&
    !    TempNormalNotation)    
    !write(6,*)'前向迭代'
    !TempUVInitialValuesPtr1=>pTempUVInitialValues(:,1)
    !TempUVInitialValuesPtr2=>pTempUVInitialValues(:,2)
    !!计算TempStartIndex的值
    !pTempRotPara(1,1)=InPinionRotAngList(TempStartIndex)
    !pTempRotPara(1,2)=InGearRotAngList(TempStartIndex)
    !call CalOneAngContBySurfDistWithTwoInitialPoint_Tan(pTempRotPara(:,1),&
    !        pTempRotPara(:,2),&
    !        InPinionSurfObj,&
    !        InGearSurfObj,&
    !        TempUVInitialRotAng0,&
    !        TempUVInitialRotAng1,&
    !        TempUVInitialValuesPtr1(2:5),&
    !        TempUVInitialValuesPtr2(2:5),&
    !        OutContDisUVPointList(:,TempStartIndex),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
    !        TempError,&
    !        TempNormalNotation)
    !TempUVInitialRotAng0=TempUVInitialRotAng1
    !TempUVInitialRotAng1=InPinionRotAngList(TempStartIndex)
    !TempUVInitialValuesPtr1=>TempUVInitialValuesPtr2
    !TempUVInitialValuesPtr2=>OutContDisUVPointList(:,TempStartIndex)
    !do i=TempStartIndex-1,1,-1
    !    pTempRotPara(1,1)=InPinionRotAngList(i)
    !    pTempRotPara(1,2)=InGearRotAngList(i)
    !    call CalInitialUVValueByLinearExtend_Tan(pTempRotPara(1,1),&
    !        TempUVInitialRotAng0,&
    !        TempUVInitialRotAng1,&
    !        TempUVInitialValuesPtr1(2:5),&
    !        TempUVInitialValuesPtr2(2:5),&
    !        OutContDisUVPointList(2:5,i))
    !    !!判断上一步计算是否已经到边缘
    !    TempEdgeNotation=ReturnPointLocalteOnGearSurfNontationByUV_TAN( OutContDisUVPointList(2:3,i),&
    !        OutContDisUVPointList(4:5,i),&
    !        InPinionSurfObj,&
    !        InGearSurfObj)
    !            !测试代码
    !    if(i==1) then
    !        call GenSurfUVGrid_TAN(OutContDisUVPointList(2,i+1),OutContDisUVPointList(2,i),OutContDisUVPointList(3,i+1),OutContDisUVPointList(3,i),pTmpUVTable)
    !    end if
    !    !!如果到边缘则采用边缘线最短距离求法
    !    !if  (TempEdgeNotation > 0 ) then
    !    !    !计算UV初值
    !    !    call CalInitialUVValueByLinearExtend_Tan(pTempRotPara(1,1),&
    !    !        TempUVInitialRotAng0,&
    !    !        TempUVInitialRotAng1,&
    !    !        TempUVInitialValuesPtr1(2:5),&
    !    !        TempUVInitialValuesPtr2(2:5),&
    !    !        OutContDisUVPointList(2:5,i))
    !    !    call CalContPointOnEdge_TAN(pTempRotPara(:,1),&
    !    !        pTempRotPara(:,2),&
    !    !        InPinionSurfObj,&
    !    !        InGearSurfObj,&
    !    !        TempEdgeNotation,&
    !    !        OutContDisUVPointList(:,i),&
    !    !        TempNormalNotation)
    !    !    !否则采用中部区域球阀
    !    !else
    !    call CalOneAngContBySurfDistWithTwoInitialPoint_Tan(pTempRotPara(:,1),&
    !        pTempRotPara(:,2),&
    !        InPinionSurfObj,&
    !        InGearSurfObj,&
    !        TempUVInitialRotAng0,&
    !        TempUVInitialRotAng1,&
    !        TempUVInitialValuesPtr1(2:5),&
    !        TempUVInitialValuesPtr2(2:5),&
    !        OutContDisUVPointList(:,i),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
    !        TempError,&
    !        TempNormalNotation)
    !    !end if
    !    TempUVInitialRotAng0=TempUVInitialRotAng1
    !    TempUVInitialRotAng1=InPinionRotAngList(i)
    !    TempUVInitialValuesPtr1=>TempUVInitialValuesPtr2
    !    TempUVInitialValuesPtr2=>OutContDisUVPointList(:,i)
    !end do
    !write(6,*)'后向迭代'
    !TempUVInitialRotAng0=TempUVInitialRotAng0Init
    !TempUVInitialRotAng1=TempUVInitialRotAng1Init
    !TempUVInitialValuesPtr1=>pTempUVInitialValues(:,1)
    !TempUVInitialValuesPtr2=>pTempUVInitialValues(:,2)
    !!write(6,*) TempUVInitialValuesPtr1(2:5)
    !do i=TempStartIndex+1,TempAngCount
    !    pTempRotPara(1,1)=InPinionRotAngList(i)
    !    pTempRotPara(1,2)=InGearRotAngList(i)
    !    !!判断上一步计算是否已经到边缘
    !    !TempEdgeNotation=ReturnPointLocalteOnGearSurfNontationByUV_TAN( OutContDisUVPointList(2:3,i-1),&
    !    !    OutContDisUVPointList(4:5,i-1),&
    !    !    InPinionSurfObj,&
    !    !    InGearSurfObj)
    !    !!如果到边缘则采用边缘线最短距离求法
    !    !if  (TempEdgeNotation > 0 ) then
    !    !    !计算UV初值
    !    !    call CalInitialUVValueByLinearExtend_Tan(pTempRotPara(1,1),&
    !    !        TempUVInitialRotAng0,&
    !    !        TempUVInitialRotAng1,&
    !    !        TempUVInitialValuesPtr1(2:5),&
    !    !        TempUVInitialValuesPtr2(2:5),&
    !    !        OutContDisUVPointList(2:5,i))
    !    !    call CalContPointOnEdge_TAN(pTempRotPara(:,1),&
    !    !        pTempRotPara(:,2),&
    !    !        InPinionSurfObj,&
    !    !        InGearSurfObj,&
    !    !        TempEdgeNotation,&
    !    !        OutContDisUVPointList(:,i),&
    !    !        TempNormalNotation)
    !    !    !否则采用中部区域球阀
    !    !else
    !        call CalOneAngContBySurfDistWithTwoInitialPoint_Tan(pTempRotPara(:,1),&
    !            pTempRotPara(:,2),&
    !            InPinionSurfObj,&
    !            InGearSurfObj,&
    !            TempUVInitialRotAng0,&
    !            TempUVInitialRotAng1,&
    !            TempUVInitialValuesPtr1(2:5),&
    !            TempUVInitialValuesPtr2(2:5),&
    !            OutContDisUVPointList(:,i),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
    !            TempError,&
    !            TempNormalNotation)
    !    !end if
    !    TempUVInitialRotAng0=TempUVInitialRotAng1
    !    TempUVInitialRotAng1=InPinionRotAngList(i)
    !    TempUVInitialValuesPtr1=>TempUVInitialValuesPtr2
    !    TempUVInitialValuesPtr2=>OutContDisUVPointList(:,i)
    !    !write(6,*) TempError
    !end do
    !deallocate(pTempUVInitialValues)
    !deallocate(pTempRotPara)    
    !deallocate(pTmpUVTable)
    !return
    !end subroutine
        
    !基于面与面最短距离的接触面计算,通过数据剔除及插值求解，通过网格搜寻得到初值
    subroutine  CalContLineBySurfDistByGridInit_TAN(InPinionRotAngList,&
        InPinionRotAxisAndApex,&
        InGearRotAngList,&
        InGearRotAxisAndApex,&
        InPinionSurfObj,&
        InGearSurfObj,&
        OutContDisUVPointList,&
        InOptPinionGearUVInitialValues,&
        InOptNormalNotation)
    use TAN_CubicSurf
    use TAN_BasicFunction
    use TAN_BasicCoef
    implicit none
    real::InPinionRotAngList(:),InPinionRotAxisAndApex(:),InGearRotAngList(:),InGearRotAxisAndApex(:)
    type(CubicSurf_Tan)::InPinionSurfObj,InGearSurfObj
    real,target::OutContDisUVPointList(:,:)
    real,optional::InOptPinionGearUVInitialValues(:)!1维，第1-2-小轮，第3-4-大轮
    integer,optional::InOptNormalNotation(2)!法向修正符号，指向大轮内部，1，不反向，-1，反向;第1元素，以大轮法向为基准的法向修正符号；第2元素，换面后，以小轮法向为基准的法向修正符号
    integer,allocatable::pTempNormalNotation(:)
    integer::i,TempAngCount
    real,allocatable::pTempRotPara(:,:)!7x2，第1列-小轮，第2列-大轮
    real::TempUVInitialRotAng0Init,TempUVInitialRotAng1Init,TempUVInitialRotAng0,TempUVInitialRotAng1,I21!传动比    
    integer::TempStartIndex,TempError,TempEdgeNotation    
    allocate(pTempRotPara(7,2))
    allocate(pTempNormalNotation(2))
    if (present(InOptNormalNotation)) then
        pTempNormalNotation=InOptNormalNotation
    else
        pTempNormalNotation=0
    end if

    TempAngCount=size(InPinionRotAngList)
    pTempRotPara(2:7,1)=InPinionRotAxisAndApex(1:6)
    pTempRotPara(2:7,2)=InGearRotAxisAndApex(1:6)
    do i=1,TempAngCount
        pTempRotPara(1,1)=InPinionRotAngList(i)
        pTempRotPara(1,2)=InGearRotAngList(i)
        call GetMinDistUVInitialByGrid_TAN(InPinionSurfObj,InGearSurfObj,pTempNormalNotation(1),OutContDisUVPointList(:,i),pTempRotPara(:,1),pTempRotPara(:,2))
        call CalOneAngContBySurfDist_Tan(pTempRotPara(:,1),&
            pTempRotPara(:,2),&
            InPinionSurfObj,&
            InGearSurfObj,&
            OutContDisUVPointList(:,i),&!1-距离，2-5 小轮和大轮UV，6-11 小轮和大轮点
            TempError,&
            pTempNormalNotation(1),&
            pTempNormalNotation(2))
    end do
    deallocate(pTempRotPara)    
    deallocate(pTempNormalNotation)
    return
    end subroutine
    
    !生成曲面UV点云,包括0-1的范围限定
    subroutine GenSurfUVGrid_TAN(InUStart,InUEnd,InVStart,InVend,OutUVGrid)
        use TAN_BasicFunction
        use TAN_CubicSurf
        use blas95
        implicit none    
        real::InUStart,InUEnd,InVStart,InVend,OutUVGrid(:,:,:)
        real::TmpUStart,TmpUEnd,TmpVStart,TmpVend
        !type(CubicSurf_Tan)::InSurfObj
        integer::TempUCount,TempVCount
        real::i,j
        real,pointer::pTempUList(:),pTempVList(:)
        TempUCount=size(OutUVGrid,2)
        TempVCount=size(OutUVGrid,3)
        allocate(pTempUList(TempUCount))
        allocate(pTempVList(TempVCount))
        TmpUStart=InUStart
        call SetUpAndDownLimitValue_Tan(0d0,1d0,TmpUStart)
        TmpUEnd=InUEnd
        call SetUpAndDownLimitValue_Tan(0d0,1d0,TmpUEnd)
        TmpVStart=InVStart
        call SetUpAndDownLimitValue_Tan(0d0,1d0,TmpVStart)
        TmpVEnd=InVEnd
        call SetUpAndDownLimitValue_Tan(0d0,1d0,TmpVEnd)    
        call BuildArithmeticList_Tan(TmpUStart,TmpUEnd,pTempUList)
        call BuildArithmeticList_Tan(TmpVStart,TmpVend,pTempVList)
        do j=1,TempVCount
            call copy(pTempUList,OutUVGrid(1,:,j))
        end do
        do i=1,TempUCount
            call copy(pTempVList,OutUVGrid(2,i,:))
        end do
        deallocate(pTempUList)
        deallocate(pTempVList)
    return
    end subroutine 
    !!基于最短距离求转角差
    !求相对法曲率和长轴
    !计算旋转曲面相对法曲率和度量坐标系
    subroutine CalRotSurfRelativeCurvatureAndMetricCoor(InPinionUV, InGearUV, &
            InPinionRotAng, InGearRotAng,&
            InPinionRotAxisOrigin, InGearRotAxisOrigin,&
            InPinionSurf,InGearSurf,&
            IsGearNormalRevise,&
            OutCurvature,OutMetricCoor,&
            InOptIsExportNoRotMetric)
        use TAN_CubicSurf
        use TAN_DifferentialGeometry
        use TAN_NumericAlgebra
        use TAN_BasicFunction
        use blas95
        implicit none
        real::InPinionUV(2), InGearUV(2), InPinionRotAng, InGearRotAng, InPinionRotAxisOrigin(6), InGearRotAxisOrigin(6)
        type(CubicSurf_Tan)::InPinionSurf,InGearSurf
        integer::IsGearNormalRevise!保证齿轮法向指向大轮内部，1-不反向，-1-反向
        real::OutCurvature(2),OutMetricCoor(4,4)
        integer,optional::InOptIsExportNoRotMetric !是否输出原始度量坐标系，1-是
        real,pointer::pTempCurvature(:,:),pTempMetricCoor(:,:,:),pTempGearDirectAngInPinMetric(:),pTempRelativeCurvature(:)
        real::TempContNormMetricSignValue,tempTest
        integer::i
        allocate(pTempCurvature(2,2))
        allocate(pTempMetricCoor(4,4,2))
        allocate(pTempGearDirectAngInPinMetric(2))
        allocate(pTempRelativeCurvature(3))
        call CalRotSurfPrincipalCurvatureAndMetricCoor_Tan(InPinionUV(1),InPinionUV(2),&
            InPinionRotAng,InPinionRotAxisOrigin,InPinionSurf,pTempCurvature(:,1),pTempMetricCoor(:,:,1))
        call CalRotSurfPrincipalCurvatureAndMetricCoor_Tan(InGearUV(1),InGearUV(2),&
            InGearRotAng,InGearRotAxisOrigin,InGearSurf,pTempCurvature(:,2),pTempMetricCoor(:,:,2))
        !tempTest=pTempCurvature(1,1)
        !pTempCurvature(1,1)=pTempCurvature(2,1)
        !pTempCurvature(2,1)=tempTest
        !write(6,*) pTempMetricCoor(:,:,1)
        !write(6,*) pTempMetricCoor(:,:,2)
        !通过欧拉公式计算小轮在大轮方向的曲率挠率
        !求大轮两度量方向在小轮度量坐标系的有向角
        do i=1,2    
            pTempGearDirectAngInPinMetric(i)=FGetAngBySinCos_TAN(dot(pTempMetricCoor(1:3,2,1),pTempMetricCoor(1:3,i,2)),&
                dot(pTempMetricCoor(1:3,1,1),pTempMetricCoor(1:3,i,2)))
        end do
        
        !确定大轮和小轮法线方向是否相反
        if (dot(pTempMetricCoor(1:3,3,1),pTempMetricCoor(1:3,3,2))<0) then
            TempContNormMetricSignValue=-1d0
        else
            TempContNormMetricSignValue=1d0
        end if
        !write(6,*) FCurvatureByEulerEquation_TAN(pTempCurvature(1,1),pTempCurvature(2,1),0d0,pTempGearDirectAngInPinMetric(1))
        !将大轮度量方向调整到和小轮一致
        pTempRelativeCurvature(1)=pTempCurvature(1,2)-sign(1d0,TempContNormMetricSignValue)*FCurvatureByEulerEquation_TAN(pTempCurvature(1,1),pTempCurvature(2,1),0d0,pTempGearDirectAngInPinMetric(1))
        pTempRelativeCurvature(2)=pTempCurvature(2,2)-sign(1d0,TempContNormMetricSignValue)*FCurvatureByEulerEquation_TAN(pTempCurvature(1,1),pTempCurvature(2,1),0d0,pTempGearDirectAngInPinMetric(2))
        pTempRelativeCurvature(3)=-FTorsionByEulerEquation_TAN(pTempCurvature(1,1),pTempCurvature(2,1),0d0,pTempGearDirectAngInPinMetric(1))
        call ObtainPrincipalCurvatureByEulerEquation_TAN(pTempRelativeCurvature(1),pTempRelativeCurvature(2),pTempRelativeCurvature(3),pTempRelativeCurvature)
        !注意，第二维为短轴
        !进行短轴判断
        !OutCurvature=pTempRelativeCurvature([2,1])
        if (IsGearNormalRevise<0) then
            pTempRelativeCurvature(1:2)=-pTempRelativeCurvature(1:2)
        end if        
        OutMetricCoor=0d0
        if(abs(pTempRelativeCurvature(1))<abs(pTempRelativeCurvature(2))) then!说明1方向相对曲率更小，为长轴方向，所以要第二轴转有向角数即为短轴方向
            call RotVectorByAxis_Tan(pTempRelativeCurvature(3),pTempMetricCoor(1:3,2,2),pTempMetricCoor(1:3,3,2),OutMetricCoor(1:3,2))
            OutCurvature=pTempRelativeCurvature(1:2)
        else!说明2方向相对曲率更小，为长轴方向，所以要1轴转有向角数即为短轴方向
            call RotVectorByAxis_Tan(pTempRelativeCurvature(3),pTempMetricCoor(1:3,1,2),pTempMetricCoor(1:3,3,2),OutMetricCoor(1:3,2))
            OutCurvature=pTempRelativeCurvature([2,1])
        end if        
        !OutMetricCoor(1:3,2)=-OutMetricCoor(1:3,2)
        if (IsGearNormalRevise<0) then
            OutMetricCoor(1:3,3)=-pTempMetricCoor(1:3,3,2)
        else
            call copy(pTempMetricCoor(1:3,3,2),OutMetricCoor(1:3,3))
        end if  
        call CalVectorCrossProduct_Tan(OutMetricCoor(1:3,2),OutMetricCoor(1:3,3),OutMetricCoor(1:3,1))
        call copy(pTempMetricCoor(1:3,4,2),OutMetricCoor(1:3,4))
        OutMetricCoor(4,4)=1d0

        if (present(InOptIsExportNoRotMetric)) then!将坐标系转回原处
            do i=1,3
                call RotVectorByAxis_Tan(-InGearRotAng,OutMetricCoor(1:3,i),InGearRotAxisOrigin(1:3),OutMetricCoor(1:3,i))
            end do
            call RotVectorByAxisAndOrigin_Tan(-InGearRotAng,OutMetricCoor(1:3,4),InGearRotAxisOrigin(1:3),InGearRotAxisOrigin(4:6),OutMetricCoor(1:3,4))
        end if
        deallocate(pTempCurvature)
        deallocate(pTempMetricCoor)
        deallocate(pTempGearDirectAngInPinMetric)
        deallocate(pTempRelativeCurvature)
        return
        end subroutine
    
        !根据坐标系和相对法曲率计算长轴两端点
        subroutine CalMajorAxisEndPointsByCurvatureAndMetricCoor(InMajorCurvature,InContPoint,InMajorDirect,OutEndPoint1,OutEndPoint2)
            use TAN_DifferentialGeometry
            implicit none
            real::InMajorCurvature,InContPoint(3),InMajorDirect(3)
            real::OutEndPoint1(3),OutEndPoint2(3)
            real::TmpDepth,TmpSemiMajorLength
            TmpDepth=0.00635
            !计算长轴半长度
            TmpSemiMajorLength=FCalContactLengthByCurvatureAndDepth_TAN(InMajorCurvature,TmpDepth)/2
            OutEndPoint1=InContPoint-TmpSemiMajorLength*InMajorDirect
            OutEndPoint2=InContPoint+TmpSemiMajorLength*InMajorDirect
            return
        end subroutine

    

    
    
    end module TAN_TCAAlgorithmNew