module TAN_FaceGearTCA   
    use TAN_FaceGearPair
    implicit none
    type::FaceGearTCA_Tan
        type(FaceGearPair_Tan)::DesignGearPair!设计的标准齿轮对
        type(CubicSurf_Tan)::ModifyFaceSurf!修形后的齿轮
        type(CubicSurf_Tan)::InvGearSurf!配对的渐开线齿轮，两者统一到统一坐标系下
        real::i21!齿轮传动比
        !type(CubicSurf_Tan)::ModifyFaceSurfWithHOffset!带有H方向偏移的修形齿轮曲面
        !type(CubicSurf_Tan)::InvFaceSurfWithJOffset
        integer::EaseOffRowCount=41,EaseOffColCount=21
        !real::TransDistance=0d0!面齿轮平移距离
        real::InvInitRotAng,FaceInitRotAng!为了适应VOffset和HOffset，渐开线齿轮和面齿轮的初始旋转角度，将面调整到节点位置所需要的转动角度
        real,allocatable::InvRotAxisAndApex(:)!渐开线齿轮旋转轴和顶点，6元素数组
        real,allocatable::FaceRotAxisAndApex(:)!面齿轮旋转轴和顶点，6元素数组
        real,allocatable::FacePitchCoor(:)!面齿轮空间节点，无偏置
        !real,allocatable::InvPitchCoorWithOffset(:)!带有偏移的渐开线齿轮节线坐标
        !real,allocatable::FacePitchCoorWithOffset(:)!带有偏移的面齿轮节线坐标
    contains 
        procedure::init=>FaceGearTCA_InitRotAxisAndApex_TAN
        final::FaceGearTCASpaceAutoDesturctor
    end type FaceGearTCA_Tan
    contains 
    !初始化FaceGearTCA_Tan对象的InvRotAxisAndApex和FaceRotAxisAndApex数组
    subroutine FaceGearTCA_InitRotAxisAndApex_TAN(this)
        implicit none
        class(FaceGearTCA_Tan)::this
        !初始化InvRotAxisAndApex数组
        if(.not.allocated(this%InvRotAxisAndApex)) then
            allocate(this%InvRotAxisAndApex(6))
        end if
        this%InvRotAxisAndApex = 0d0
        !初始化FaceRotAxisAndApex数组
        if(.not.allocated(this%FaceRotAxisAndApex)) then
            allocate(this%FaceRotAxisAndApex(6))
        end if
        this%FaceRotAxisAndApex = 0d0
        if(.not.allocated(this%FacePitchCoor)) then
            allocate(this%FacePitchCoor(3))
        end if
        this%FacePitchCoor = 0d0
        return
    end subroutine FaceGearTCA_InitRotAxisAndApex_TAN
    
    !析构FaceGearTCA_Tan对象的InvRotAxisAndApex和FaceRotAxisAndApex数组
    subroutine FaceGearTCA_DestroyRotAxisAndApex_TAN(this)
        implicit none
        type(FaceGearTCA_Tan)::this
        !释放InvRotAxisAndApex数组
        if(allocated(this%InvRotAxisAndApex)) then
            deallocate(this%InvRotAxisAndApex)
        end if
        !释放FaceRotAxisAndApex数组
        if(allocated(this%FaceRotAxisAndApex)) then
            deallocate(this%FaceRotAxisAndApex)
        end if
        if(allocated(this%FacePitchCoor)) then
            deallocate(this%FacePitchCoor)
        end if
        return
    end subroutine FaceGearTCA_DestroyRotAxisAndApex_TAN
    subroutine FaceGearTCASpaceAutoDesturctor(this)
        implicit none
        type(FaceGearTCA_Tan)::this
        call FaceGearTCA_DestroyRotAxisAndApex_TAN(this)
    end subroutine FaceGearTCASpaceAutoDesturctor
    !初始化函数
    !1齿面生成部分
    !生成在统一坐标系下的安装位置面齿轮修形曲面,包括标准齿面和带有H方向偏移的齿面
    subroutine FaceGearTCA_GetFaceGearSurf_TAN(this,InGearPairPara,InOriginalModifyFaceSurf,InHOffset,OutOptFaceSurf)
        use TAN_NumericAlgebra
        use TAN_GeometryCone,only:FGetPitchAng_TAN
        implicit none
        type(FaceGearTCA_Tan),target::this
        type(FaceGearPairInput_Tan)::InGearPairPara
        type(CubicSurf_Tan)::InOriginalModifyFaceSurf
        type(CubicSurf_Tan),optional,target::OutOptFaceSurf!如果有输入，就将生成曲面赋值给OutOptFaceSurf
        type(CubicSurf_Tan),pointer::tmpRotSurf
        type(FaceGearPairInput_Tan)::TmpGearInput
        real::InHOffset,tmpPitchAng,tmpRR
        real,allocatable::pTmpFacePoint(:,:,:)
        real,allocatable::pTmpOffsetVec(:)
        !real,allocatable::pTmpRotPitchCoor(:)
        real::tmpTheta1,tmpT
        integer::TmpRCount,TmpHCount,i,j
        allocate(pTmpOffsetVec(3))
        call GetModifyFaceOffsetVector(InGearPairPara%Z1,InGearPairPara%Z12,InGearPairPara%Mn,InGearPairPara%beta,pTmpOffsetVec)    
        TmpGearInput=InGearPairPara
        TmpGearInput%Z1=TmpGearInput%Z12
        TmpGearInput%InvNormalModify=0d0
        !生成标准面齿轮模型
        call this%DesignGearPair%DefinePara(TmpGearInput)
        call GenFaceGearPairBasicFace_Tan(this%DesignGearPair,InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,InOptIsNotSetCutPara=1,InOptCalSurfNotation=1)  
        !生成修形点
        TmpRCount=size(InOriginalModifyFaceSurf%uOriginParaList)
        TmpHCount=size(InOriginalModifyFaceSurf%vOriginParaList)
        !修形面齿轮模型
        allocate(pTmpFacePoint(3,TmpRCount,TmpHCount))
        pTmpFacePoint=InOriginalModifyFaceSurf%SurfCoef(:,1::2,1::2)
        do i=1,size(pTmpFacePoint,2)
            do j=1,size(pTmpFacePoint,3)
                pTmpFacePoint(:,i,j)=pTmpFacePoint(:,i,j)+pTmpOffsetVec!HOffset为设定的VHJ方向偏移量
            end do
        end do
        !带有H方向偏移的修形面
        pTmpFacePoint(3,:,:)=pTmpFacePoint(3,:,:)+InHOffset
        this%FaceRotAxisAndApex=0d0
        this%FaceRotAxisAndApex(3)=1d0!面齿轮的旋转轴为Z轴
        this%FaceRotAxisAndApex(6)=InHOffset
        !!计算面齿轮所需初始转角
        !call FaceGearTheta1AndTEquByRHForInterp(this%DesignGearPair%FaceGear,this%DesignGearPair%FaceGear%RMean,this%DesignGearPair%FaceGear%HMean-this%FaceRotAxisAndApex(6),tmpTheta1,tmpT)
        !!这里的pTmpOffsetVec用于临时存储偏置后的节点坐标
        !call ExplicitFaceGearSurfForInterp(this%DesignGearPair%FaceGear,tmpTheta1,tmpT, pTmpOffsetVec)
        !pTmpOffsetVec(3)=pTmpOffsetVec(3)+this%FaceRotAxisAndApex(6)
        !this%FaceInitRotAng=FGetRotAngForAnyPointToOrigin(pTmpOffsetVec, this%FaceRotAxisAndApex(1:3), this%FaceRotAxisAndApex(4:6),2)
        !!将原始面旋转到新位置
        !do i=1,size(pTmpFacePoint,2)
        !    do j=1,size(pTmpFacePoint,3)
        !        call RotVectorByAxisAndOrigin_Tan(this%FaceInitRotAng,pTmpFacePoint(:,i,j), this%FaceRotAxisAndApex(1:3), this%FaceRotAxisAndApex(4:6),pTmpFacePoint(:,i,j))
        !    end do
        !end do
        
        
        !call BuildCubicSurfObject_Tan(pTmpOffsetVec(1:0),pTmpOffsetVec(1:0),pTmpFacePoint,this%ModifyFaceSurfWithHOffset)
        !call BuildCubicSurfObject_Tan([],)
        !原始的修形面
        if(present(OutOptFaceSurf)) then
            call BuildCubicSurfObject_Tan(pTmpOffsetVec(1:0),pTmpOffsetVec(1:0),pTmpFacePoint,OutOptFaceSurf)   
            tmpRotSurf=>OutOptFaceSurf            
        else
            call BuildCubicSurfObject_Tan(pTmpOffsetVec(1:0),pTmpOffsetVec(1:0),pTmpFacePoint,this%ModifyFaceSurf)  
            tmpRotSurf=>this%ModifyFaceSurf  
        end if
        !计算面齿轮节点       
        tmpPitchAng=FGetPitchAng_TAN(InGearPairPara%z2,InGearPairPara%z12,pi-abs(InGearPairPara%beta))
        tmpRR=InGearPairPara%mn*InGearPairPara%z2/2d0
        this%FacePitchCoor=[-tmpRR,0d0,-tmpRR/tan(tmpPitchAng)]
        this%FaceInitRotAng=FindCubicSurfToPointRotAngInterp_Tan(tmpRotSurf,this%FacePitchCoor,this%FaceRotAxisAndApex(1:3), this%FaceRotAxisAndApex(4:6))
        !将原始面旋转到新位置
        do i=1,size(pTmpFacePoint,2)
            do j=1,size(pTmpFacePoint,3)
                call RotVectorByAxisAndOrigin_Tan(this%FaceInitRotAng,pTmpFacePoint(:,i,j), this%FaceRotAxisAndApex(1:3), this%FaceRotAxisAndApex(4:6),pTmpFacePoint(:,i,j))
            end do
        end do
        call BuildCubicSurfObject_Tan(pTmpOffsetVec(1:0),pTmpOffsetVec(1:0),pTmpFacePoint,tmpRotSurf)
        !!求距离节点的最小距离点
        !allocate(pTmpRotPitchCoor(6))
        !pTmpRotPitchCoor(4:5)=0.5
        !pTmpRotPitchCoor(6)=FindPointToCubicSurfMinL2DistancePower_Tan(this%FacePitchCoor,tmpRotSurf, pTmpRotPitchCoor(4:5))
        !call tmpRotSurf%CalPoint(pTmpRotPitchCoor(4),pTmpRotPitchCoor(5),pTmpRotPitchCoor(1:3))
        !!求需要转角
        !this%FaceInitRotAng=FGetRotAngForAnyPointToOrigin(pTmpRotPitchCoor(1:3), this%FaceRotAxisAndApex(1:3), this%FaceRotAxisAndApex(4:6),2)
        !deallocate(pTmpRotPitchCoor)
        deallocate(pTmpFacePoint)
        deallocate(pTmpOffsetVec)
        return
    end subroutine FaceGearTCA_GetFaceGearSurf_TAN
    !生成在统一坐标系下的安装位置渐开线齿轮修形曲面
    subroutine FaceGearTCA_GetInvGearSurf_TAN(this,InGearPairPara,InInvZOffset,OutOptInvSurf)
        use TAN_FaceGear
        use TAN_GeometryCone,only:FGetPitchAng_TAN
        use TAN_NumericAlgebra
        implicit none
        type(FaceGearTCA_Tan),target::this
        type(FaceGearPairInput_Tan)::InGearPairPara
        real::InInvZOffset!InInvZOffset是为了调整几个坐标系中对渐开线Z位置基准点的差异,因为默认渐开线齿轮的Z位置基准点在齿宽中部，而啮合坐标系Z轴基准点在轴交点
        type(CubicSurf_Tan),optional,target::OutOptInvSurf
        type(CubicSurf_Tan),pointer::tmpRotSurf
        real::tmpBeta,tmpI21,tmpThteta1,tmpPitchAng
        integer::i,j,tmpRowCount,tmpColCount
        real::tmpRR,tmpInitRotAng
        integer::k
        real,allocatable::tmpInvSurfPoint(:,:,:)
        real,allocatable::pTmpFacePoint(:,:,:)
        real,allocatable::pTmpTransMatrix(:,:)
        real,allocatable::pTmpRotPitchCoor(:)
        call FaceGearTCA_GetStandardInvGearSurf_TAN(InGearPairPara,tmpInvSurfPoint)        
        allocate(pTmpTransMatrix(4,4))      
        tmpBeta=-abs(InGearPairPara%beta)
        tmpI21=0d0
        tmpThteta1=0d0
        tmpRowCount=size(tmpInvSurfPoint,2)
        tmpColCount=size(tmpInvSurfPoint,3)
        call FaceGear_M21_Matrix(tmpThteta1,tmpBeta,tmpI21,pTmpTransMatrix)
        allocate(pTmpFacePoint(3,tmpRowCount,tmpColCount))        
        do i=1,tmpRowCount
            do j=1,tmpColCount                
                pTmpFacePoint(:,i,j)=matmul(pTmpTransMatrix(1:3,1:3),tmpInvSurfPoint(1:3,i,j)+[0d0,0d0,InInvZOffset+InGearPairPara%VOffset])!带有V方向偏移的修形面
            end do
        end do        
        !带有J方向偏移的修形面
        pTmpFacePoint(2,:,:)=pTmpFacePoint(2,:,:)+InGearPairPara%JOffset
        !变更转轴和转动中心位置
        this%InvRotAxisAndApex=0d0
        this%InvRotAxisAndApex(3)=1d0!渐开线齿轮的原始旋转轴为Z轴        
        this%InvRotAxisAndApex(1:3)=matmul(pTmpTransMatrix(1:3,1:3),this%InvRotAxisAndApex(1:3))!渐开线在面齿轮坐标系下的旋转轴
        this%InvRotAxisAndApex(4:6)=matmul(pTmpTransMatrix(1:3,1:3),[0d0,0d0,InGearPairPara%VOffset])!渐开线齿轮的旋转轴顶点位置
        this%InvRotAxisAndApex(5)=InGearPairPara%JOffset!渐开线齿轮轴线偏置量

        !原始的渐开线齿面,带有J方向偏移
        if(present(OutOptInvSurf)) then
            call BuildCubicSurfObject_Tan(pTmpTransMatrix(1:0,1),pTmpTransMatrix(1:0,1),pTmpFacePoint,OutOptInvSurf)
            tmpRotSurf=>OutOptInvSurf
        else
            call BuildCubicSurfObject_Tan(pTmpTransMatrix(1:0,1),pTmpTransMatrix(1:0,1),pTmpFacePoint,this%InvGearSurf)
            tmpRotSurf=>this%InvGearSurf
        end if
        !计算渐开线齿轮所需的初始转角
        !计算偏置后的节点
        !tmpRR=-InGearPairPara%mn*InGearPairPara%z12/2d0
        
        
        !计算渐开线齿轮节点及初始转角        
        !tmpPitchAng=FGetPitchAng_TAN(InGearPairPara%z2,InGearPairPara%z12,pi-abs(InGearPairPara%beta))
        !tmpRR=InGearPairPara%mn*InGearPairPara%z2/2d0
        !this%FacePitchCoor=[-tmpRR,0d0,-tmpRR/tan(tmpPitchAng)]
        !求距离节点的最小距离点
        !allocate(pTmpRotPitchCoor(6))
        
        this%InvInitRotAng=FindCubicSurfToPointRotAngInterp_Tan(tmpRotSurf,this%FacePitchCoor,this%InvRotAxisAndApex(1:3), this%InvRotAxisAndApex(4:6))
        !将原始面旋转到新位置
            do i=1,size(pTmpFacePoint,2)
                do j=1,size(pTmpFacePoint,3)
                    call RotVectorByAxisAndOrigin_Tan(this%InvInitRotAng,pTmpFacePoint(:,i,j), this%InvRotAxisAndApex(1:3), this%InvRotAxisAndApex(4:6),pTmpFacePoint(:,i,j))
                end do
            end do
        call BuildCubicSurfObject_Tan(pTmpTransMatrix(1:0,1),pTmpTransMatrix(1:0,1),pTmpFacePoint,tmpRotSurf)
        !!循环两轮呢
        !this%InvInitRotAng=0
        !do k=1,5
        !    pTmpRotPitchCoor(4:5)=0.5
        !    pTmpRotPitchCoor(6)=FindPointToCubicSurfMinL2DistancePower_Tan(this%FacePitchCoor,tmpRotSurf, pTmpRotPitchCoor(4:5))
        !    call tmpRotSurf%CalPoint(pTmpRotPitchCoor(4),pTmpRotPitchCoor(5),pTmpRotPitchCoor(1:3))
        !    !求需要转角
        !    tmpInitRotAng=FGetRotAngForAnyPointToOrigin(pTmpRotPitchCoor(1:3), this%InvRotAxisAndApex(1:3), this%InvRotAxisAndApex(4:6),2)
        !    this%InvInitRotAng=tmpInitRotAng+this%InvInitRotAng        
        !    !将原始面旋转到新位置
        !    do i=1,size(pTmpFacePoint,2)
        !        do j=1,size(pTmpFacePoint,3)
        !            call RotVectorByAxisAndOrigin_Tan(tmpInitRotAng,pTmpFacePoint(:,i,j), this%InvRotAxisAndApex(1:3), this%InvRotAxisAndApex(4:6),pTmpFacePoint(:,i,j))
        !        end do
        !    end do
        !    call BuildCubicSurfObject_Tan(pTmpTransMatrix(1:0,1),pTmpTransMatrix(1:0,1),pTmpFacePoint,tmpRotSurf)
        !end do

        !!面齿轮节点
        !allocate(pTmpInvPitchCoor(9))
        !pTmpInvPitchCoor(7:8)=0.5
        !tmpPitchAng=FGetPitchAng_TAN(InGearPairPara%z2,InGearPairPara%z12,pi-abs(InGearPairPara%beta))
        !tmpRR=InGearPairPara%mn*InGearPairPara%z2/2d0
        !pTmpInvPitchCoor(4:6)=[-tmpRR,0d0,-tmpRR/tan(tmpPitchAng)]
        !!求距离节点的最小距离点
        !pTmpInvPitchCoor(9)=FindPointToCubicSurfMinL2DistancePower_Tan(pTmpInvPitchCoor(4:6),tmpRotInvGear, pTmpInvPitchCoor(7:8))
        !call tmpRotInvGear%CalPoint(pTmpInvPitchCoor(7),pTmpInvPitchCoor(8),pTmpInvPitchCoor(1:3))
        !!求需要转角
        !this%InvInitRotAng=FGetRotAngForAnyPointToOrigin(pTmpInvPitchCoor(1:3), this%InvRotAxisAndApex(1:3), this%InvRotAxisAndApex(4:6),2)
        deallocate(pTmpTransMatrix)
        deallocate(pTmpFacePoint)
        deallocate(tmpInvSurfPoint)
        !deallocate(pTmpRotPitchCoor)
        return
    end subroutine FaceGearTCA_GetInvGearSurf_TAN
    
    !生成在标准渐开线齿面
    subroutine FaceGearTCA_GetStandardInvGearSurf_TAN(InGearPairPara,OutInvSurfPoint)
        use TAN_FaceGear
        implicit none
        type(FaceGearPairInput_Tan)::InGearPairPara
        real,allocatable::OutInvSurfPoint(:,:,:)
        type(InvGear_Tan)::tmpInvGear
        real::tmpFaceRmean,tmpWidth1,tmpWidth2
        !定义齿轮副基本参数
        call tmpInvGear%DefinePara(InGearPairPara%SideNotation,&
            InGearPairPara%SideNotation*abs(InGearPairPara%alphan),&
            InGearPairPara%Mn,&
            InGearPairPara%Z12,&
            InGearPairPara%HaX,&     
            InGearPairPara%HfX,&       
            InGearPairPara%BB)        
        call tmpInvGear%CalcPara(InGearPairPara%Z2,pi-abs(InGearPairPara%beta))
        tmpFaceRmean=InGearPairPara%Z2*InGearPairPara%mn/2
        tmpInvGear%NormalPlus=-SIGN(1d0,tmpInvGear%alphan)
        tmpWidth1=-abs(InGearPairPara%R1-tmpFaceRmean)
        tmpWidth2=abs(InGearPairPara%R2-tmpFaceRmean)
        call GenTheroyModifyInvSurfByRW_Tan(tmpInvGear%ra1,tmpInvGear%rf1,11,tmpWidth1,tmpWidth2,21,tmpInvGear%ModifyCutPara,tmpInvGear)    
        if(allocated(OutInvSurfPoint)) then
            deallocate(OutInvSurfPoint)
        end if
        allocate(OutInvSurfPoint(3,21,11))
        OutInvSurfPoint=tmpInvGear%Surf
        return
    end subroutine FaceGearTCA_GetStandardInvGearSurf_TAN
    
    
    !获取面齿轮的Z向偏置量
    subroutine GetModifyFaceOffsetVector(InZ1,InZ12,InMn,InBeta,OutVector)
        implicit none    
        real:: InZ1, InZ12, InMn, InBeta
        real:: OutVector(:)
        OutVector(1)=0
        OutVector(2)=0
        OutVector(3)=(InZ1-InZ12)*InMn/2d0/cos(InBeta+pi/2)
        return
    end subroutine GetModifyFaceOffsetVector
    
    !2生成差曲面
    subroutine GenFaceGearEaseOffSurf_TAN(InStandardSurf,InModifySurf,InRowCount,InColCount,InNormalNotation,OutEaseOffSurfPoint)
        use TAN_BasicFunction
        implicit none
        type(CubicSurf_Tan)::InStandardSurf
        type(CubicSurf_Tan)::InModifySurf
        integer::InRowCount,InColCount
        integer::InNormalNotation!法向反向符号，1，反向，-1，不反向
        real,pointer::TmpModifySurfPointPtr(:,:,:)
        real,allocatable::OutEaseOffSurfPoint(:,:,:)!第一维，距离，第二维，R，第三维，H
        real,allocatable::pTmpUV(:),pTmpVector(:)
        real,pointer::pTmpRList(:),pTmpHList(:),pTmpInitUList(:),pTmpInitVList(:)
        integer::i,j
        if(allocated(OutEaseOffSurfPoint)) then
            deallocate(OutEaseOffSurfPoint)
        end if
        allocate(OutEaseOffSurfPoint(3,InRowCount,InColCount))
        allocate(pTmpVector(3))
        allocate(pTmpUV(2))
        call BuildArithmeticListAndCreatSpace_Tan(InModifySurf%uOriginParaList(1),InModifySurf%uOriginParaList(size(InModifySurf%uOriginParaList)),InRowCount,pTmpRList)
        call BuildArithmeticListAndCreatSpace_Tan(InModifySurf%vOriginParaList(1),InModifySurf%vOriginParaList(size(InModifySurf%vOriginParaList)),InColCount,pTmpHList)
        call BuildArithmeticListAndCreatSpace_Tan(InStandardSurf%uOriginParaList(1),InStandardSurf%uOriginParaList(size(InStandardSurf%uOriginParaList)),InRowCount,pTmpInitUList)
        call BuildArithmeticListAndCreatSpace_Tan(InStandardSurf%vOriginParaList(1),InStandardSurf%vOriginParaList(size(InStandardSurf%vOriginParaList)),InColCount,pTmpInitVList)        
        TmpModifySurfPointPtr=>InModifySurf%SurfCoef(:,1::2,1::2)
        do i=1,InRowCount   
            do j=1,InColCount
                call CalCubicSurfInterpValue_Tan(pTmpRList(i),pTmpHList(j),InModifySurf,pTmpVector)
                pTmpUV(1)=pTmpInitUList(i)
                pTmpUV(2)=pTmpInitVList(j)
                OutEaseOffSurfPoint(1,i,j)=FindPointToCubicSurfMinL2DirectedDistance_Tan(pTmpVector,InStandardSurf, InNormalNotation,pTmpUV(1:2))
                OutEaseOffSurfPoint(2,i,j)=sqrt(pTmpVector(1)**2+pTmpVector(2)**2)                
                OutEaseOffSurfPoint(3,i,j)=pTmpVector(3)  ! 记录深度
            end do
        end do        
        deallocate(pTmpUV)
        deallocate(pTmpVector)
        deallocate(pTmpRList)
        deallocate(pTmpHList)
        deallocate(pTmpInitUList)
        deallocate(pTmpInitVList)
        return
    end subroutine GenFaceGearEaseOffSurf_TAN
    !计算差曲面并输出到文件
    subroutine GenAndExportFaceGearEaseOffSurfByObj_TAN(this,DirectPath)
        use TAN_BasicFunction
        implicit none
        type(FaceGearTCA_Tan)::this
        character(len=*), intent(in) :: DirectPath
        real,allocatable::pTmpDistTable(:,:,:)        
        call GenFaceGearEaseOffSurf_TAN(this%DesignGearPair%FaceGear%ModifySurf,this%ModifyFaceSurf,this%EaseOffRowCount,this%EaseOffColCount,-this%DesignGearPair%FaceGear%MachineNormalNotation,pTmpDistTable) 
        call ExportMatrixToFile_Tan(pTmpDistTable(1,:,:),DirectPath//'EaseOffFaceDist.dat')
        call ExportMatrixToFile_Tan(pTmpDistTable(2,:,:),DirectPath//'EaseOffFaceR.dat')
        call ExportMatrixToFile_Tan(pTmpDistTable(3,:,:),DirectPath//'EaseOffFaceH.dat')
        deallocate(pTmpDistTable)        
        return
    end subroutine
    !3TCA分析
    !!获取所需的初始旋转角度
    !subroutine FaceGearTCA_SetInitRotAng_TAN(this)
    !    use TAN_NumericAlgebra
    !    implicit none
    !    type(FaceGearTCA_Tan)::this
    !    real,allocatable::pTmpInvFaceCoor(:,:)
    !    real::tmpTheta1,tmpT
    !    allocate(pTmpInvFaceCoor(3,2))
    !    !计算渐开线齿轮所需的初始转角
    !    call this%DesignGearPair%InvGear%Curve%CalPoint(0d0,pTmpInvFaceCoor(1:2,1))
    !    pTmpInvFaceCoor(3,1)=this%DesignGearPair%FaceGear%RMean
    !    !pTmpInvFaceCoor(3,1)
    !    !计算面齿轮所需初始转角
    !    call FaceGearTheta1AndTEquByRHForInterp(this%DesignGearPair%FaceGear,this%DesignGearPair%FaceGear%RMean,this%DesignGearPair%FaceGear%HMean-this%FaceRotAxisAndApex(6),tmpTheta1,tmpT)
    !    call ExplicitFaceGearSurfForInterp(this%DesignGearPair%FaceGear,tmpTheta1,tmpT, pTmpInvFaceCoor(:,2))
    !    pTmpInvFaceCoor(3,2)=pTmpInvFaceCoor(3,2)+this%FaceRotAxisAndApex(6)
    !    this%FaceInitRotAng=FGetRotAngForAnyPointToOrigin(pTmpInvFaceCoor(1:3,2), this%FaceRotAxisAndApex(1:3), this%FaceRotAxisAndApex(4:6),2)
    !    return
    !end subroutine
    
    !生成接触椭圆长轴和传动误差数据
    subroutine GenMajorAxisAndTransErrorData_TAN(this,InGearRotCount,InNormalReviseNotation,&
        OutTCADataTable,&
        InOptGearRotAngMin,InOptGearRotAngMax)
        use iqr_outlier_module
        use TAN_BasicFunction
        use TAN_TCAAlgorithmNew
        use TAN_NumericAlgebra
        use TAN_DifferentialGeometry
        implicit none
        type(FaceGearTCA_Tan)::this
        integer::InGearRotCount
        integer::InNormalReviseNotation(2)!法向修正符号，指向大轮内部，1，不反向，-1，反向;第1元素，以大轮法向为基准的法向修正符号；第2元素，换面后，以小轮法向为基准的法向修正符号
        real,allocatable::OutTCADataTable(:,:)
        real,allocatable::pTmpTCADataList(:)
        real,optional::InOptGearRotAngMin,InOptGearRotAngMax
        real::AngScaleCoef!转角放大系数
        real::tmpGearAngMin,tmpGearAngMax,tmpPinionAngMin,tmpPinionAngMax
        !real,allocatable::pTmpPinGearRotAngList(:,:)
        real,allocatable::pTmpContDisUVPointAngList(:,:),pTmpMetricCoor(:,:),pTmpCurvature(:),pTmpTransError(:)
        
        integer::i
        type(vector_array_real)::TmpContDisUVPointVector,TmpContDisUVPointVector2
        AngScaleCoef=1.5
        if(present(InOptGearRotAngMin)) then
            tmpGearAngMin=InOptGearRotAngMin
        else
            tmpGearAngMin=-AngScaleCoef*2*pi/this%DesignGearPair%FaceGear%Z2/2
        end if
        if(present(InOptGearRotAngMax)) then
            tmpGearAngMax=InOptGearRotAngMax
        else
            tmpGearAngMax=AngScaleCoef*2*pi/this%DesignGearPair%FaceGear%Z2/2
        end if
        if(allocated(OutTCADataTable)) then
            deallocate(OutTCADataTable)
        end if        
        !生成齿轮和小齿轮转角列表
        allocate(pTmpContDisUVPointAngList(13,InGearRotCount))
        !tmpGearAngMin=-0.2*this%DesignGearPair%i21
        tmpPinionAngMin= tmpGearAngMin/this%DesignGearPair%i21
        tmpPinionAngMax= tmpGearAngMax/this%DesignGearPair%i21
        call BuildArithmeticList_Tan(tmpPinionAngMin,tmpPinionAngMax,pTmpContDisUVPointAngList(12,:))
        !pTmpContDisUVPointAngList(12,:)=pTmpContDisUVPointAngList(12,:)+this%InvInitRotAng
        call BuildArithmeticList_Tan(tmpGearAngMin,tmpGearAngMax,pTmpContDisUVPointAngList(13,:))
        !pTmpContDisUVPointAngList(13,:)=pTmpContDisUVPointAngList(13,:)+this%FaceInitRotAng
        !计算接触坐标系和传动误差
        
        !call CalContLineBySurfDist_TAN(pTmpContDisUVPointAngList(12,:),&
        !    this%InvRotAxisAndApex,&
        !    pTmpContDisUVPointAngList(13,:),&
        !    this%FaceRotAxisAndApex,&
        !    this%InvGearSurf,&
        !    this%ModifyFaceSurf,&
        !    pTmpContDisUVPointAngList(1:11,:),&
        !    [0.5,0.5,0.5,0.5],&
        !    InNormalReviseNotation)
        call CalContLineBySurfDistByGridInit_TAN(pTmpContDisUVPointAngList(12,:),&
            this%InvRotAxisAndApex,&
            pTmpContDisUVPointAngList(13,:),&
            this%FaceRotAxisAndApex,&
            this%InvGearSurf,&
            this%ModifyFaceSurf,&
            pTmpContDisUVPointAngList(1:11,:),&
            [0.5,0.5,0.5,0.5],&
            InNormalReviseNotation)
        
        !剔除异常值,第一次
        call GenVectorAfterFilter(pTmpContDisUVPointAngList, 1, TmpContDisUVPointVector)
        !计算传动误差
        allocate(pTmpMetricCoor(4,4))

        allocate(pTmpCurvature(2))
        allocate(pTmpTransError(TmpContDisUVPointVector%size))
        !剔除异常值,第2次
        allocate(pTmpTCADataList(11))
        call TmpContDisUVPointVector2%init(11,TmpContDisUVPointVector%size)

        do i=1,TmpContDisUVPointVector%size
            !!以小轮为基准计算的传动误差
            !call this%InvGearSurf%CalNormal(TmpContDisUVPointVector%data(2,i),TmpContDisUVPointVector%data(3,i),pTmpMetricCoor(1:3,3))
            !call RotVectorByAxis_Tan(TmpContDisUVPointVector%data(12,i),pTmpMetricCoor(1:3,3),this%InvRotAxisAndApex(1:3),pTmpMetricCoor(1:3,3))            
            !OutTCADataTable(1,i)=FCalRotAngByNormalUWithRotDirect_TAN(TmpContDisUVPointVector%data(1,i),TmpContDisUVPointVector%data(6:8,i),pTmpMetricCoor(1:3,3),this%InvRotAxisAndApex(1:3),this%InvRotAxisAndApex(4:6))
            !以大轮为基准计算的传动误差
            call this%ModifyFaceSurf%CalNormal(TmpContDisUVPointVector%data(4,i),TmpContDisUVPointVector%data(5,i),pTmpMetricCoor(1:3,3))
            call RotVectorByAxis_Tan(TmpContDisUVPointVector%data(13,i),pTmpMetricCoor(1:3,3),this%FaceRotAxisAndApex(1:3),pTmpMetricCoor(1:3,3))            
            pTmpTransError(i)=FCalRotAngByNormalUWithRotDirect_TAN(-TmpContDisUVPointVector%data(1,i),&!加了负号，是因为算距离时，是以大轮法线指向外部为基准算的
                TmpContDisUVPointVector%data(9:11,i),pTmpMetricCoor(1:3,3),this%FaceRotAxisAndApex(1:3),this%FaceRotAxisAndApex(4:6))!大轮传动误差
            !计算相对法曲率
            call CalRotSurfRelativeCurvatureAndMetricCoor(TmpContDisUVPointVector%data(2:3,i), TmpContDisUVPointVector%data(4:5,i), &
                TmpContDisUVPointVector%data(12,i), TmpContDisUVPointVector%data(13,i),&
                this%InvRotAxisAndApex, this%FaceRotAxisAndApex,&
                this%InvGearSurf,this%ModifyFaceSurf,&
                InNormalReviseNotation(1),&
                pTmpCurvature,pTmpMetricCoor,InOptIsExportNoRotMetric=1)
            !曲率干涉处理方案
            !!第1种方案，直接剔除
            !if(pTmpCurvature(1)>0) then !曲率不为负，为负说明有干涉了                
            !    pTmpTCADataList(3:5)=pTmpMetricCoor(1:3,4)
            !    call CalMajorAxisEndPointsByCurvatureAndMetricCoor(pTmpCurvature(1),pTmpMetricCoor(1:3,4),pTmpMetricCoor(1:3,1),pTmpTCADataList(6:8),pTmpTCADataList(9:11)) 
            !    pTmpTCADataList(1)=TmpContDisUVPointVector%data(12,i)!小轮转角
            !    pTmpTCADataList(2)=pTmpTransError(i)
            !    call TmpContDisUVPointVector2%push_back(pTmpTCADataList)
            !end if
            !曲率干涉处理方案
            !第2种方案，设定一个较大的正向曲率。
            if(pTmpCurvature(1)>0) then !曲率不为负，为负说明有干涉了   
            else
                pTmpCurvature(1)=0.1
                pTmpCurvature(2)=0.5

            end if
            pTmpTCADataList(3:5)=pTmpMetricCoor(1:3,4)
            call CalMajorAxisEndPointsByCurvatureAndMetricCoor(pTmpCurvature(1),pTmpMetricCoor(1:3,4),pTmpMetricCoor(1:3,1),pTmpTCADataList(6:8),pTmpTCADataList(9:11)) 
            pTmpTCADataList(1)=TmpContDisUVPointVector%data(12,i)!小轮转角
            pTmpTCADataList(2)=pTmpTransError(i)
            call TmpContDisUVPointVector2%push_back(pTmpTCADataList)
            !第2种方案结束
            !OutTCADataTable(3:5,i)=pTmpMetricCoor(1:3,4)
            !call CalMajorAxisEndPointsByCurvatureAndMetricCoor(pTmpCurvature(1),pTmpMetricCoor(1:3,4),pTmpMetricCoor(1:3,1),OutTCADataTable(6:8,i),OutTCADataTable(9:11,i)) 
            !OutTCADataTable(1,i)=TmpContDisUVPointVector%data(12,i)!小轮转角
        end do
        call TmpContDisUVPointVector2%shrink_to_fit()
        allocate(OutTCADataTable(11,TmpContDisUVPointVector2%size))
        OutTCADataTable=TmpContDisUVPointVector2%data        
        OutTCADataTable(2,:)=TmpContDisUVPointVector2%data(2,:)-maxval(TmpContDisUVPointVector2%data(2,:))        !传动误差
        !call ExportMatrixToFile_Tan(OutTCADataTable(1:2,:),'D:\WorkSpace\HengXiang\120\TCAData\TransError.dat',1)
        !open(UNIT=600,File='D:\WorkSpace\HengXiang\120\TCAData\TransError.dat')
        !write(600,*)  OutTCADataTable(1:2,:)
        !close(600)
        !deallocate(pTmpPinGearRotAngList)
        deallocate(pTmpTCADataList)

        deallocate(pTmpContDisUVPointAngList)
        deallocate(pTmpMetricCoor)  
        deallocate(pTmpCurvature)
        return
        
    end subroutine
end module