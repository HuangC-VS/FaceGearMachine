module TAN_FaceGearTCA   
    use TAN_FaceGearPair
    use HC_NewAddedParam
    implicit none
    type::FaceGearTCA_Tan
        type(FaceGearPair_Tan)::DesignGearPair!��Ƶı�׼���ֶ�
        type(CubicSurf_Tan)::ModifyFaceSurf!���κ�ĳ���
        type(CubicSurf_Tan)::InvGearSurf!��ԵĽ����߳��֣�����ͳһ��ͳһ����ϵ��
        real::i21!���ִ�����
        !type(CubicSurf_Tan)::ModifyFaceSurfWithHOffset!����H����ƫ�Ƶ����γ�������
        !type(CubicSurf_Tan)::InvFaceSurfWithJOffset
        integer::EaseOffRowCount=41,EaseOffColCount=21
        !real::TransDistance=0d0!�����ƽ�ƾ���
        real::InvInitRotAng,FaceInitRotAng!Ϊ����ӦVOffset��HOffset�������߳��ֺ�����ֵĳ�ʼ��ת�Ƕȣ�����������ڵ�λ������Ҫ��ת���Ƕ�
        real,allocatable::InvRotAxisAndApex(:)!�����߳�����ת��Ͷ��㣬6Ԫ������
        real,allocatable::FaceRotAxisAndApex(:)!�������ת��Ͷ��㣬6Ԫ������
        real,allocatable::FacePitchCoor(:)!����ֿռ�ڵ㣬��ƫ��
        !real,allocatable::InvPitchCoorWithOffset(:)!����ƫ�ƵĽ����߳��ֽ�������
        !real,allocatable::FacePitchCoorWithOffset(:)!����ƫ�Ƶ�����ֽ�������
    contains 
        procedure::init=>FaceGearTCA_InitRotAxisAndApex_TAN
        final::FaceGearTCASpaceAutoDesturctor
    end type FaceGearTCA_Tan
    contains 
    !��ʼ��FaceGearTCA_Tan�����InvRotAxisAndApex��FaceRotAxisAndApex����
    subroutine FaceGearTCA_InitRotAxisAndApex_TAN(this)
        implicit none
        class(FaceGearTCA_Tan)::this
        !��ʼ��InvRotAxisAndApex����
        if(.not.allocated(this%InvRotAxisAndApex)) then
            allocate(this%InvRotAxisAndApex(6))
        end if
        this%InvRotAxisAndApex = 0d0
        !��ʼ��FaceRotAxisAndApex����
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
    
    !����FaceGearTCA_Tan�����InvRotAxisAndApex��FaceRotAxisAndApex����
    subroutine FaceGearTCA_DestroyRotAxisAndApex_TAN(this)
        implicit none
        type(FaceGearTCA_Tan)::this
        !�ͷ�InvRotAxisAndApex����
        if(allocated(this%InvRotAxisAndApex)) then
            deallocate(this%InvRotAxisAndApex)
        end if
        !�ͷ�FaceRotAxisAndApex����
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
    !��ʼ������
    !1�������ɲ���
    !������ͳһ����ϵ�µİ�װλ���������������,������׼����ʹ���H����ƫ�Ƶĳ���
    subroutine FaceGearTCA_GetFaceGearSurf_TAN(this,InGearPairPara,InOriginalModifyFaceSurf,InHOffset,InNewParam,OutOptFaceSurf)
        use TAN_NumericAlgebra
        use TAN_GeometryCone,only:FGetPitchAng_TAN
        implicit none
        type(FaceGearTCA_Tan),target::this
        type(FaceGearPairInput_Tan)::InGearPairPara
        type(CubicSurf_Tan)::InOriginalModifyFaceSurf
        type(HC_NewParam_Tan),intent(in)::InNewParam
        type(CubicSurf_Tan),optional,target::OutOptFaceSurf!��������룬�ͽ��������渳ֵ��OutOptFaceSurf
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
        !���ɱ�׼�����ģ��
        call this%DesignGearPair%DefinePara(TmpGearInput)
        call GenFaceGearPairBasicFace_Tan(this%DesignGearPair,InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,InNewParam,InOptIsNotSetCutPara=1,InOptCalSurfNotation=1)
        !�������ε�
        TmpRCount=size(InOriginalModifyFaceSurf%uOriginParaList)
        TmpHCount=size(InOriginalModifyFaceSurf%vOriginParaList)
        !���������ģ��
        allocate(pTmpFacePoint(3,TmpRCount,TmpHCount))
        pTmpFacePoint=InOriginalModifyFaceSurf%SurfCoef(:,1::2,1::2)
        do i=1,size(pTmpFacePoint,2)
            do j=1,size(pTmpFacePoint,3)
                pTmpFacePoint(:,i,j)=pTmpFacePoint(:,i,j)+pTmpOffsetVec!HOffsetΪ�趨��VHJ����ƫ����
            end do
        end do
        !����H����ƫ�Ƶ�������
        pTmpFacePoint(3,:,:)=pTmpFacePoint(3,:,:)+InHOffset
        this%FaceRotAxisAndApex=0d0
        this%FaceRotAxisAndApex(3)=1d0!����ֵ���ת��ΪZ��
        this%FaceRotAxisAndApex(6)=InHOffset
        !!��������������ʼת��
        !call FaceGearTheta1AndTEquByRHForInterp(this%DesignGearPair%FaceGear,this%DesignGearPair%FaceGear%RMean,this%DesignGearPair%FaceGear%HMean-this%FaceRotAxisAndApex(6),tmpTheta1,tmpT)
        !!�����pTmpOffsetVec������ʱ�洢ƫ�ú�Ľڵ�����
        !call ExplicitFaceGearSurfForInterp(this%DesignGearPair%FaceGear,tmpTheta1,tmpT, pTmpOffsetVec)
        !pTmpOffsetVec(3)=pTmpOffsetVec(3)+this%FaceRotAxisAndApex(6)
        !this%FaceInitRotAng=FGetRotAngForAnyPointToOrigin(pTmpOffsetVec, this%FaceRotAxisAndApex(1:3), this%FaceRotAxisAndApex(4:6),2)
        !!��ԭʼ����ת����λ��
        !do i=1,size(pTmpFacePoint,2)
        !    do j=1,size(pTmpFacePoint,3)
        !        call RotVectorByAxisAndOrigin_Tan(this%FaceInitRotAng,pTmpFacePoint(:,i,j), this%FaceRotAxisAndApex(1:3), this%FaceRotAxisAndApex(4:6),pTmpFacePoint(:,i,j))
        !    end do
        !end do
        
        
        !call BuildCubicSurfObject_Tan(pTmpOffsetVec(1:0),pTmpOffsetVec(1:0),pTmpFacePoint,this%ModifyFaceSurfWithHOffset)
        !call BuildCubicSurfObject_Tan([],)
        !ԭʼ��������
        if(present(OutOptFaceSurf)) then
            call BuildCubicSurfObject_Tan(pTmpOffsetVec(1:0),pTmpOffsetVec(1:0),pTmpFacePoint,OutOptFaceSurf)   
            tmpRotSurf=>OutOptFaceSurf            
        else
            call BuildCubicSurfObject_Tan(pTmpOffsetVec(1:0),pTmpOffsetVec(1:0),pTmpFacePoint,this%ModifyFaceSurf)  
            tmpRotSurf=>this%ModifyFaceSurf  
        end if
        !��������ֽڵ�       
        tmpPitchAng=FGetPitchAng_TAN(InGearPairPara%z2,InGearPairPara%z12,pi-abs(InGearPairPara%beta))
        tmpRR=InGearPairPara%mn*InGearPairPara%z2/2d0
        this%FacePitchCoor=[-tmpRR,0d0,-tmpRR/tan(tmpPitchAng)]
        this%FaceInitRotAng=FindCubicSurfToPointRotAngInterp_Tan(tmpRotSurf,this%FacePitchCoor,this%FaceRotAxisAndApex(1:3), this%FaceRotAxisAndApex(4:6))
        !��ԭʼ����ת����λ��
        do i=1,size(pTmpFacePoint,2)
            do j=1,size(pTmpFacePoint,3)
                call RotVectorByAxisAndOrigin_Tan(this%FaceInitRotAng,pTmpFacePoint(:,i,j), this%FaceRotAxisAndApex(1:3), this%FaceRotAxisAndApex(4:6),pTmpFacePoint(:,i,j))
            end do
        end do
        call BuildCubicSurfObject_Tan(pTmpOffsetVec(1:0),pTmpOffsetVec(1:0),pTmpFacePoint,tmpRotSurf)
        !!�����ڵ����С�����
        !allocate(pTmpRotPitchCoor(6))
        !pTmpRotPitchCoor(4:5)=0.5
        !pTmpRotPitchCoor(6)=FindPointToCubicSurfMinL2DistancePower_Tan(this%FacePitchCoor,tmpRotSurf, pTmpRotPitchCoor(4:5))
        !call tmpRotSurf%CalPoint(pTmpRotPitchCoor(4),pTmpRotPitchCoor(5),pTmpRotPitchCoor(1:3))
        !!����Ҫת��
        !this%FaceInitRotAng=FGetRotAngForAnyPointToOrigin(pTmpRotPitchCoor(1:3), this%FaceRotAxisAndApex(1:3), this%FaceRotAxisAndApex(4:6),2)
        !deallocate(pTmpRotPitchCoor)
        deallocate(pTmpFacePoint)
        deallocate(pTmpOffsetVec)
        return
    end subroutine FaceGearTCA_GetFaceGearSurf_TAN
    !������ͳһ����ϵ�µİ�װλ�ý����߳�����������
    subroutine FaceGearTCA_GetInvGearSurf_TAN(this,InGearPairPara,InInvZOffset,OutOptInvSurf)
        use TAN_FaceGear
        use TAN_GeometryCone,only:FGetPitchAng_TAN
        use TAN_NumericAlgebra
        implicit none
        type(FaceGearTCA_Tan),target::this
        type(FaceGearPairInput_Tan)::InGearPairPara
        real::InInvZOffset!InInvZOffset��Ϊ�˵�����������ϵ�жԽ�����Zλ�û�׼��Ĳ���,��ΪĬ�Ͻ����߳��ֵ�Zλ�û�׼���ڳݿ��в�������������ϵZ���׼�����ύ��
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
                pTmpFacePoint(:,i,j)=matmul(pTmpTransMatrix(1:3,1:3),tmpInvSurfPoint(1:3,i,j)+[0d0,0d0,InInvZOffset+InGearPairPara%VOffset])!����V����ƫ�Ƶ�������
            end do
        end do        
        !����J����ƫ�Ƶ�������
        pTmpFacePoint(2,:,:)=pTmpFacePoint(2,:,:)+InGearPairPara%JOffset
        !���ת���ת������λ��
        this%InvRotAxisAndApex=0d0
        this%InvRotAxisAndApex(3)=1d0!�����߳��ֵ�ԭʼ��ת��ΪZ��        
        this%InvRotAxisAndApex(1:3)=matmul(pTmpTransMatrix(1:3,1:3),this%InvRotAxisAndApex(1:3))!�����������������ϵ�µ���ת��
        this%InvRotAxisAndApex(4:6)=matmul(pTmpTransMatrix(1:3,1:3),[0d0,0d0,InGearPairPara%VOffset])!�����߳��ֵ���ת�ᶥ��λ��
        this%InvRotAxisAndApex(5)=InGearPairPara%JOffset!�����߳�������ƫ����

        !ԭʼ�Ľ����߳���,����J����ƫ��
        if(present(OutOptInvSurf)) then
            call BuildCubicSurfObject_Tan(pTmpTransMatrix(1:0,1),pTmpTransMatrix(1:0,1),pTmpFacePoint,OutOptInvSurf)
            tmpRotSurf=>OutOptInvSurf
        else
            call BuildCubicSurfObject_Tan(pTmpTransMatrix(1:0,1),pTmpTransMatrix(1:0,1),pTmpFacePoint,this%InvGearSurf)
            tmpRotSurf=>this%InvGearSurf
        end if
        !���㽥���߳�������ĳ�ʼת��
        !����ƫ�ú�Ľڵ�
        !tmpRR=-InGearPairPara%mn*InGearPairPara%z12/2d0
        
        
        !���㽥���߳��ֽڵ㼰��ʼת��        
        !tmpPitchAng=FGetPitchAng_TAN(InGearPairPara%z2,InGearPairPara%z12,pi-abs(InGearPairPara%beta))
        !tmpRR=InGearPairPara%mn*InGearPairPara%z2/2d0
        !this%FacePitchCoor=[-tmpRR,0d0,-tmpRR/tan(tmpPitchAng)]
        !�����ڵ����С�����
        !allocate(pTmpRotPitchCoor(6))
        
        this%InvInitRotAng=FindCubicSurfToPointRotAngInterp_Tan(tmpRotSurf,this%FacePitchCoor,this%InvRotAxisAndApex(1:3), this%InvRotAxisAndApex(4:6))
        !��ԭʼ����ת����λ��
            do i=1,size(pTmpFacePoint,2)
                do j=1,size(pTmpFacePoint,3)
                    call RotVectorByAxisAndOrigin_Tan(this%InvInitRotAng,pTmpFacePoint(:,i,j), this%InvRotAxisAndApex(1:3), this%InvRotAxisAndApex(4:6),pTmpFacePoint(:,i,j))
                end do
            end do
        call BuildCubicSurfObject_Tan(pTmpTransMatrix(1:0,1),pTmpTransMatrix(1:0,1),pTmpFacePoint,tmpRotSurf)
        !!ѭ��������
        !this%InvInitRotAng=0
        !do k=1,5
        !    pTmpRotPitchCoor(4:5)=0.5
        !    pTmpRotPitchCoor(6)=FindPointToCubicSurfMinL2DistancePower_Tan(this%FacePitchCoor,tmpRotSurf, pTmpRotPitchCoor(4:5))
        !    call tmpRotSurf%CalPoint(pTmpRotPitchCoor(4),pTmpRotPitchCoor(5),pTmpRotPitchCoor(1:3))
        !    !����Ҫת��
        !    tmpInitRotAng=FGetRotAngForAnyPointToOrigin(pTmpRotPitchCoor(1:3), this%InvRotAxisAndApex(1:3), this%InvRotAxisAndApex(4:6),2)
        !    this%InvInitRotAng=tmpInitRotAng+this%InvInitRotAng        
        !    !��ԭʼ����ת����λ��
        !    do i=1,size(pTmpFacePoint,2)
        !        do j=1,size(pTmpFacePoint,3)
        !            call RotVectorByAxisAndOrigin_Tan(tmpInitRotAng,pTmpFacePoint(:,i,j), this%InvRotAxisAndApex(1:3), this%InvRotAxisAndApex(4:6),pTmpFacePoint(:,i,j))
        !        end do
        !    end do
        !    call BuildCubicSurfObject_Tan(pTmpTransMatrix(1:0,1),pTmpTransMatrix(1:0,1),pTmpFacePoint,tmpRotSurf)
        !end do

        !!����ֽڵ�
        !allocate(pTmpInvPitchCoor(9))
        !pTmpInvPitchCoor(7:8)=0.5
        !tmpPitchAng=FGetPitchAng_TAN(InGearPairPara%z2,InGearPairPara%z12,pi-abs(InGearPairPara%beta))
        !tmpRR=InGearPairPara%mn*InGearPairPara%z2/2d0
        !pTmpInvPitchCoor(4:6)=[-tmpRR,0d0,-tmpRR/tan(tmpPitchAng)]
        !!�����ڵ����С�����
        !pTmpInvPitchCoor(9)=FindPointToCubicSurfMinL2DistancePower_Tan(pTmpInvPitchCoor(4:6),tmpRotInvGear, pTmpInvPitchCoor(7:8))
        !call tmpRotInvGear%CalPoint(pTmpInvPitchCoor(7),pTmpInvPitchCoor(8),pTmpInvPitchCoor(1:3))
        !!����Ҫת��
        !this%InvInitRotAng=FGetRotAngForAnyPointToOrigin(pTmpInvPitchCoor(1:3), this%InvRotAxisAndApex(1:3), this%InvRotAxisAndApex(4:6),2)
        deallocate(pTmpTransMatrix)
        deallocate(pTmpFacePoint)
        deallocate(tmpInvSurfPoint)
        !deallocate(pTmpRotPitchCoor)
        return
    end subroutine FaceGearTCA_GetInvGearSurf_TAN
    
    !�����ڱ�׼�����߳���
    subroutine FaceGearTCA_GetStandardInvGearSurf_TAN(InGearPairPara,OutInvSurfPoint)
        use TAN_FaceGear
        implicit none
        type(FaceGearPairInput_Tan)::InGearPairPara
        real,allocatable::OutInvSurfPoint(:,:,:)
        type(InvGear_Tan)::tmpInvGear
        real::tmpFaceRmean,tmpWidth1,tmpWidth2
        !������ָ���������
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
    
    
    !��ȡ����ֵ�Z��ƫ����
    subroutine GetModifyFaceOffsetVector(InZ1,InZ12,InMn,InBeta,OutVector)
        implicit none    
        real:: InZ1, InZ12, InMn, InBeta
        real:: OutVector(:)
        OutVector(1)=0
        OutVector(2)=0
        OutVector(3)=(InZ1-InZ12)*InMn/2d0/cos(InBeta+pi/2)
        return
    end subroutine GetModifyFaceOffsetVector
    
    !2���ɲ�����
    subroutine GenFaceGearEaseOffSurf_TAN(InStandardSurf,InModifySurf,InRowCount,InColCount,InNormalNotation,OutEaseOffSurfPoint)
        use TAN_BasicFunction
        implicit none
        type(CubicSurf_Tan)::InStandardSurf
        type(CubicSurf_Tan)::InModifySurf
        integer::InRowCount,InColCount
        integer::InNormalNotation!��������ţ�1������-1��������
        real,pointer::TmpModifySurfPointPtr(:,:,:)
        real,allocatable::OutEaseOffSurfPoint(:,:,:)!��һά�����룬�ڶ�ά��R������ά��H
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
                OutEaseOffSurfPoint(3,i,j)=pTmpVector(3)  ! ��¼���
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
    !��������沢������ļ�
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
    !3TCA����
    !!��ȡ����ĳ�ʼ��ת�Ƕ�
    !subroutine FaceGearTCA_SetInitRotAng_TAN(this)
    !    use TAN_NumericAlgebra
    !    implicit none
    !    type(FaceGearTCA_Tan)::this
    !    real,allocatable::pTmpInvFaceCoor(:,:)
    !    real::tmpTheta1,tmpT
    !    allocate(pTmpInvFaceCoor(3,2))
    !    !���㽥���߳�������ĳ�ʼת��
    !    call this%DesignGearPair%InvGear%Curve%CalPoint(0d0,pTmpInvFaceCoor(1:2,1))
    !    pTmpInvFaceCoor(3,1)=this%DesignGearPair%FaceGear%RMean
    !    !pTmpInvFaceCoor(3,1)
    !    !��������������ʼת��
    !    call FaceGearTheta1AndTEquByRHForInterp(this%DesignGearPair%FaceGear,this%DesignGearPair%FaceGear%RMean,this%DesignGearPair%FaceGear%HMean-this%FaceRotAxisAndApex(6),tmpTheta1,tmpT)
    !    call ExplicitFaceGearSurfForInterp(this%DesignGearPair%FaceGear,tmpTheta1,tmpT, pTmpInvFaceCoor(:,2))
    !    pTmpInvFaceCoor(3,2)=pTmpInvFaceCoor(3,2)+this%FaceRotAxisAndApex(6)
    !    this%FaceInitRotAng=FGetRotAngForAnyPointToOrigin(pTmpInvFaceCoor(1:3,2), this%FaceRotAxisAndApex(1:3), this%FaceRotAxisAndApex(4:6),2)
    !    return
    !end subroutine
    
    !���ɽӴ���Բ����ʹ����������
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
        integer::InNormalReviseNotation(2)!�����������ţ�ָ������ڲ���1��������-1������;��1Ԫ�أ��Դ��ַ���Ϊ��׼�ķ����������ţ���2Ԫ�أ��������С�ַ���Ϊ��׼�ķ�����������
        real,allocatable::OutTCADataTable(:,:)
        real,allocatable::pTmpTCADataList(:)
        real,optional::InOptGearRotAngMin,InOptGearRotAngMax
        real::AngScaleCoef!ת�ǷŴ�ϵ��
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
        !���ɳ��ֺ�С����ת���б�
        allocate(pTmpContDisUVPointAngList(13,InGearRotCount))
        !tmpGearAngMin=-0.2*this%DesignGearPair%i21
        tmpPinionAngMin= tmpGearAngMin/this%DesignGearPair%i21
        tmpPinionAngMax= tmpGearAngMax/this%DesignGearPair%i21
        call BuildArithmeticList_Tan(tmpPinionAngMin,tmpPinionAngMax,pTmpContDisUVPointAngList(12,:))
        !pTmpContDisUVPointAngList(12,:)=pTmpContDisUVPointAngList(12,:)+this%InvInitRotAng
        call BuildArithmeticList_Tan(tmpGearAngMin,tmpGearAngMax,pTmpContDisUVPointAngList(13,:))
        !pTmpContDisUVPointAngList(13,:)=pTmpContDisUVPointAngList(13,:)+this%FaceInitRotAng
        !����Ӵ�����ϵ�ʹ������
        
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
        
        !�޳��쳣ֵ,��һ��
        call GenVectorAfterFilter(pTmpContDisUVPointAngList, 1, TmpContDisUVPointVector)
        !���㴫�����
        allocate(pTmpMetricCoor(4,4))

        allocate(pTmpCurvature(2))
        allocate(pTmpTransError(TmpContDisUVPointVector%size))
        !�޳��쳣ֵ,��2��
        allocate(pTmpTCADataList(11))
        call TmpContDisUVPointVector2%init(11,TmpContDisUVPointVector%size)

        do i=1,TmpContDisUVPointVector%size
            !!��С��Ϊ��׼����Ĵ������
            !call this%InvGearSurf%CalNormal(TmpContDisUVPointVector%data(2,i),TmpContDisUVPointVector%data(3,i),pTmpMetricCoor(1:3,3))
            !call RotVectorByAxis_Tan(TmpContDisUVPointVector%data(12,i),pTmpMetricCoor(1:3,3),this%InvRotAxisAndApex(1:3),pTmpMetricCoor(1:3,3))            
            !OutTCADataTable(1,i)=FCalRotAngByNormalUWithRotDirect_TAN(TmpContDisUVPointVector%data(1,i),TmpContDisUVPointVector%data(6:8,i),pTmpMetricCoor(1:3,3),this%InvRotAxisAndApex(1:3),this%InvRotAxisAndApex(4:6))
            !�Դ���Ϊ��׼����Ĵ������
            call this%ModifyFaceSurf%CalNormal(TmpContDisUVPointVector%data(4,i),TmpContDisUVPointVector%data(5,i),pTmpMetricCoor(1:3,3))
            call RotVectorByAxis_Tan(TmpContDisUVPointVector%data(13,i),pTmpMetricCoor(1:3,3),this%FaceRotAxisAndApex(1:3),pTmpMetricCoor(1:3,3))            
            pTmpTransError(i)=FCalRotAngByNormalUWithRotDirect_TAN(-TmpContDisUVPointVector%data(1,i),&!���˸��ţ�����Ϊ�����ʱ�����Դ��ַ���ָ���ⲿΪ��׼���
                TmpContDisUVPointVector%data(9:11,i),pTmpMetricCoor(1:3,3),this%FaceRotAxisAndApex(1:3),this%FaceRotAxisAndApex(4:6))!���ִ������
            !������Է�����
            call CalRotSurfRelativeCurvatureAndMetricCoor(TmpContDisUVPointVector%data(2:3,i), TmpContDisUVPointVector%data(4:5,i), &
                TmpContDisUVPointVector%data(12,i), TmpContDisUVPointVector%data(13,i),&
                this%InvRotAxisAndApex, this%FaceRotAxisAndApex,&
                this%InvGearSurf,this%ModifyFaceSurf,&
                InNormalReviseNotation(1),&
                pTmpCurvature,pTmpMetricCoor,InOptIsExportNoRotMetric=1)
            !���ʸ��洦�����
            !!��1�ַ�����ֱ���޳�
            !if(pTmpCurvature(1)>0) then !���ʲ�Ϊ����Ϊ��˵���и�����                
            !    pTmpTCADataList(3:5)=pTmpMetricCoor(1:3,4)
            !    call CalMajorAxisEndPointsByCurvatureAndMetricCoor(pTmpCurvature(1),pTmpMetricCoor(1:3,4),pTmpMetricCoor(1:3,1),pTmpTCADataList(6:8),pTmpTCADataList(9:11)) 
            !    pTmpTCADataList(1)=TmpContDisUVPointVector%data(12,i)!С��ת��
            !    pTmpTCADataList(2)=pTmpTransError(i)
            !    call TmpContDisUVPointVector2%push_back(pTmpTCADataList)
            !end if
            !���ʸ��洦�����
            !��2�ַ������趨һ���ϴ���������ʡ�
            if(pTmpCurvature(1)>0) then !���ʲ�Ϊ����Ϊ��˵���и�����   
            else
                pTmpCurvature(1)=0.1
                pTmpCurvature(2)=0.5

            end if
            pTmpTCADataList(3:5)=pTmpMetricCoor(1:3,4)
            call CalMajorAxisEndPointsByCurvatureAndMetricCoor(pTmpCurvature(1),pTmpMetricCoor(1:3,4),pTmpMetricCoor(1:3,1),pTmpTCADataList(6:8),pTmpTCADataList(9:11)) 
            pTmpTCADataList(1)=TmpContDisUVPointVector%data(12,i)!С��ת��
            pTmpTCADataList(2)=pTmpTransError(i)
            call TmpContDisUVPointVector2%push_back(pTmpTCADataList)
            !��2�ַ�������
            !OutTCADataTable(3:5,i)=pTmpMetricCoor(1:3,4)
            !call CalMajorAxisEndPointsByCurvatureAndMetricCoor(pTmpCurvature(1),pTmpMetricCoor(1:3,4),pTmpMetricCoor(1:3,1),OutTCADataTable(6:8,i),OutTCADataTable(9:11,i)) 
            !OutTCADataTable(1,i)=TmpContDisUVPointVector%data(12,i)!С��ת��
        end do
        call TmpContDisUVPointVector2%shrink_to_fit()
        allocate(OutTCADataTable(11,TmpContDisUVPointVector2%size))
        OutTCADataTable=TmpContDisUVPointVector2%data        
        OutTCADataTable(2,:)=TmpContDisUVPointVector2%data(2,:)-maxval(TmpContDisUVPointVector2%data(2,:))        !�������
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