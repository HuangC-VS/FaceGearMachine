module TAN_FaceGearPair
    use iso_c_binding, only: c_ptr, c_f_pointer,c_loc
    use vector_array_module
    use TAN_BasicCoef
    use TAN_CubicSurf
    use TAN_CubicSpline
    use TAN_InvGear
    use TAN_FaceCutPara
    use TAN_FaceRoller
    use TAN_FaceWorm
    use TAN_FaceGear
    use HC_NewAddedParam
    implicit none
    type::FaceGearPairInput_Tan
        !���ָ���������
        integer:: SideNotation=1  !��Ӧ�����棬1-Z�����棬-1-Z������
        real:: beta=-90*degree  !������������ϸ����߼нǣ���λ��
        real:: alphan=25*degree  !���ַ���ѹ���ǣ���λ��
        real:: Mn=1.d0  !ģ��
        real:: Z1=23.d0  !С���ֳ���
        real:: Z12= 23.0d0!ԭʼС�ֳ���
        real:: Z2=86.d0  !����ֳ���
        real:: BB=20.d0  !�ݿ�
        real:: HaX=1.25d0  !����ϵ��
        real:: HfX=1.d0  !����ϵ��
        real:: R1=162 !������ھ�
        real:: R2=182 !������⾶
        real:: InvNormalModify=0.0!����������
        !���ֻ�������
        real:: Dg=160.d0  !����ֱ��
        real:: AlphanTooth=20.0*degree  !���ַ���ѹ����
        real:: Sg=1.3d0  !���ֳݶ���
        real:: Hg=1.0d0  !���ֳݸ�������
        real:: Tg=45.d0  !���ֿ��
        real:: Ypm=-247.5
        !�ϸ˻�������
        real:: Dwa0=250.16d0  !�ϸ˳�ʼ��
        real:: DaWorm=250d0  !�ϸ˴�
        real:: Tw=42.d0  !�ϸ�ë�����
        real:: S=41.d0  !�ϸ��п�
        real::deltaS=0.02!�뾶���������������
        real::SideTolerence=0.08!ɰ�ֵ�ǰ����RL��ͼ16
        real:: DeltaDepthForCylinda=0.02d0  !�ϸ���Բ�����Ե���        
        real:: WormN=1.d0  !�ϸ˳���
        integer::SpiralNotation=-1!�����ʶ��-1������1����    
        !������������,����MachineBase_TAN���������������ṹ��
        real :: ypw = -247.5d0           ! ���ֻ�׼λ��
        real :: ycw = -196.165d0         ! ɰ�ֻ�׼λ��
        real :: zbd = 1068.443d0         ! �����׼λ��
        real :: transsp = 0d0            ! ��������
        real :: xbc = 0.068d0            ! X��ƫ��
        real :: t = 60d0                 ! ��Ȳ���T
        real :: tf = 57d0                ! ��Ȳ���Tf
        real :: deltaac = 0.48d0         ! AC����ƫ��
        real :: deltaab = -0.5d0         ! AB����ƫ��         
        !�ӹ���������
        integer::Niap=41!��������
        real::z0=0d0!��ʼ�Ե�ʱZ���꣬Ӧ��Ӧ�ݶ�λ��
        real::CInit=0d0!��ʼ�Ե�ʱC��λ��
        real::StartDepth=7.7!ĥ�����
        real::TargeDepth=9!ĥ�����
        real::DepthIncr=0.01!ĥ���������
        real::GrindSpeed=2000!ɰ��ת��
        real::GrindFeedSpeed=16!�����ٶ�
        real::WormModifySpeed=0d0!�ϸ�����ת��
        !������������
        real::DeltaRIn
        real::DeltaROut
        real::HDeltaGen
        real::HDeltaDing
        real::B1
        real::H1
        real::B2
        real::H2
        integer::MeasureRCount
        integer::MeasureHCount
        !����ʱԭʼ��������
        integer::IsSetWormModifyPara=1!�Ƿ��趨ԭʼ�ϸ�����ϵ��,1-�趨��0-���趨
        real::A0P !��һ��0������ϵ����ҲҪ��Ϊ���
        real::A1P !��һ��1������ϵ����ҲҪ��Ϊ���
        real::A2P !��һ��2������ϵ����ҲҪ��Ϊ���
        real::A0N !�ڶ���0������ϵ����ҲҪ��Ϊ���
        real::A1N !�ڶ���1������ϵ����ҲҪ��Ϊ���
        real::A2N !�ڶ���2������ϵ����ҲҪ��Ϊ���
        real::UYOffset !3������ϵ��
        real::UZOffset !4������ϵ��
        real::ReferPointX !�ο���X����
        real::ReferPointY !�ο���Y����
        !TCA��������
        real::VOffset=0d0!С��������ƫ����
        real::HOffset=0d0!���������ƫ����
        real::JOffset=0d0!С�����߷���ƫ����
        !�������
        real::WormMinWidth=0d0  !�ϸ���С���
        !����Ҫ���벿��
        real:: OverCutLengthForCylinda=2d0  !�ϸ���Բ���˳�����
        real:: ExCircleThetaIncr=0.3d0  !����Բʱ�Ƕȷָ����
        integer::RoughCutCount=3  !���нǶȷָ���
        integer:: TheoryInvGearRowCount=21  !�ݿ�������
        integer:: TheoryInvGearColCount=11  !�ݸ߷������
        integer:: TheoryFaceGearRowCount=21  !�ݿ�������
        integer:: TheoryFaceGearColCount=11  !�ݸ߷������
        integer:: TheoryWormRowCount=101  !�ݿ�������
        integer:: TheoryWormColCount=61  !�ݸ߷������
    end type
    type::FaceGearPair_Tan
        real::i21
        !real::i1w
        !real::i2w
        !real::iw1
        !real::iw2
        !real::iwg2!�������ӹ�ʱ����������ϸ˴�����
        type(InvGear_Tan)::InvGear  ! �µĺϲ����滻ԭ�е�StandardInv��ThoeryModifyInvGear
        !type(InvGear_Tan)::StandardInvGear  ! ��׼�����߳���
        type(FaceGear_Tan)::FaceGear
        !type(FaceCutPara_Tan)::CutPara
        !type(FaceRoller_Tan)::Roller
        type(FaceWorm_Tan)::Worm
        !����������
        !real::cos_a
        !real::sin_a
        !real::cos2_a
        !real::sin2_a
        !real::cos_sin_a
        integer::CreatMethod=0
    contains 
    procedure,pass(OutFaceGear):: DefinePara=>DefineFaceGearPairParaByObj_Tan
    !procedure,pass(OutFaceGear):: GenBasicFace=>GenFaceGearPairBasicFace_Tan
    end type FaceGearPair_Tan

contains
    !ɾ�����ֿռ�
    subroutine DeleteTheorySurfSpace_Tan(FaceSurfName)    
    implicit none
    type(FaceGearPair_Tan)::FaceSurfName
    call DeleteTheoryFaceGearSurfSpace_Tan(FaceSurfName%FaceGear)    
    call FaceSurfName%InvGear%DeleteSpace()  ! ʹ���µĺϲ����ɾ������
    call DeleteWormSpace_Tan(FaceSurfName%Worm) 
    FaceSurfName%CreatMethod=0
    return
    end subroutine

    subroutine CalTheoryFaceToothParaWithoutPara_Tan(OutFaceGear)    
    use TAN_InvGear
    implicit none
    type(FaceGearPair_Tan)::OutFaceGear
    ! ���ø�����ļ��㷽��
    call OutFaceGear%InvGear%CalcPara(OutFaceGear%FaceGear%Z2,pi-abs(OutFaceGear%FaceGear%beta))  ! ����Ϊʹ���µĺϲ���
    call OutFaceGear%FaceGear%CalcPara(OutFaceGear%InvGear)
    ! ������������
    OutFaceGear%InvGear%NormalPlus=-SIGN(1d0,OutFaceGear%InvGear%alphan)  ! ����Ϊʹ���µĺϲ����NormalPlus���� 
    return
    end subroutine
    !����FaceGearPairInput_Tan����ͼ�����ָ���������
    subroutine DefineFaceGearPairParaByObj_Tan(InFaceGearPairInput,OutFaceGear)
    implicit none
    type(FaceCutPara_Tan)::TestCut
    type(FaceGearPairInput_Tan)::InFaceGearPairInput
    class(FaceGearPair_Tan)::OutFaceGear
    !������ָ���������
    call OutFaceGear%InvGear%DefinePara(InFaceGearPairInput%SideNotation,&
        InFaceGearPairInput%SideNotation*abs(InFaceGearPairInput%alphan),&
        InFaceGearPairInput%Mn,&
        InFaceGearPairInput%Z1,&
        InFaceGearPairInput%HaX,&
        InFaceGearPairInput%HfX,&
        InFaceGearPairInput%BB)
    call OutFaceGear%FaceGear%DefinePara(&
        InFaceGearPairInput%SideNotation,&
        InFaceGearPairInput%SideNotation*abs(InFaceGearPairInput%alphan),&
        InFaceGearPairInput%Mn,&
        InFaceGearPairInput%Z2,&
        InFaceGearPairInput%beta,&
        InFaceGearPairInput%BB,&
        InFaceGearPairInput%R1,&
        InFaceGearPairInput%R2)
    OutFaceGear%i21=real(OutFaceGear%InvGear%Z1)/real(OutFaceGear%FaceGear%Z2)
    call CalTheoryFaceToothParaWithoutPara_Tan(OutFaceGear)  
    !�������������˶�����
    OutFaceGear%InvGear%ModifyCutPara%ItgCoef(3)=FGetA2ByObj(OutFaceGear%InvGear, -InFaceGearPairInput%InvNormalModify*InFaceGearPairInput%SideNotation)
    !������ֲ���
    call OutFaceGear%Worm%Roller%init(InFaceGearPairInput%Sg,InFaceGearPairInput%Dg,InFaceGearPairInput%SideNotation*abs(InFaceGearPairInput%AlphanTooth),InFaceGearPairInput%Hg,InFaceGearPairInput%Tg,inYpw=InFaceGearPairInput%Ypm)    
    call OutFaceGear%Worm%Roller%CalcPara(OutFaceGear%InvGear)
    OutFaceGear%Worm%Roller%rcm=OutFaceGear%Worm%Roller%GetRcm(OutFaceGear%InvGear%hf1)
    !�����ϸ˲���
    call OutFaceGear%Worm%DefinePara(InFaceGearPairInput%WormN,InFaceGearPairInput%DaWorm,InFaceGearPairInput%SpiralNotation)
    call OutFaceGear%Worm%CutPara%init(OutFaceGear%InvGear%rm1)
    call OutFaceGear%Worm%CalcPara(OutFaceGear%InvGear,OutFaceGear%FaceGear%Z2)  
    return
    end subroutine
    !�����ϸ�����
    subroutine GenFaceGearPairWormSurf_Tan(InRowCount,InColCount,OutFaceGear)
    implicit none
    integer::InRowCount,InColCount
    type(FaceGearPair_Tan)::OutFaceGear
    real,allocatable::pTmpThetaG2(:)
    !�õ��ϸ˳��淶Χ
    allocate(pTmpThetaG2(4))
    call GetTheoryThetaG2RangeByTAndR_TAN(OutFaceGear%FaceGear,pTmpThetaG2(1:2))
    pTmpThetaG2(3)=minval(pTmpThetaG2(1:2))-0.02
    pTmpThetaG2(4)=maxval(pTmpThetaG2(1:2))+0.02
    call GenTheoryRollerWormSurfByThetaG2AndH_Tan(pTmpThetaG2(3),pTmpThetaG2(4),InRowCount,-OutFaceGear%InvGear%hf1,OutFaceGear%InvGear%ha1,InColCount,OutFaceGear%Worm,OutFaceGear%Worm)
    return
    end subroutine

    !���ɳ��ֶԻ�������,���������ν�����״������״�Ͷ�Ӧ�����α�ע�����
    subroutine GenFaceGearPairBasicFace_Tan(OutFaceGear,InFaceRowCount,InFaceColCount,InWormRowCount,InWormColCount,InNewParam,InOptIsNotSetCutPara,InOptCalSurfNotation)
    use TAN_BasicFunction    
    implicit none
    !type(FaceGearPairInput_Tan)::InFaceGearPairInput
    type(FaceGearPair_Tan)::OutFaceGear
    integer::InFaceRowCount,InFaceColCount,InWormRowCount,InWormColCount
    type(HC_NewParam_Tan),intent(in)::InNewParam
    integer,optional::InOptIsNotSetCutPara !������Ͳ������ϸ˼ӹ�����
    integer,optional::InOptCalSurfNotation !�����������ͱ�ʶ���������룬ȫ�����㣬0-�ϸ������������ֶ�������,1-ֻ��������֣�2-ֻ�����ϸ���
    real::tmpWidth1,tmpWidth2
    !real::tmpThetaG2Min,tmpThetaG2Max
    !real,allocatable::pTmpThetaG2(:)
    !���ö���������ӳ���
    !call DefineFaceGearPairParaByObj_Tan(InFaceGearPairInput,OutFaceGear)    
    !�������ν����߳���  
    tmpWidth1=-abs(OutFaceGear%FaceGear%RMin-OutFaceGear%FaceGear%RMean)
    tmpWidth2=abs(OutFaceGear%FaceGear%RMax-OutFaceGear%FaceGear%RMean)
    call GenTheroyModifyInvSurfByRW_Tan(OutFaceGear%InvGear%ra1,OutFaceGear%InvGear%rf1,11,tmpWidth1,tmpWidth2,21,OutFaceGear%InvGear%ModifyCutPara,OutFaceGear%InvGear)    
    
    !�������������
    call GenTheroyFaceSurfByRH_Tan(OutFaceGear%FaceGear%RMin,OutFaceGear%FaceGear%RMax,InFaceRowCount,-OutFaceGear%InvGear%ra1,-OutFaceGear%InvGear%rf1,InFaceColCount,OutFaceGear%InvGear,OutFaceGear%FaceGear,InNewParam)
    !���ɹ�������
    call GenTransitionCurve_TAN(OutFaceGear%FaceGear,21,OutFaceGear%FaceGear%TransitionLineByR,OutFaceGear%FaceGear%TransitionRHLineByR)
    if(present(InOptCalSurfNotation)) then
        if(InOptCalSurfNotation==1) then
            !�������γ���
            call GenModifyFaceSurfByInternalRH_Tan(InFaceRowCount,InFaceColCount,OutFaceGear%FaceGear,InNewParam)
        else if(InOptCalSurfNotation==2) then
            !�����ϸ���
            call GenFaceGearPairWormSurf_Tan(InWormRowCount,InWormColCount,OutFaceGear)  
        else
        end if             
    else
        !���ɳ������ϸ���
        call GenFaceGearPairWormSurf_Tan(InWormRowCount,InWormColCount,OutFaceGear)  
        !�������γ���
        call GenModifyFaceSurfByInternalRH_Tan(InFaceRowCount,InFaceColCount,OutFaceGear%FaceGear,InNewParam)
    end if

    !���ɶ�Ӧ��������ֵ��ϸ���ӹ�����
    !write(6,*) OutFaceGear%Worm%CutPara%ItgCoef
    if(present(InOptIsNotSetCutPara)) then
    else
        call GetWormProfileCutPara_Tan(OutFaceGear%InvGear,OutFaceGear%Worm,OutFaceGear%Worm%CutPara)    
    end if
    !call ExportUGCurvePoint_Tan(OutFaceGear%InvGear%Curve%Cscoef(:,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\TestInvSurf.dat')
    !write(6,*) OutFaceGear%Worm%CutPara%ItgCoef
    return
    end subroutine
    
    !!���ɳ��ֶ���������γ���
    !subroutine GenFaceGearPairModifyFace_Tan(InRowCount,InColCount,OutFaceGearPair)
    !use TAN_BasicFunction    
    !implicit none
    !!type(FaceGearPairInput_Tan)::InFaceGearPairInput
    !type(FaceGearPair_Tan)::OutFaceGear
    !real::tmpWidth,tmpThetaG2Min,tmpThetaG2Max
    !real,allocatable::pTmpThetaG2(:)
    !
    !!���ɽ����߳���
    !tmpWidth=abs(OutFaceGear%FaceGear%RMax-OutFaceGear%FaceGear%RMean)
    !call GenTheroyModifyInvSurfByRW_Tan(OutFaceGear%InvGear%ra1,OutFaceGear%InvGear%rf1,11,-tmpWidth,tmpWidth,21,OutFaceGear%Worm%CutPara,OutFaceGear%InvGear)
    !
    !
    !
    !!���ö���������ӳ���
    !!call DefineFaceGearPairParaByObj_Tan(InFaceGearPairInput,OutFaceGear)
    !!�����
    !!����RH����
    !call GenTheroyFaceSurfByRH_Tan(OutFaceGear%FaceGear%RMin,OutFaceGear%FaceGear%RMax,21,-OutFaceGear%InvGear%ra1,-OutFaceGear%InvGear%rf1,11,OutFaceGear%InvGear,OutFaceGear%FaceGear)
    !!,182.,21,-51.,-42.,11,testFaceGear%InvGear,OutFaceGear%FaceGear
    !!call ExportUGSurfPoint(OutFaceGear%FaceGear%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FFaceSurf.dat')
    !
    !!call ExportUGSurfPoint(OutFaceGear%InvGear%Surf,'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FInvSurf.dat')
    !allocate(pTmpThetaG2(2))
    !pTmpThetaG2(1)=-0.46*OutFaceGear%FaceGear%sideNotation
    !pTmpThetaG2(2)=0.3*OutFaceGear%FaceGear%sideNotation
    !tmpThetaG2Min=minval(pTmpThetaG2)
    !tmpThetaG2Max=maxval(pTmpThetaG2)
    !call GenTheoryRollerWormSurfByThetaG2AndH_Tan(tmpThetaG2Min,tmpThetaG2Max,101,-OutFaceGear%InvGear%hf1,OutFaceGear%InvGear%ha1,61,OutFaceGear%Worm,OutFaceGear%Worm)
    !!call ExportUGSurfPoint(OutFaceGear%Worm%Surf%SurfCoef(:,1::2,1::2),'D:\WorkSpace\HengXiang\120\CADModel\20250714-MachineTool\FWormSurf.dat')
    !deallocate(pTmpThetaG2)
    !return
    !end subroutine GenFaceGearPairModifyFace_Tan
    

    !���ļ���������ֶԻ�������
    subroutine ExportFaceGearPairBasicFaceToFile_Tan(InFaceGearPair,OutPath,InOptExportedFaceSurfType,InOptIsExportWorm)
    use TAN_BasicFunction    
    implicit none
    type(FaceGearPair_Tan), intent(in) :: InFaceGearPair
    character(len=*), intent(in) :: OutPath
    integer,optional::InOptExportedFaceSurfType !�������������γ��棬������������γ���
    integer,optional::InOptIsExportWorm !�Ƿ�����ϸ˳��棬��������������
    real,allocatable::pTmpTransitionLineRH(:,:)
    allocate(pTmpTransitionLineRH(2,size(InFaceGearPair%FaceGear%TransitionRHLineByR%Cscoef(:,1::2),2)))
    if(InFaceGearPair%FaceGear%SideNotation==1) then
        if(present(InOptExportedFaceSurfType)) then
            call ExportUGSurfPoint(InFaceGearPair%FaceGear%Surf%SurfCoef(:,1::2,1::2),OutPath//'FaceGearSurfP.dat')
        else
            call ExportUGSurfPoint(InFaceGearPair%FaceGear%ModifySurf%SurfCoef(:,1::2,1::2),OutPath//'FaceGearSurfP.dat')
        end if
        call ExportUGSurfPoint(InFaceGearPair%InvGear%Surf,OutPath//'InvGearSurfP.dat')
        if(present(InOptIsExportWorm)) then
            call ExportUGSurfPoint(InFaceGearPair%Worm%Surf%SurfCoef(:,1::2,1::2),OutPath//'WormSurfP.dat')
        end if
        call ExportUGCurvePoint_Tan(InFaceGearPair%FaceGear%TransitionLineByR%Cscoef(:,1::2),OutPath//'TransitionLineP.dat')    
        pTmpTransitionLineRH(1,:)=InFaceGearPair%FaceGear%TransitionRHLineByR%OriginPointPara
        pTmpTransitionLineRH(2,:)=InFaceGearPair%FaceGear%TransitionRHLineByR%Cscoef(1,1::2)
        call ExportUGCurvePoint_Tan(pTmpTransitionLineRH,OutPath//'TransitionLineRHP.dat') !��������RH�����б�
    else
        if(present(InOptExportedFaceSurfType)) then
            call ExportUGSurfPoint(InFaceGearPair%FaceGear%Surf%SurfCoef(:,1::2,1::2),OutPath//'FaceGearSurfN.dat')
        else
            call ExportUGSurfPoint(InFaceGearPair%FaceGear%ModifySurf%SurfCoef(:,1::2,1::2),OutPath//'FaceGearSurfN.dat')
        end if
        call ExportUGSurfPoint(InFaceGearPair%InvGear%Surf,OutPath//'InvGearSurfN.dat')
        if(present(InOptIsExportWorm)) then
            call ExportUGSurfPoint(InFaceGearPair%Worm%Surf%SurfCoef(:,1::2,1::2),OutPath//'WormSurfN.dat')
        end if        
        call ExportUGCurvePoint_Tan(InFaceGearPair%FaceGear%TransitionLineByR%Cscoef(:,1::2),OutPath//'TransitionLineN.dat') 
        pTmpTransitionLineRH(1,:)=InFaceGearPair%FaceGear%TransitionRHLineByR%OriginPointPara
        pTmpTransitionLineRH(2,:)=InFaceGearPair%FaceGear%TransitionRHLineByR%Cscoef(1,1::2)
        call ExportUGCurvePoint_Tan(pTmpTransitionLineRH,OutPath//'TransitionLineRHN.dat')  !��������RH�����б�
    end if
    
    deallocate(pTmpTransitionLineRH)
    
    return
    end subroutine
    

end module