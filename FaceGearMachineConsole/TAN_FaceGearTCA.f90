
module TAN_FaceGearTCA   
    use TAN_FaceGearPair
    implicit none
    type::FaceGearTCA_Tan
        type(FaceGearPair_Tan)::DesignGearPair!设计的标准齿轮
        type(CubicSurf_Tan)::ModifyFaceSurf!修形后的齿轮
        type(CubicSurf_Tan)::InvFaceSurf!配对的渐开线齿轮，两者统一到统一坐标系下
        !type(CubicSurf_Tan)::ModifyFaceSurfWithHOffset!带有H方向偏移的修形齿轮曲面
        !type(CubicSurf_Tan)::InvFaceSurfWithJOffset
        integer::EaseOffRowCount=41,EaseOffColCount=21
        real::TransDistance=0d0!面齿轮平移距离
    end type FaceGearTCA_Tan
    contains 
    !初始化函数
    !1齿面生成部分
    !生成在统一坐标系下的安装位置面齿轮修形曲面,包括标准齿面和带有H方向偏移的齿面
    subroutine FaceGearTCA_GetFaceGearSurf_TAN(this,InGearPairPara,InOriginalModifyFaceSurf,InHOffset)
        implicit none
        type(FaceGearTCA_Tan)::this
        type(FaceGearPairInput_Tan)::InGearPairPara
        type(CubicSurf_Tan)::InOriginalModifyFaceSurf
        type(FaceGearPairInput_Tan)::TmpGearInput
        real::InHOffset
        real,allocatable::pTmpFacePoint(:,:,:)
        real,allocatable::pTmpOffsetVec(:)
        integer::TmpRCount,TmpHCount,i,j
        allocate(pTmpOffsetVec(3))
        call GetModifyFaceOffsetVector(InGearPairPara%Z1,InGearPairPara%Z12,InGearPairPara%Mn,InGearPairPara%beta,pTmpOffsetVec)    
        TmpGearInput=InGearPairPara
        TmpGearInput%Z1=TmpGearInput%Z12
        TmpGearInput%InvNormalModify=0d0
        !生成标准面齿轮模型
        call this%DesignGearPair%DefinePara(TmpGearInput)
        call GenFaceGearPairBasicFace_Tan(this%DesignGearPair,InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount,InGearPairPara%TheoryFaceGearRowCount,InGearPairPara%TheoryFaceGearColCount)    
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
        !原始的修形面
        call BuildCubicSurfObject_Tan(pTmpOffsetVec(1:0),pTmpOffsetVec(1:0),pTmpFacePoint,this%ModifyFaceSurf)
        !call BuildCubicSurfObject_Tan(pTmpOffsetVec(1:0),pTmpOffsetVec(1:0),pTmpFacePoint,this%ModifyFaceSurfWithHOffset)
        !call BuildCubicSurfObject_Tan([],)
        deallocate(pTmpFacePoint)
        deallocate(pTmpOffsetVec)
        return
    end subroutine FaceGearTCA_GetFaceGearSurf_TAN
    !生成在统一坐标系下的安装位置渐开线齿轮修形曲面
    subroutine FaceGearTCA_GetInvGearSurf_TAN(this,InGearPairPara,InJOffset,InInvZOffset)
        use TAN_FaceGear
        implicit none
        type(FaceGearTCA_Tan)::this
        type(FaceGearPairInput_Tan)::InGearPairPara
        type(CubicSurf_Tan)::InOriginalModifyFaceSurf
        real::InJOffset,InInvZOffset!InInvZOffset是为了调整几个坐标系中对渐开线Z位置基准点的差异
        real::tmpBeta,tmpI21,tmpThteta1
        integer::i,j,tmpRowCount,tmpColCount
        real,allocatable::tmpInvSurfPoint(:,:,:)
        real,allocatable::pTmpFacePoint(:,:,:)
        real,allocatable::pTmpTransMatrix(:,:)               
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
                pTmpFacePoint(:,i,j)=matmul(pTmpTransMatrix(1:3,1:3),tmpInvSurfPoint(1:3,i,j)+[0d0,0d0,InInvZOffset])
            end do
        end do
        !带有J方向偏移的修形面
        pTmpFacePoint(2,:,:)=pTmpFacePoint(2,:,:)+InJOffset
        !原始的渐开线齿面,带有J方向偏移
        call BuildCubicSurfObject_Tan(pTmpTransMatrix(1:0,1),pTmpTransMatrix(1:0,1),pTmpFacePoint,this%InvFaceSurf)
        deallocate(pTmpTransMatrix)
        deallocate(pTmpFacePoint)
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
        call tmpInvGear%CalcPara(InGearPairPara%Z2)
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
    !3
end module
    