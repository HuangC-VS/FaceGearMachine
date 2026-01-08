
module TAN_FaceGearTCA   
    use TAN_FaceGearPair
    implicit none
    type::FaceGearTCA_Tan
        type(FaceGearPair_Tan)::DesignGearPair!设计的标准齿轮
        type(CubicSurf_Tan)::ModifyFaceSurf!修形后的齿轮
        integer::EaseOffRowCount=41,EaseOffColCount=21
        real::TransDistance=0d0!面齿轮平移距离
    end type FaceGearTCA_Tan
    contains 
    !初始化函数
    subroutine FaceGearTCA_Init_TAN(this,InGearPairPara,InOriginalModifyFaceSurf)
        implicit none
        type(FaceGearTCA_Tan)::this
        type(FaceGearPairInput_Tan)::InGearPairPara
        type(CubicSurf_Tan)::InOriginalModifyFaceSurf
        type(FaceGearPairInput_Tan)::TmpGearInput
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
                pTmpFacePoint(:,i,j)=pTmpFacePoint(:,i,j)+pTmpOffsetVec
            end do
        end do
        call BuildCubicSurfObject_Tan(pTmpOffsetVec(1:0),pTmpOffsetVec(1:0),pTmpFacePoint,this%ModifyFaceSurf)
        !call BuildCubicSurfObject_Tan([],)
        deallocate(pTmpFacePoint)
        deallocate(pTmpOffsetVec)
        return
    end subroutine FaceGearTCA_Init_TAN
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
    
    !生成差曲面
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
end module
    