module TAN_FaceRoller
    implicit none
    
    type::FaceRoller_Tan
        real::Dg=0d0,alphan=0d0, CorrectAngle=0d0,Sg=0d0,Hg=0d0,Tg=0d0
        real::Rm=75d0!滚子节圆半径
        real::Rca,Rcm=0d0!加工内半径
    contains
        procedure::init=>FaceRoller_Init_Tan
        procedure::destroy=>FaceRoller_Destroy_Tan
        procedure::getRcm=>FaceRoller_GetRcm_Tan
        procedure::define=>FaceRoller_Define_Tan
        final::FaceRoller_AutoDestroy_Tan
    end type
    
    contains
    
    ! 初始化方法
    subroutine FaceRoller_Init_Tan(this, InDg, InAlphan, InSg, InHg, InTg, InToothAlphan)
        implicit none
        class(FaceRoller_Tan)::this
        real::InDg,InAlphan,InSg,InHg,InTg 
        real::InToothAlphan!要加工的齿轮压力角,通过这个参数来确定加工刀具和齿轮
        
        call this%destroy()
        this%Dg=InDg    
        this%alphan=InAlphan
        this%Sg=InSg
        this%Hg=InHg
        this%Tg=InTg
        this%CorrectAngle=SIGN(abs(InToothAlphan)-abs(this%alphan),InToothAlphan)
        this%rca=this%Dg/2-this%Hg
        this%rcm=this%getRcm(this%rca, 0d0, this%alphan, this%CorrectAngle)
    end subroutine FaceRoller_Init_Tan
    
    ! 销毁方法
    subroutine FaceRoller_Destroy_Tan(this)
        implicit none
        class(FaceRoller_Tan)::this
        ! 目前没有动态分配的内存需要释放
        return
    end subroutine FaceRoller_Destroy_Tan
    
    ! 自动销毁方法
    subroutine FaceRoller_AutoDestroy_Tan(this)
        implicit none
        type(FaceRoller_Tan)::this
        call this%destroy()
        return
    end subroutine FaceRoller_AutoDestroy_Tan
    
    ! 获取实际节圆半径
    function FaceRoller_GetRcm_Tan(this, RollerRa, TheoryH, Rollalphan, CorrectAngle) result(val)
        implicit none
        class(FaceRoller_Tan)::this
        real:: RollerRa, TheoryH, Rollalphan, CorrectAngle
        real :: val
        real :: denominator  
        ! 计算分母
        denominator = cos(CorrectAngle + Rollalphan)  
        ! 计算最终公式
        val = RollerRa - TheoryH * cos(Rollalphan) / denominator
    end function FaceRoller_GetRcm_Tan
    
    ! 定义参数方法
    subroutine FaceRoller_Define_Tan(this, InDg, InAlphan, InSg, InHg, InTg, InToothAlphan)
        implicit none
        class(FaceRoller_Tan)::this
        real::InDg,InAlphan,InSg,InHg,InTg 
        real::InToothAlphan!要加工的齿轮压力角,通过这个参数来确定加工刀具和齿轮
        
        call this%init(InDg, InAlphan, InSg, InHg, InTg, InToothAlphan)
    end subroutine FaceRoller_Define_Tan
    
    ! 兼容性函数 - 保持向后兼容
    subroutine DefineFaceRollerPara_Tan(InDg,InAlphan,InSg,InHg,InTg,InToothAlphan,Roller)
        implicit none
        real::InDg,InAlphan,InSg,InHg,InTg 
        real::InToothAlphan!要加工的齿轮压力角,通过这个参数来确定加工刀具和齿轮
        type(FaceRoller_Tan)::Roller
        call Roller%define(InDg, InAlphan, InSg, InHg, InTg, InToothAlphan)
        return
    end subroutine DefineFaceRollerPara_Tan
    
    ! 兼容性函数 - 获取实际节圆半径
    function FGetRcm_Tan(RollerRa, TheoryH, Rollalphan, CorrectAngle) result(val)
        implicit none
        real:: RollerRa, TheoryH, Rollalphan, CorrectAngle
        real :: val
        real :: denominator  
        ! 计算分母
        denominator = cos(CorrectAngle + Rollalphan)  
        ! 计算最终公式
        val = RollerRa - TheoryH * cos(Rollalphan) / denominator
    end function FGetRcm_Tan
    
end module TAN_FaceRoller
