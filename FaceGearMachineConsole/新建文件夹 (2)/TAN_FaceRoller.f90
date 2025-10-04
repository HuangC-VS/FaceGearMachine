    module TAN_FaceRoller
    implicit none
    
    ! Face roller type definition
    type :: FaceRoller_Tan
        real :: Dg = 0d0        ! Roller diameter
        real :: alphan = 0d0    ! Normal pressure angle
        real :: CorrectAngle = 0d0  ! Correction angle
        real :: Sg = 0d0        ! Roller parameter Sg
        real :: Hg = 0d0        ! Roller parameter Hg
        real :: Tg = 0d0        ! Roller parameter Tg
        real :: Rm = 75d0       ! Theoretical pitch radius
        real :: Rca             ! Machining pitch radius outer
        real :: Rcm = 0d0       ! Machining pitch radius middle
    end type FaceRoller_Tan
    
    contains
    
    ! Initialize face roller parameters
    subroutine DefineFaceRollerPara_Tan(InDg, InAlphan, InSg, InHg, InTg, InGearAlphan, Roller)
        implicit none
        real, intent(in) :: InDg, InAlphan, InSg, InHg, InTg
        real, intent(in) :: InGearAlphan  ! Tooth profile pressure angle (positive/negative determines machining side and inclination)
        type(FaceRoller_Tan), intent(inout) :: Roller
        
        Roller%Dg = InDg    
        Roller%alphan = InAlphan
        Roller%Sg = InSg
        Roller%Hg = InHg
        Roller%Tg = InTg
        Roller%CorrectAngle = SIGN(abs(InGearAlphan) - abs(Roller%alphan), InGearAlphan)
        Roller%Rca = Roller%Dg/2 - Roller%Hg
        ! Note: Rcm calculation requires additional parameters and should be called separately
        return
    end subroutine DefineFaceRollerPara_Tan
    
    ! Calculate actual pitch circle radius after tool inclination
    function FGetRcm_Tan(RollerRa, TheoryH, Rollalphan, CorrectAngle) result(val)
        implicit none
        real, intent(in) :: RollerRa, TheoryH, Rollalphan, CorrectAngle
        real :: val
        real :: denominator  
        
        ! Calculate denominator
        denominator = cos(CorrectAngle + Rollalphan)  
        
        ! Calculate expression
        val = RollerRa - TheoryH * cos(Rollalphan) / denominator
    end function FGetRcm_Tan
    
    ! Complete face roller parameter definition with theory height
    subroutine CompleteFaceRollerPara_Tan(Roller, TheoryH)
        implicit none
        type(FaceRoller_Tan), intent(inout) :: Roller
        real, intent(in) :: TheoryH
        
        Roller%Rcm = FGetRcm_Tan(Roller%Rca, TheoryH, Roller%alphan, Roller%CorrectAngle)
    end subroutine CompleteFaceRollerPara_Tan
    
    end module TAN_FaceRoller