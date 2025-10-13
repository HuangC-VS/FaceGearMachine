module TAN_MachineRoller
    use TAN_BasicCoef, only: PI
    implicit none
    
    type :: MachineRoller_TAN
        real :: sg = 1.3d0                    ! 齿顶厚
        real :: dg = 160d0                    ! 外径
        real :: alphan = 0.349065844d0        ! 压力角(弧度制，20度)
        real :: hgForWormTooth = 1d0          ! 齿形修整时滚轮高度偏移量
        real :: hgForRootClear = 1.2d0        ! 清根修整时滚轮高度偏移量
        real :: tg = 45d0                     ! 滚轮厚度
        real :: ypw = -247.5d0                ! 滚轮基准与砂轮基准W重合
        ! real :: zbd = 1068.443d0              ! 滚轮轴与砂轮轴B重合，对应UZFix (注释掉，使用MachineBase_TAN中的zbd)
        
        ! 计算得到的参数
        real :: da = 0d0                      ! 修整齿时滚轮直径
        real :: ra = 0d0                      ! 修整齿时滚轮半径
        real :: ha = 0d0                      ! 修整齿时齿顶高
        real :: sa = 0d0                      ! 顶高齿厚
        real :: sm = 0d0                      ! 节点齿厚
        real :: dm = 0d0                      ! 节点半径
        real :: rm = 0d0                      ! 节点半径
        
    contains
        procedure :: init => machineRollerInitializeGeometry
        procedure :: FGetRollerObj => FGetRollerObj_TAN
    end type MachineRoller_TAN

contains
    
    ! 初始化几何参数 (移除inZbd参数，因为zbd现在由MachineBase_TAN管理)
    subroutine machineRollerInitializeGeometry(this, inSg, inDg, inAlphan, inHgForWormTooth, inHgForRootClear, inTg, inYpw)
        implicit none
        class(MachineRoller_TAN), intent(inout) :: this
        real, intent(in) :: inSg, inDg, inAlphan
        real, intent(in) :: inHgForWormTooth, inHgForRootClear
        real, intent(in) :: inTg, inYpw
        
        this%sg = inSg
        this%dg = inDg
        this%alphan = inAlphan  ! 输入已为弧度制
        this%hgForWormTooth = inHgForWormTooth
        this%hgForRootClear = inHgForRootClear
        this%tg = inTg
        this%ypw = inYpw
        ! this%zbd = inZbd  ! 注释掉，因为zbd现在由MachineBase_TAN管理
    end subroutine machineRollerInitializeGeometry
    
    ! FGetRollerObj函数 - 对应Mathematica中的FGetRollerObj[InBaseRollerGeometryObj_,InHg_,InHa_]
    subroutine FGetRollerObj_TAN(this, inHg, inHa, outRoller)
        implicit none
        class(MachineRoller_TAN), intent(in) :: this
        real, intent(in) :: inHg, inHa  ! InHg_, InHa_
        type(MachineRoller_TAN), intent(out) :: outRoller
        
        ! 复制基础参数
        outRoller = this
        
        ! 计算实际参数，对应Mathematica中的逻辑:
        ! tmpRollerObj["alphan"]=InBaseRollerGeometryObj["alphan"];
        ! tmpRollerObj["Tg"]=InBaseRollerGeometryObj["Tg"];
        ! tmpRollerObj["Da"]=InBaseRollerGeometryObj["Dg"]-2*InHg;
        ! tmpRollerObj["Ra"]=tmpRollerObj["Da"]/2;
        ! tmpRollerObj["Ha"]=InHa;
        ! tmpRollerObj["Sa"]=InBaseRollerGeometryObj["Sg"]+2*(InHg)*Tan[InBaseRollerGeometryObj["alphan"]];
        ! tmpRollerObj["Sm"]=tmpRollerObj["Sa"]+2*(tmpRollerObj["Ha"])*Tan[InBaseRollerGeometryObj["alphan"]];
        ! tmpRollerObj["Dm"]=tmpRollerObj["Da"]-2*tmpRollerObj["Ha"];
        ! tmpRollerObj["Rm"]=tmpRollerObj["Dm"]/2.0;
        
        outRoller%da = this%dg - 2d0 * inHg
        outRoller%ra = outRoller%da / 2d0
        outRoller%ha = inHa
        outRoller%sa = this%sg + 2d0 * inHg * tan(this%alphan)
        outRoller%sm = outRoller%sa + 2d0 * outRoller%ha * tan(this%alphan)
        outRoller%dm = outRoller%da - 2d0 * outRoller%ha
        outRoller%rm = outRoller%dm / 2d0
        
    end subroutine FGetRollerObj_TAN

end module TAN_MachineRoller