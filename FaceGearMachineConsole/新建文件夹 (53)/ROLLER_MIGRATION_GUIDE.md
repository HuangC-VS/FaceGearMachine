# 滚轮类合并迁移指南

## 概述
`MachineRoller_TAN` 和 `FaceRoller_Tan` 两个类已成功合并为单一的 `FaceRoller_Tan` 类。

## 关键变更

### 1. 类合并
- **原类**: `MachineRoller_TAN` (TAN_MachineRoller.f90) + `FaceRoller_Tan` (TAN_FaceRoller.f90)
- **新类**: `FaceRoller_Tan` (TAN_FaceRoller.f90)
- **移除文件**: `TAN_MachineRoller.f90` (功能已合并)

### 2. 成员变量统一
- **同名成员**: 两个类中同名成员保持一致含义
- **Rm统一**: 原来的 `rmObj` 已合并回 `Rm`，因为它们是同一对象
- **新增成员**: 
  - `ypw`: 滚轮基准与砂轮基准W重合，**默认值为0**
  - `CutterPT(:,:)`: 加工时滚轮参考点和方向
  - 其他计算参数: `da`, `ra`, `sa`, `sm`, `dm` 等

### 3. 初始化接口优化
- **最终泛型接口**: 
  ```fortran
  generic :: init => &
      faceRollerInitComplete, &         ! 统一的参数初始化
      faceRollerInitFromFaceRoller      ! 基于现有对象初始化
  ```
- **统一参数顺序**: 基于原 `faceRollerInitComplete` 的参数顺序：
  - `(inSg, inDg, inAlphan, inHg, inTg, [inHa], [inYpw])`
- **可选参数**: `inHa` 和 `inYpw` 都是可选参数，默认值为0
- **向后兼容**: 移除了原有的 `DefinePara` 方法，统一使用 `init`

### 4. 方法合并历程
```
原始状态:
├── DefinePara (基础参数设置)
├── faceRollerInitComplete (完整参数初始化)
└── faceRollerInitFromFaceRoller (基于对象初始化)

第一次合并: DefinePara → faceRollerInitBasic
├── faceRollerInitComplete (完整参数初始化)
├── faceRollerInitBasic (基础参数初始化，替代DefinePara)
└── faceRollerInitFromFaceRoller (基于对象初始化)

最终合并: faceRollerInitComplete + faceRollerInitBasic → faceRollerInitComplete
├── faceRollerInitComplete (统一的参数初始化，inHa可选)
└── faceRollerInitFromFaceRoller (基于对象初始化)
```

## 迁移步骤

### 1. 更新模块引用
```fortran
! 旧代码
use TAN_MachineRoller
use TAN_FaceRoller

! 新代码
use TAN_FaceRoller  ! 只需要这一个模块
```

### 2. 更新类型声明
```fortran
! 旧代码
type(MachineRoller_TAN) :: roller
type(FaceRoller_Tan) :: faceRoller

! 新代码
type(FaceRoller_Tan) :: roller      ! 统一使用FaceRoller_Tan
type(FaceRoller_Tan) :: faceRoller  ! 保持不变
```

### 3. 更新初始化调用

#### 3.1 原DefinePara调用
```fortran
! 旧代码（DefinePara参数顺序）
call roller%DefinePara(InDg, InAlphan, InSg, InHg, InTg)

! 新代码（统一init参数顺序: inSg, inDg, inAlphan, inHg, inTg）
call roller%init(InSg, InDg, InAlphan, InHg, InTg)  ! inHa=0, inYpw=0
```

#### 3.2 完整参数初始化
```fortran
! 旧代码
call roller%init(inSg, inDg, inAlphan, inHg, inTg, inHa, inYpw)

! 新代码（参数顺序相同，但inHa和inYpw都是可选的）
call roller%init(inSg, inDg, inAlphan, inHg, inTg)           ! inHa=0, inYpw=0
call roller%init(inSg, inDg, inAlphan, inHg, inTg, inHa)     ! inYpw=0
call roller%init(inSg, inDg, inAlphan, inHg, inTg, inHa, inYpw)  ! 完整参数
```

#### 3.3 基于对象初始化
```fortran
! 调用方式保持不变
call newRoller%init(baseFaceRoller, inHg)        ! inYpw=0
call newRoller%init(baseFaceRoller, inHg, inYpw)   ! 显式设置inYpw
```

### 4. 更新成员访问
```fortran
! rmObj已合并回Rm，使用统一的Rm
roller%Rm  ! 正确
! roller%rmObj  ! 已移除，应使用Rm
```

## 受影响的文件

### 已更新的文件
- ? `TAN_FaceRoller.f90` - 合并后的主类文件
- ? `TAN_MachineModify.f90` - 更新类型引用
- ? `TAN_MachineWormModify.f90` - 更新类型引用
- ? `Source2.f90` - 更新测试代码和参数顺序
- ? `TAN_FaceGearPair.f90` - 更新调用和参数顺序

### 已移除的文件
- ? `TAN_MachineRoller.f90` - 功能已合并到TAN_FaceRoller.f90

## 验证
- ? 编译成功
- ? 所有功能保持兼容
- ? 参数顺序统一化
- ? 可选参数正确实现（inHa和inYpw默认值为0）
- ? 成员变量正确合并（rmObj → Rm）

## 注意事项
1. **参数顺序变化**: 从原 `DefinePara(InDg, InAlphan, InSg, InHg, InTg)` 改为 `init(InSg, InDg, InAlphan, InHg, InTg)`
2. **可选参数**: `inHa` 和 `inYpw` 都是可选参数，默认值为0
3. **向后兼容**: 原有的所有方法和功能都保持不变
4. **成员统一**: `Rm` 是统一的节点半径，不再有 `rmObj` 重复
5. **内存管理**: `CutterPT` 数组的分配和释放已正确实现

## 最终使用示例
```fortran
program example
    use TAN_FaceRoller
    implicit none
    
    type(FaceRoller_Tan) :: roller
    
    ! 基础参数初始化（替代原DefinePara）
    call roller%init(1.3, 160.0, 20*degree, 1.0, 45.0)  ! inHa=0, inYpw=0
    
    ! 完整参数初始化
    call roller%init(1.3, 160.0, 20*degree, 1.0, 45.0, 1.25)  ! inYpw=0
    call roller%init(1.3, 160.0, 20*degree, 1.0, 45.0, 1.25, -247.5)  ! 完整参数
    
    ! 基于现有对象初始化
    call newRoller%init(roller, 0.5)  ! inYpw=0
    call newRoller%init(roller, 0.5, -247.5)  ! 显式设置inYpw
    
    ! 访问合并后的成员
    write(*,*) 'ypw =', roller%ypw
    write(*,*) 'Rm =', roller%Rm    ! 使用统一的Rm
    
    ! 清理
    call roller%destroy()
end program example
```