# 粗修 NC 代码详细逻辑分析与切不到位问题定位

> **分析日期**：2026-07-14  
> **问题描述**：粗修时，每个 Theta3 对应的 G 代码 Z 坐标应该逐渐增加切到齿根位置，但目前根本切不到位。  
> **分析范围**：`TAN_MachineWormModify.f90` + `TAN_FaceGearMain.f90`  

---

## 目录

1. [完整调用链](#1-完整调用链)
2. [核心函数逐行分析](#2-核心函数逐行分析)
3. [问题根因定位（三个可能原因）](#3-问题根因定位)
4. [参数传递链](#4-参数传递链)
5. [调试方案](#5-调试方案)
6. [关键函数速查表](#6-关键函数速查表)

---

## 1. 完整调用链

```
Source7.f90 (program main)
  │  gear%deltaS = 1.0          ← 粗修径向进给量，来源：Source7 参数配置
  │  gear%Hg      = 1.0          ← 滚轮齿根高
  │  gear%Sg      = 0.8          ← 滚轮齿顶厚
  │  gear%HfX     = 1.0          ← 渐开线齿根高系数
  │  gear%HaX     = 1.25         ← 渐开线齿顶高系数
  │
  └→ GenGearPairMachiningNCCode_TAN                    [TAN_FaceGearMain.f90:239]
       │
       ├→ FaceGearPairMachine_MachineInit_TAN           [同一文件:94]
       │     │
       │     ├→ FaceGearPairMachine_ThoeryInit_TAN      [同一文件:26]
       │     │     └→ 渐开线 + 面齿轮 + 蜗杆参数初始化
       │     │
       │     └→ MachineWormModifyP%init(                [TAN_MachineWormModify.f90:91]
       │           InDeepFeedRought = gear%deltaS,  ← = 1.0
       │           InDeepFeedFine   = gear%deltaS,  ← = 1.0
       │           InSideTolerence  = gear%SideTolerence,
       │           InWormSpeed      = gear%WormModifySpeed)
       │           │
       │           ├→ 设置 this%DepthFeedRough = 1.0    [行157-158]
       │           ├→ 设置滚轮参数（粗/精）
       │           └→ call this%SetBasicParameters()    [行192]
       │                 │
       │                 ├→ this%hMin = -hf1            [行272]
       │                 ├→ this%hMax = ha1             [行273]
       │                 ├→ 计算 HMinCut / HMaxCut
       │                 ├→ 计算理论齿顶/齿根刀触点
       │                 ├→ 计算 ThetaG2MeshRange
       │                 └→ 计算 ThetaG3ModifyRange
       │
       └→ GenWormRoughNCCodeToFile_TAN(3, ...)         [TAN_MachineWormModify.f90:1635]
             │
             ├→ GenRoughModifyNCCoor_TAN(3, ...)        [同一文件:1600]
             │     │
             │     ├→ FGetThetaG3RangeForTwoSide_TAN    → 获取 θ3 范围
             │     ├→ BuildArithmeticList_Tan           → 生成 3 个 θ3 (中=0, 两侧=范围边界)
             │     │
             │     └→ 对每个 θ3 调用：
             │         FGenMachineCoorByThetaG3ForRough_TAN  [同一文件:~1475] ⭐核心
             │           │
             │           ├→ [1] 设定切削深度范围
             │           │     tmpTheoryHMin = hMin - RollerFine%Hg   ← 最深(齿根)
             │           │     tmpTheoryHMax = hMax                    ← 最浅(齿顶) = 第一刀!
             │           │
             │           ├→ [2] ⚠️ 宽度检查
             │           │     if (tmpWidth < RollerActive%Sa)
             │           │        → tmpTheoryHMin 被抬高！（可能切不到齿根）
             │           │
             │           ├→ [3] 计算分层
             │           │     CutRealDepth = tmpTheoryHMax - tmpTheoryHMin
             │           │     tmpHCount = ceiling(CutRealDepth / DepthFeedRough)
             │           │     BuildArithmeticList_Tan(HMax→HMin, tmpHList)
             │           │     → tmpHList(1) = ★第一刀★（齿顶，最浅）
             │           │     → tmpHList(N) = 最后一刀（齿根，最深）
             │           │
             │           └→ [4] 逐层生成机床坐标
             │                 do i = 1, tmpHCount
             │                    FGetMachineCoorByThetaG2RangeAndH_TAN(
             │                        tmpHList(i), ...) → (X,Y,Z,A,B)
             │                 end do
             │
             └→ ExportNCCode6AxisToFile_TAN            → 输出 RC.NC 文件
```

---

## 2. 核心函数逐行分析

### 2.1 `FGenMachineCoorByThetaG3ForRough_TAN` — 粗切第一刀的核心

**位置**：`TAN_MachineWormModify.f90`，约第 1475 行  
**功能**：给定一个 Theta3 角度，生成从齿顶到齿根的所有深度层的五轴机床坐标

```fortran
subroutine FGenMachineCoorByThetaG3ForRough_TAN(
    InThetaG3,                    ! 当前蜗杆转角 θ3
    InMachineObjPositive,         ! P面修整对象
    InMachineObjNegative,         ! N面修整对象
    ResultMachineCoorList)        ! 输出：机床坐标列表 (5轴 × N点)
```

#### 步骤 1：设定切削高度范围（行 ~1495）

```fortran
tmpTheoryHMax = InMachineObjPositive%hMax                    ! = ha1 = HaX*Mn = 6.625
tmpTheoryHMin = InMachineObjPositive%hMin                    ! = -hf1
tmpTheoryHMin = InMachineObjPositive%hMin - InMachineObjPositive%RollerFine%Hg
!                = -hf1 - Hg = -(HfX*Mn) - Hg
!                = -(1.0*5.3) - 1.0 = -6.3
```

> **H 参数含义**：H 是渐开线齿轮齿高方向参数，H=0 在分度圆，正值向齿顶，负值向齿根。  
> **第一刀**：`tmpHList(1) = tmpTheoryHMax`（齿顶，最浅）  
> **最后一刀**：`tmpHList(N) = tmpTheoryHMin`（齿根，最深）

#### 步骤 2：⚠️ 宽度检查（行 ~1508）— 可能导致切不到齿根！

```fortran
! 计算齿根位置(thetaG3, HMin)处 Sw0 系下的切削宽度
call FGetThetaG2RangeTable_TAN(tmpTheoryHMin, InThetaG3, ..., tmpThetaG2TheoryRange)
tmpWidth = WidthInSw0ByThetaGAndHForRough_TAN(
    tmpTheoryHMin, InThetaG3, tmpThetaG2TheoryRange(:,1), ...)

! ⚠️ 关键判断：如果齿根宽度 < 滚轮齿顶厚，则调整 HMin
if (tmpWidth < InMachineObjPositive%RollerActive%Sa) then
    ! 通过迭代求解：在哪个 H 处，宽度恰好等于 Sa？
    tmpTheoryHMin = FGetHightByWidthForRough_Tan(
        InMachineObjPositive%RollerActive%Sa,  ! 目标宽度 = 滚轮齿顶厚
        InThetaG3, tmpThetaG2TheoryRange(:,1), ...)
    ! ⬆ 这意味着 HMin 被抬高了！实际切深减小！
end if
```

**这段代码的设计意图**：确保滚轮在切削时不会"切空"——如果齿根处宽度小于滚轮齿顶厚度，滚轮无法进入该区域。

**可能的问题**：如果 `Sa`（滚轮齿顶厚 = `Sg = 0.8`）太大，或齿根实际宽度太窄，HMin 会被大幅上移，导致根本切不到真正的齿根深度。

**面齿轮齿根宽度分析**：
- 面齿轮内径处（R1=198mm），齿槽宽度最窄
- 滚轮齿顶厚 Sa = Sg = 0.8mm
- 如果齿根处槽宽 < 0.8mm，宽度检查就会拦截

#### 步骤 3：计算分层（行 ~1520）

```fortran
InMachineObjPositive%CutRealDepth = tmpTheoryHMax - tmpTheoryHMin
! CutRealDepth = 6.625 - (-6.3) = 12.925mm (如未被宽度检查修改)

tmpHCount = ceiling(CutRealDepth / DepthFeedRough)
! = ceiling(12.925 / 1.0) = 13 层

call BuildArithmeticList_Tan(tmpTheoryHMax, tmpTheoryHMin, tmpHList)
! tmpHList = [6.625, 5.548, 4.471, ..., -6.3]  (13个值，从大到小)

InMachineObjPositive%DepthFeedRough = abs(tmpHList(2)-tmpHList(1))
! 实际每层进给 = (12.925) / 12 ≈ 1.077mm

! 但如果宽度检查后 CutRealDepth 只有 2mm：
!   tmpHCount = ceiling(2/1.0) = 2 层
!   tmpHList = [6.625, 4.625]
!   → 只切了 2 层，且第二层远未到齿根(-6.3)！
```

#### 步骤 4：逐层生成机床坐标（行 ~1535）

```fortran
! 对每个 H 值生成机床坐标
do i = 1, tmpHCount
    call FGetMachineCoorByThetaG2RangeAndH_TAN(
        tmpHList(i), InThetaG3, tmpRotA, 
        InMachineObjPositive, InMachineObjNegative,
        InMachineObjPositive%ZInterpDist,
        tmpMachineCoorTable(i), i)
    ! tmpMachineCoorTable(i) 包含 (X,Y,Z,RotA,RotB) 坐标序列
end do
```

**`tmpHList(1)` = 第一刀**的机床坐标存储在 `tmpMachineCoorTable(1)` 中。

---

### 2.2 `FGetMachineCoorByThetaG2RangeAndH_TAN` — H→机床坐标转换

**位置**：`TAN_MachineWormModify.f90`，约第 1240 行  
**功能**：给定一个 H 值和 Theta3，生成该深度层上沿 ThetaG2 方向的所有机床坐标点

```fortran
subroutine FGetMachineCoorByThetaG2RangeAndH_TAN(
    InTheoryH,          ! 当前高度 H
    InThetaG3,          ! 蜗杆转角
    InRotA,             ! A 轴转角
    InMachineObjPositive,
    InMachineObjNegative,
    InZElemDist,        ! Z 向元素间距
    ResultMachineCoorList, ! 输出：该层的机床坐标
    InOptHIndex)        ! H 索引（第几层）
```

内部流程：
1. 计算齿顶刀触点（St 系）→ `FGetToothTipInStForSingleSideRough`
2. 计算 ThetaG2 范围 → `FGetThetaG2RangeTable_TAN`
3. 计算 Z 向离散点数 → `FGetDiscretCountAtThetaGAndH_TAN`
4. 对每个 ThetaG2 点，计算机床坐标 → 最终输出 X,Y,Z,A,B

---

### 2.3 `MachineWormModify_SetBasicParameters_TAN` — H范围设定

**位置**：`TAN_MachineWormModify.f90`，第 265 行  
**功能**：设定所有基本加工参数，包括 hMin/hMax

```fortran
subroutine MachineWormModify_SetBasicParameters_TAN(this)
    ! ...
    this%hMin = -this%GearPair%Worm%InvGearPtr%hf1   ! = -(HfX * Mn)
    this%hMax = this%GearPair%Worm%InvGearPtr%ha1     ! = HaX * Mn
    ! hMin = -5.3 (Source7: HfX=1.0, Mn=5.3)
    ! hMax = 6.625 (Source7: HaX=1.25, Mn=5.3)
    ! ...
end subroutine
```

**⚠️ 注意**：`hMin/hMax` 是基于**渐开线齿轮**的齿根高/齿顶高，而不是面齿轮的。面齿轮齿面的高度范围可能超出渐开线齿轮的齿高范围，导致切削深度不足。

---

## 3. 问题根因定位（三个可能原因）

### 原因 A：宽度检查阻止了切深 🔴（最可疑）

**位置**：`FGenMachineCoorByThetaG3ForRough_TAN`，约第 1508 行

```fortran
if (tmpWidth < InMachineObjPositive%RollerActive%Sa) then
    tmpTheoryHMin = FGetHightByWidthForRough_Tan(Sa, ...)
end if
```

| 变量 | 含义 | Source7 值 |
|------|------|------------|
| `tmpWidth` | 齿根处 Sw0 系下的切削宽度 | 运行时计算 |
| `RollerActive%Sa` | 滚轮齿顶厚 | **0.8 mm** (gear%Sg) |
| `tmpTheoryHMin(原始)` | 应该切到的齿根 H | **-6.3** (= -hf1 - Hg) |
| `tmpTheoryHMin(调整后)` | 宽度检查后的实际齿根 H | 通常 > -6.3（更浅） |

**后果**：如果面齿轮齿根宽度 < 0.8mm（内径处很常见），HMin 被抬高 → `CutRealDepth` 减小 → 分层数减少 → 切不到真正的齿根。

**验证方法**：输出实际值，看宽度检查是否触发。

---

### 原因 B：hMin/hMax 基于渐开线齿轮而非面齿轮 🟡

**位置**：`MachineWormModify_SetBasicParameters_TAN`，第 272 行

```fortran
this%hMin = -this%GearPair%Worm%InvGearPtr%hf1   ! 渐开线齿根高
this%hMax = this%GearPair%Worm%InvGearPtr%ha1     ! 渐开线齿顶高
```

**问题**：面齿轮齿面的实际高度范围取决于面齿轮的 RMin/RMax 和几何参数，可能比渐开线齿轮的 hf1~ha1 范围更大。用渐开线的范围来限制切削深度，自然可能切不到位。

**对于 Source7 的配置**：
- `hf1 = HfX * Mn = 1.0 * 5.3 = 5.3`
- `ha1 = HaX * Mn = 1.25 * 5.3 = 6.625`
- 加上 Hg 偏移：HMin = -5.3 - 1.0 = -6.3

但面齿轮的实际工作齿面从 RMin=198 到 RMax=240，对应的高度范围可能超过 ±6.3mm。

---

### 原因 C：DepthFeedRough 过大导致分层不足 🟢（可能性较低）

**位置**：`FGenMachineCoorByThetaG3ForRough_TAN`，第 1522 行

```fortran
tmpHCount = ceiling(CutRealDepth / DepthFeedRough)
! DepthFeedRough = gear%deltaS = 1.0
```

如果 `CutRealDepth = 12.925`（正常情况），`tmpHCount = 13` 层，每层 ~1mm，这是合理的。

但如果原因 A 发生后 `CutRealDepth` 只有 2mm，那么 `tmpHCount = 2`，只切 2 层。第一层在齿顶，第二层只到 H ≈ 4.6，远不到齿根 H = -6.3。

**所以原因 C 本质上是原因 A 的后果。**

---

## 4. 参数传递链

```
Source7.f90 参数配置
  │
  ├── gear%deltaS = 1.0           ──→ DepthFeedRough (粗修每层进给量)
  ├── gear%Hg = 1.0               ──→ RollerFine%Hg (滚轮齿根高，影响 HMin)
  ├── gear%Sg = 0.8               ──→ RollerActive%Sa (滚轮齿顶厚，宽度检查阈值)
  ├── gear%HfX = 1.0              ──→ hf1 = 5.3 → hMin = -5.3
  └── gear%HaX = 1.25             ──→ ha1 = 6.625 → hMax = 6.625

传递路径：
  Source7 → FaceGearPairMachine_MachineInit_TAN
         → MachineWormModify_Init_TAN(InDeepFeedRought=deltaS=1.0)
             → this%DepthFeedRough = 1.0
             → this%SetBasicParameters()
                 → this%hMin = -5.3, this%hMax = 6.625
             
  Source7 → GenWormRoughNCCodeToFile_TAN(3, ...)
         → GenRoughModifyNCCoor_TAN(3, ...)
             → FGenMachineCoorByThetaG3ForRough_TAN
                 → tmpTheoryHMin = -5.3 - 1.0 = -6.3
                 → tmpTheoryHMax = 6.625
                 → ⚠️ if (tmpWidth < 0.8) → tmpTheoryHMin 被抬高
                 → CutRealDepth = HMax - HMin(调整后)
                 → tmpHCount = ceiling(CutRealDepth / 1.0)
                 → tmpHList = [6.625, ..., HMin(调整后)]
                 → ★ 第一刀 = tmpHList(1) = 6.625 (齿顶)
```

---

## 5. 调试方案

### 5.1 插入调试输出

在 `FGenMachineCoorByThetaG3ForRough_TAN` 中（约第 1508 行前），加入以下调试代码：

```fortran
! ↓↓↓ 调试输出 — 插入在宽度检查之前 ↓↓↓
write(6,*) "========================================"
write(6,*) "[DEBUG] ThetaG3 = ", InThetaG3
write(6,*) "[DEBUG] tmpTheoryHMax (齿顶/第一刀H) = ", tmpTheoryHMax
write(6,*) "[DEBUG] tmpTheoryHMin_before_check (原始齿根H) = ", tmpTheoryHMin
write(6,*) "[DEBUG] RollerActive%Sa (滚轮齿顶厚) = ", InMachineObjPositive%RollerActive%Sa
write(6,*) "[DEBUG] tmpWidth (齿根切削宽度) = ", tmpWidth
write(6,*) "[DEBUG] hMin = ", InMachineObjPositive%hMin
write(6,*) "[DEBUG] hMax = ", InMachineObjPositive%hMax
write(6,*) "[DEBUG] RollerFine%Hg = ", InMachineObjPositive%RollerFine%Hg
write(6,*) "[DEBUG] DepthFeedRough = ", InMachineObjPositive%DepthFeedRough

! Width check
if (tmpWidth < InMachineObjPositive%RollerActive%Sa) then
    write(6,*) "[DEBUG] ⚠️ 宽度检查触发！tmpWidth(", tmpWidth, ") < Sa(", &
        InMachineObjPositive%RollerActive%Sa, ")"
    tmpTheoryHMin = FGetHightByWidthForRough_Tan(...)
    write(6,*) "[DEBUG] tmpTheoryHMin_after_check (调整后齿根H) = ", tmpTheoryHMin
else
    write(6,*) "[DEBUG] ✅ 宽度检查通过"
end if

write(6,*) "[DEBUG] CutRealDepth = ", InMachineObjPositive%CutRealDepth
write(6,*) "[DEBUG] tmpHCount (分层数) = ", tmpHCount
write(6,*) "[DEBUG] 第一刀 H = ", tmpHList(1)
write(6,*) "[DEBUG] 最后一刀 H = ", tmpHList(tmpHCount)
write(6,*) "[DEBUG] 实际每层进给 = ", abs(tmpHList(2)-tmpHList(1))
write(6,*) "========================================"
! ↑↑↑ 调试输出结束 ↑↑↑
```

### 5.2 预期输出解读

| 输出 | 正常范围 | 异常情况 | 
|------|---------|---------|
| `tmpTheoryHMin_before` | 约 -5.3 ~ -6.3 | — |
| `tmpWidth` | 应 > 0 | 如果 < 0.8 → 触发宽度检查 |
| `tmpTheoryHMin_after` | 应 = before | 如果 ≠ before → HMin 被修改 |
| `CutRealDepth` | 应 ≈ 12 | 如果 < 5 → 切深不足 |
| `tmpHCount` | 应 ≈ 12 | 如果 = 1 或 2 → 严重不足 |
| `最后一刀 H` | 应 ≈ tmpTheoryHMin_before | 如果 >> before → 切不到齿根 |

### 5.3 快速验证方案

如果宽度检查是问题，**临时注释掉**宽度检查块来验证：

```fortran
! 临时注释以验证
! if (tmpWidth < InMachineObjPositive%RollerActive%Sa) then
!     tmpTheoryHMin = FGetHightByWidthForRough_Tan(...)
! end if
```

然后运行 Source7，检查生成的 `RC.NC` 文件中的 Z 坐标是否覆盖了完整的深度范围。

---

## 6. 关键函数速查表

| # | 功能 | 文件 | 行号 | 函数名 |
|---|------|------|------|--------|
| 1 | 粗修 NC 入口 | `TAN_MachineWormModify.f90` | **1635** | `GenWormRoughNCCodeToFile_TAN` |
| 2 | 粗修坐标生成 | 同上 | **1600** | `GenRoughModifyNCCoor_TAN` |
| 3 | ⭐ **单 θ3 分层切削（第一刀）** | 同上 | **~1475** | `FGenMachineCoorByThetaG3ForRough_TAN` |
| 4 | ⚠️ **宽度检查** | 同上 | **~1508** | (在 #3 内部，if 块) |
| 5 | H→机床坐标 | 同上 | **~1240** | `FGetMachineCoorByThetaG2RangeAndH_TAN` |
| 6 | 切削宽度计算 | 同上 | **~1360** | `WidthInSw0ByThetaGAndHForRough_TAN` |
| 7 | 由宽度反求 H | 同上 | **~1430** | `FGetHightByWidthForRough_Tan` |
| 8 | 深度参数设定 | 同上 | **265** | `MachineWormModify_SetBasicParameters_TAN` |
| 9 | 初始化（接收 deltaS） | 同上 | **91** | `MachineWormModify_Init_TAN` |
| 10 | 调用初始化链 | `TAN_FaceGearMain.f90` | **94** | `FaceGearPairMachine_MachineInit_TAN` |
| 11 | 粗修调用入口 | 同上 | **252** | (在 `GenGearPairMachiningNCCode_TAN` 内) |
| 12 | 参数定义 | `Source7.f90` | **~130** | `gear%deltaS = 1.0` 等 |

---

## 7. 总结

```
┌──────────────────────────────────────────────────────────────┐
│                    粗修切不到位 — 诊断流程                      │
├──────────────────────────────────────────────────────────────┤
│                                                               │
│  1. 先查宽度检查是否拦截                                        │
│     → 在 FGenMachineCoorByThetaG3ForRough_TAN:1508 加输出      │
│     → 看 tmpWidth vs RollerActive%Sa (0.8)                    │
│     → 看 tmpTheoryHMin 是否被修改                               │
│                                                               │
│  2. 如果宽度检查是问题                                          │
│     → 减小 gear%Sg（滚轮齿顶厚）或接受当前切深                    │
│     → 或者临时注释宽度检查验证                                   │
│                                                               │
│  3. 如果 hMin/hMax 范围不够                                     │
│     → 检查面齿轮实际齿高范围是否超出渐开线 hf1~ha1                │
│     → 考虑用 RMin/RMax 反算需要的 H 范围                         │
│                                                               │
│  4. 第一刀 Z 坐标：tmpMachineCoorTable(1) 中第3个元素             │
│     最后一刀 Z：tmpMachineCoorTable(tmpHCount) 中第3个元素        │
│                                                               │
└──────────────────────────────────────────────────────────────┘
```

---

> **下一步建议**：在 `FGenMachineCoorByThetaG3ForRough_TAN` 中插入 [5.1 节](#51-插入调试输出) 的调试代码，运行一次即可输出所有关键参数，精确定位问题原因。需要我直接插入调试代码吗？
