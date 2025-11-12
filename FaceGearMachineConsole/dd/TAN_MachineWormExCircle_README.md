# TAN_MachineWormExCircle 模块说明

## 概述
本模块根据Mathematica文件"数控代码-6-外圆轮廓-整理.txt"中的代码实现了蜗杆外圆修整加工坐标生成功能。

**设计特点**：
- 所有函数均为静态函数（模块级函数）
- 不使用类成员变量
- 所有参数通过函数参数传递
- 内存管理采用allocatable数组

## 模块结构

### 类型定义：MachineWormExCircle_TAN

**空类型** - 仅作为命名空间占位符，不包含任何成员变量或方法。

所有功能通过静态（模块级）函数实现。

## 主要功能函数

### 1. 辅助静态函数

#### WormEXModifyCircleInSw0_TAN
外圆蜗杆点方程坐标
```fortran
function WormEXModifyCircleInSw0_TAN(Theta, Ra, WormXOffset) result(vec)
```
对应Mathematica：`WormEXModifyCircleInSw0[Theta_,Ra_,WormXOffset_]`

#### GetWormEXCirclethetaByHeightRaInSw0_TAN
根据高度坐标求theta
```fortran
function GetWormEXCirclethetaByHeightRaInSw0_TAN(InInvHeight, Ra) result(theta)
```
对应Mathematica：`GetWormEXCirclethetaByHeightRaInSw0[InInvHeight_,Ra_]`

#### GetWormEXCircleCoorByWidthRaInSw0_TAN
根据宽度获取坐标
```fortran
function GetWormEXCircleCoorByWidthRaInSw0_TAN(InInvWidth, Ra, WormXOffset) result(vec)
```
对应Mathematica：`GetWormEXCircleCoorByWidthRaInSw0[InInvWidth_,Ra_,WormXOffset_]`

### 2. 刀路生成静态函数

#### FGenInvXYListByWidthLimAndDelta_TAN
根据齿高坐标通过theta离散值均分求单层的双刀面点位
```fortran
subroutine FGenInvXYListByWidthLimAndDelta_TAN(InWidthLim, InHeightMax, InRa, &
                                                 InWormXOffset, InDeltaTheta, &
                                                 tmpPointTableP, tmpPointTableN)
```
- 使用allocatable数组：`tmpThetaList(:)`
- 对应Mathematica：`FGenInvXYListByWidthLimAndDelta`

#### FGenExCircleModifyCoorInSw0_TAN
外圆柱面坐标点生成
```fortran
subroutine FGenExCircleModifyCoorInSw0_TAN(InRa0, InRa, InDepthIncre, InTwP, InTwN, &
                                            TmpPointCoorList)
```
- 使用allocatable数组：`TmpDepthList(:)`, `TmpPointCoorTable(:)`
- 对应Mathematica：`FGenExCircleModifyCoorInSw0`

#### FGenMachineCoorPointBySw0PointList_TAN
基于Sw0点序列和步进长度生成加工对应点
```fortran
subroutine FGenMachineCoorPointBySw0PointList_TAN(InSw0PointList, InRollerObj, &
                                                    InMachineModifyObj, InBZRatio, &
                                                    InSideNotation, ResultCoorList)
```
- 对应Mathematica：`FGenMachineCoorPointBySw0PointList`

### 3. 主加工坐标生成静态函数

#### FGenExCircleModifyCoor_TAN
生成外圆修整加工坐标的主函数（静态）
```fortran
subroutine FGenExCircleModifyCoor_TAN(InDeltaTheta, InRollerObj, InWormObj, &
                                       InMachineModifyObj, ResultCoorList)
```
- **参数说明**：
  - `InDeltaTheta` - Theta离散步长（作为输入参数，而非类成员）
  - `InRollerObj` - 滚轮对象（`FaceRoller_TAN`）
  - `InWormObj` - **蜗杆对象（`MachineWorm_TAN`）**
  - `InMachineModifyObj` - 机床修整对象（`MachineModify_TAN`）
  - `ResultCoorList` - 输出坐标列表
- 使用allocatable数组：
  - `TmpRaList(:)`
  - `TmpInvXYLineListInSw0P(:)`
  - `TmpInvXYLineListInSw0N(:)`
  - `TmpExCircleMachineCoorTable(:)`
- 对应Mathematica：`FGenExCircleModifyCoor`

## 与Mathematica的对应关系

### 对象映射
- `InMachineModifyObj` → `MachineModify_TAN`
- `InRollerObj` → `FaceRoller_TAN`
- **`InWormObj` → `MachineWorm_TAN`** ?

### 参数映射
蜗杆相关参数从`MachineWorm_TAN`对象中获取：

| Mathematica | Fortran | 说明 |
|------------|---------|------|
| `InWormObj["Tw"]` | `InWormObj%tw` | 蜗杆毛坯厚度 |
| `InWormObj["Dwa0"]` | `InWormObj%dwa0` | 蜗杆初始外径 |
| `InWormObj["Dwa"]` | `InWormObj%dwa` | 蜗杆目标外径 |
| `InWormObj["DeltaDepthForCylinda"]` | `InWormObj%deltaDepthForCylinda` | 外圆修整吃刀量 |
| `InWormObj["OverCutLengthForCylinda"]` | `InWormObj%overCutLengthForCylinda` | 两端超切量 |
| `InWormObj["XOffset"]` | `InWormObj%XOffset` | 蜗杆X方向加工偏置量 ? |

## 使用示例

```fortran
program example_excircle
    use TAN_MachineWormExCircle
    use TAN_MachineModify
    use TAN_FaceRoller
    use TAN_MachineWorm
    use vector_array_module
    implicit none
    
    type(MachineModify_TAN) :: machineModifyObj
    type(FaceRoller_TAN) :: rollerObj
    type(MachineWorm_TAN) :: wormObj
    type(vector_array_real) :: resultCoorList
    real :: deltaTheta
    
    ! 初始化蜗杆对象（包含XOffset参数）
    call wormObj%init(250.16d0, 250d0, 42d0, 41d0, 0.02d0, 2d0, 0d0)
    !                  dwa0      dwa     tw    s    deltaDepth overCut XOffset
    
    ! call machineModifyObj%init(...)
    ! call rollerObj%init(...)
    
    ! 设置离散步长
    deltaTheta = 0.01d0
    
    ! 直接调用静态函数生成外圆修整加工坐标
    ! 无需创建MachineWormExCircle_TAN对象
    call FGenExCircleModifyCoor_TAN( &
        deltaTheta, &          ! InDeltaTheta - 作为参数传入
        rollerObj, &           ! InRollerObj
        wormObj, &             ! InWormObj (MachineWorm_TAN对象)
        machineModifyObj, &    ! InMachineModifyObj
        resultCoorList)        ! ResultCoorList
    
    ! 使用生成的坐标...
    
    ! 清理
    call resultCoorList%destroy()
    
end program example_excircle
```

## 静态函数调用方式

由于所有函数都是静态的，可以直接调用，无需创建对象：

```fortran
! 方式1：直接调用主函数
call FGenExCircleModifyCoor_TAN(deltaTheta, rollerObj, wormObj, machineModifyObj, resultList)

! 方式2：调用辅助函数
vec = WormEXModifyCircleInSw0_TAN(theta, ra, wormXOffset)
theta = GetWormEXCirclethetaByHeightRaInSw0_TAN(height, ra)

! 方式3：调用刀路生成函数
call FGenInvXYListByWidthLimAndDelta_TAN(widthLim, heightMax, ra, xOffset, deltaTheta, tableP, tableN)
```

## 加工坐标生成流程

1. **计算分层数**：根据最大半径和最小半径计算需要的修整层数
   ```fortran
   TmpRaMax = sqrt(Ra^2 + (tw/2)^2)
   TmpRaMin = Ra
   TmpRaModifyLineCount = ceiling((TmpRaMax - TmpRaMin) / deltaDepthForCylinda)
   ```

2. **生成虚拟坐标点**：为每一层生成正反两侧的刀路点
   - 宽度限制：`tw/2 + overCutLengthForCylinda`
   - 高度最大值：`Ra + overCutLengthForCylinda/8`
   - X偏置：`XOffset` (对应Mathematica的`InWormObj["XOffset"]`)

3. **转换为单向列表**：将双向点表转换为往返加工路径

4. **生成外圆柱坐标**：生成圆柱面修整坐标
   - 起始半径：`dwa0/2`
   - 目标半径：`dwa/2`
   - Z坐标范围：`[-tw/2 - overCutLengthForCylinda, tw/2 + overCutLengthForCylinda + Sa]`

5. **生成机床坐标**：将虚拟坐标转换为机床实际坐标

6. **组装完整刀路**：
   - 段1：起刀位置（RetractCoor）
   - 段2：外圆柱面点
   - 段3：正侧面点
   - 段4：正侧到负侧的安全刀路
   - 段5：负侧面点
   - 段6：负侧面加工完成的安全刀路
   - 段7：预留段

## 内存管理

### allocatable数组使用
所有函数内部的临时数组均使用`allocatable`分配：
- `tmpThetaList(:)` - theta离散值列表
- `TmpDepthList(:)` - 深度列表
- `TmpPointCoorTable(:)` - 点坐标表
- `TmpRaList(:)` - 半径列表
- `TmpInvXYLineListInSw0P/N(:)` - 正负侧渐开线点列表
- `TmpExCircleMachineCoorTable(:)` - 机床坐标表

所有allocatable数组在使用后均正确释放。

## 依赖模块
- `TAN_BasicCoef` - 基本系数（PI等）
- `TAN_MachineModify` - 机床修整
- `TAN_FaceRoller` - 滚轮
- **`TAN_MachineWorm`** - 蜗杆（外圆加工用）
- `vector_array_module` - 向量数组
- `TAN_BasicFunction` - 基本函数（BuildArithmeticList_Tan等）

## 设计优势

### 静态函数设计的优点
1. **简洁性**：无需创建和管理对象实例
2. **高效性**：避免对象构造/析构开销
3. **灵活性**：所有参数显式传递，易于追踪和调试
4. **可测试性**：每个函数独立，便于单元测试
5. **无状态**：避免类成员状态管理的复杂性

### DeltaTheta作为参数的优点
1. **灵活性**：每次调用可以使用不同的离散步长
2. **可控性**：调用者完全控制精度
3. **无副作用**：函数执行不依赖任何全局状态

## 注意事项
1. 所有坐标均使用齐次坐标表示（4维向量）
2. 角度使用弧度制
3. B/Z轴比值：`(2π) / (2/3 * Sa)`
4. 所有函数为纯函数或过程，无副作用
5. 内存管理：所有allocatable数组在函数内部自动释放
6. **参数从`MachineWorm_TAN`对象中获取**，不是`FaceWorm_TAN`
7. **`XOffset`成员变量**：使用`InWormObj%XOffset`而非`invExternalOffsetBaseX`
8. 无需创建`MachineWormExCircle_TAN`对象，直接调用静态函数

## 编译状态
? 编译通过
? 无警告
? 已集成到项目构建系统中
? 全静态函数设计
? 内存管理优化完成
? 正确使用MachineWorm_TAN对象
? 使用XOffset成员变量
