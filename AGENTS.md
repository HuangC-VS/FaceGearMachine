# 项目指南

## 构建
```bash
# Debug x64（推荐）：ifx + MKL + RealKIND=8 双精度
msbuild FaceGearMachine.sln /p:Configuration="Debug|x64" /m
```
- 输出：`FaceGearMachineConsole/x64/Debug/FaceGearMachineConsole.exe`
- 需要 Intel Fortran 编译器（ifx/ifort）+ Intel MKL
- 外部依赖位于 `../../../MyNumeric/` 和 `../../../CAD/CubicSurf/` —— 必须存在。

## 架构
完整技术文档见 [说明文档.md](FaceGearMachineConsole/说明文档.md)。

**当前主入口**：`Source7.f90` —— Source1-6 为历史版本（已从构建中排除）。

**模块分层**（自上而下）：
- 门面集成层：`TAN_FaceGearMain`
- 齿轮副组装层：`TAN_FaceGearPair`
- 理论计算层：`TAN_FaceGear`、`TAN_InvGear`、`TAN_FaceWorm`、`TAN_FaceRoller`
- 加工控制层：`TAN_MachineWormModify`、`TAN_MachineFaceGrind`、`TAN_MachineWormExCircle`
- 分析评估层：`TAN_FaceGearTCA` → `TAN_TCAAlgorithmNew` → `TAN_TCAAlgorithm`

## 编码规范
- **所有模块**：必须使用 `implicit none`，每个参数必须声明 `intent(in/out/inout)`
- **命名规则**：模块名 `TAN_XxxXxx`，派生类型 `Xxx_Tan`（理论层）/ `Xxx_TAN`（加工层），类型绑定过程 `ModuleName_Verb_Tan`
- **错误处理**：使用整数返回码（`OutErrorCode`），不使用异常
- **精度**：`.vfproj` 中强制 `RealKIND=8` —— 禁止使用 `real*4`
- **单位**：长度 mm，角度 degree（乘以 `degree` 常量转换为弧度）
- **坐标系**：S1（小齿轮）、S2（面齿轮）、S0（固定参考系）、Sw0（蜗杆砂轮）、St（刀具）

## 易错陷阱
- **编码问题**：源文件使用 GBK 编码（中文 Windows）。非 GBK 编辑器显示乱码是正常现象，并非文件损坏。
- **轴交角**：当前仅支持 90° 轴交角。非正交情况尚未实现（见 备忘.txt）。
- **备份目录**：55 个 `新建文件夹 (N)` 目录为版本快照 —— 切勿修改，仅使用 `FaceGearMachineConsole/` 主目录中的文件。
- **"剩余代码"文件**：滚轮啮合求解的 Mathematica→Fortran 转换片段，尚未整合到主力模块中。

## 已知问题
- [齿形角突变分析报告.md](FaceGearMachineConsole/齿形角突变分析报告.md) —— `TAN_MachineWormModify.f90` 中当滚轮齿形角跨越齿轮压力角时存在分支不连续
- [粗修NC代码分析文档.md](FaceGearMachineConsole/粗修NC代码分析文档.md) —— 粗加工切不到位：宽度检查阻止了切深
