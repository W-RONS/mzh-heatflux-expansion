# MZH 热流等效膨胀—自洽电极模型

**最新版本 [MZH-PC v2.1.0 · P0-B40](versions/v2.1-p0-b40/README.md)**。零孔隙、40 vol% 粘结剂，提供 8 张 TBBA / PIB 电极卡的源程序、各自独立的单圈结果、规整后的英文应力总览和重绘脚本。新版代码以 [MIT](LICENSE) 发布。历史数据的公开范围见[数据说明](DATA_RIGHTS.md)。

## 历史基线 Ver1.0


当前模型对应“等效热流-自洽模型Ver1.0”：用等效热流产生自由膨胀时程，对比PIB与TBBA均匀复合电极在10 MPa有限刚度预压夹具中的响应。仓库提供从零建模代码、当前材料卡、原始试验数据及材料识别/均匀化核心，不依赖原作者深层目录或旧MPH模板。

当前采用实验拟合与SC近似得到的研究模型。纯PIB平均曲线拟合NRMSE约2.983%；TBBA循环训练/留出NRMSE约4.31%/3.85%（统一180 kPa归一）。PIB宏观简化函数在选定范围内对SC路径的训练/留出最大误差约2.775%/2.217%，加密路径约2.837%。代码暂以0.05作变形检查：PIB用于当前简化函数的拟合范围，TBBA为暂定监测值；超出该值本身不表示模型错误或材料失效，原首圈对应状态的误差尚未单独量化。 具体口径及范围见[拟合误差与暂定检查阈值](docs/fit_accuracy_and_checks.md)。钢柱界面开口及热驱动网格/步长仍需独立核对，现有材料拟合误差不是宏观结果总误差。执行状态见[validation/reproduction_status.json](validation/reproduction_status.json)。

## 内容导航

|用途|入口|
|---|---|
|环境、命令、重建顺序与验证边界|[docs/reproduction.md](docs/reproduction.md)|
|当前材料卡、配方、参数、模型区别与调用|[materials/README.md](materials/README.md)、[materials/INDEX.json](materials/INDEX.json)|
|原始数据、单位、训练/留出划分|[data/README.md](data/README.md)、[data/raw_manifest.json](data/raw_manifest.json)|
|五层宏观建模、预压、周期、导出|[src/matlab/repro_entry.m](src/matlab/repro_entry.m)|
|TBBA 98状态增量SC原生材料|[src/native/tbba_sc_thermal.c](src/native/tbba_sc_thermal.c)|
|PIB平均、TBBA联合拟合及SC缩减|[src/python](src/python)|
|几何、边界、热流、网格与求解器|[config/model.json](config/model.json)|
|已有首圈的参考曲线、场与图|[reference](reference)|

未上传完整已求解MPH、历史候选/失败模型、重复快照、缓存和登录凭据。商业软件、第三方安装文件和许可证不在仓库中。历史全量材料备份保留在本地独立归档。

## 模型定义

二维轴对称，直径10 mm。自下向上：钢柱2 mm／参考下电极0.3 mm／SSE 2 mm／复合电极0.3 mm／钢柱2 mm。钢E=206 GPa、nu=0.30；参考下电极和独立SSE层各E=20 GPa、nu=0.30；复合电极调用PIB或TBBA自洽材料。

- 各材料独立建立充分松弛10 MPa预压和w_pre。上端载荷p=10 MPa+1e12 Pa/m*(平均顶端w-w_pre)，外壁单侧径向刚度2e11 Pa/m。
- 电极—SSE完全结合；钢柱—电极为材料参考配对、无摩擦、仅承压轴向罚函数，刚度1e15 Pa/m，允许张开。不是已验证的有限滑移最近点接触。
- 只有复合电极传热、主动膨胀；下表面q=q0 sin(2 pi t/3600 s)，q0=353.7059447460942 W/m²，其他边界绝热。
- alpha_eff=1e-4 K^-1，rho=1478.295839811 kg/m³，Cp=1000 J/(kg K)，k=1 W/(m K)。温度是虚拟驱动，不是实际电池高温预测。
- 30%是自由体积增长目标，对应等向自由线伸长9.1393%。没有对位移/应力/温度硬裁剪；原实际自由增长峰值约30.895%/31.026%。自由膨胀不等于机械材料适用范围。
- 径向64格，轴向12/8/32/8/12格，共4608单元；主体保存间隔30 s，最大BDF步10 s，rtol=1e-6。

电极厚度采用上下表面在相同参考投影面积上的平均位移差，相对各自预压归零。应力先逐分量扣除各自预压Cauchy张量，再求von Mises；不能直接相减von Mises标量。局部峰值不等于平均电池压力。

原首圈1800 s采样峰值参考：TBBA/PIB电极厚度增量36.7918/36.4716 um，夹具压力增量54.3580/65.0404 MPa，电池三层增量von Mises峰值1506.7048/1896.2001 MPa。钢柱接触开口对夹具位移有明显贡献；详见[限制说明](docs/scope_and_limits.md)。

![峰值应力参考](reference/TBBA_PIB_cycle1_peak_cutaway_reference_palette.png)

## 运行

配置解释器变量`PY`和本机`config/local.json`，见[安装与调用说明](docs/reproduction.md)。

```sh
"$PY" tools/reproduce.py check
"$PY" tools/reproduce.py data --execute
"$PY" tools/reproduce.py fit-pib --execute
"$PY" tools/reproduce.py check-tbba-fit --execute
"$PY" tools/reproduce.py build-library --execute
"$PY" tools/reproduce.py native-check --execute
"$PY" tools/reproduce.py smoke --execute
"$PY" tools/reproduce.py preload --execute
```

求完整一圈需要另行显式执行，可能产生大体积MPH：

```sh
"$PY" tools/reproduce.py cycle --execute
"$PY" tools/reproduce.py figures --execute
```

只从仓库既有CSV重画参考图，不启动求解：

```sh
"$PY" tools/reproduce.py figures --reference-figures --execute
```

本次PIB从零建模/10 MPa预压与材料回放已通过；新临时服务的TBBA原生加载仍受安全设置阻碍，详见环境说明。完整热周期未在精简入口下重跑。

默认check不启动求解。其他阶段须--execute，不自动运行依赖阶段；所有输出进入work/或显式新输出目录。正式材料卡不自动覆盖。尚无已经验证的100圈续算入口，不能逐圈清零TBBA状态后称为连续循环。

原环境：macOS arm64、MATLAB R2025b Update 7（25.2.0.3360999）、COMSOL 6.4.0.293、LiveLink for MATLAB及结构/传热相关接口。平台或版本变化需重新构建和核验。C动态库目前仅支持已核验的macOS arm64构建方式。
