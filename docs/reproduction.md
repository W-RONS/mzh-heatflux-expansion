# 环境、调用顺序与复现范围

## 软件配置

精确版本见[software_reference.json](../config/software_reference.json)，Python固定依赖见[requirements.txt](../requirements.txt)。原平台macOS arm64，MATLAB R2025b Update 7、COMSOL 6.4.0.293；需要LiveLink for MATLAB和模型所用的结构/传热接口许可。软件安装、许可证和商业SDK不随仓库分发。

复制config/environment.example.json为config/local.json，设置MATLAB可执行文件、COMSOL根目录、编译器和自己的COMSOL偏好目录。不要写密码。local.json被Git忽略。原作者用Agent Python 3.12；其他人用自己的解释器设置PY变量，例如`export PY=/path/to/python`，再用该解释器的`-m pip install -r requirements.txt`安装依赖。

runtime_root应在指定的计算存储设备上，macOS会话tmp路径需短于75字节；仓库路径长时，配置独立短路径。MATLAB/Java临时、COMSOL恢复/配置/工作区、Python/Numba/绘图缓存均显式进入独立会话。原作者机器必须继续使用外置MZH存储；其他复现者无需创建原作者目录。

本机仅验证macOS arm64构建方式；Windows/Linux需实现并验证对应库与COMSOL ABI，不自动承诺跨平台兼容。

## 外部材料库权限：当前环境限制

TBBA需要COMSOL允许外部材料库。原冻结版本曾完成原生接口核验，但本次精简包的新临时服务仍报告未放行外部库，不能称新的COMSOL小试通过。状态见validation/reproduction_status.json；失败不改变正式材料参数。

启动器只为本项目创建独立prefs文件，不改全局或安装策略；本机全局偏好散列已核对不变。若安装存在永久限制，应遵循安装方规则，不能通过此包修改该策略。

可选配置`server_port`连接用户已经启动、并且已明确允许本项目库的COMSOL服务。该路径不修改服务偏好，不终止既有服务，只断开自己的连接；当前仓库尚未验证此可选连接路径。未放行时明确停止。PIB步骤可用`--material PIB`独立运行，不依赖TBBA库。

[COMSOL官方安全设置](https://doc.comsol.com/6.4/doc/com.comsol.help.comsol/comsol_ref_running.38.10.html)、[外部材料库编译](https://doc.comsol.com/6.4/doc/com.comsol.help.comsol/comsol_ref_materials.25.67.html)、[M文件与LiveLink](https://www.comsol.com/support/learning-center/article/supported-file-formats-76161)。

## 不求解检查与输出目录

`"$PY" tools/reproduce.py check`只检查Python语法、材料JSON、原始文件数、执行代码的旧本机绝对路径，不启动服务或拟合。完整文件散列检查入口是`"$PY" tools/verify_package.py`。

每步用`--run-dir work/<名称>`选择独立输出目录，默认work/reproduction。生成卡放在本run的inputs/data；仓库materials不覆盖。新假设应使用新run，以免混用旧状态/结果。启动器不会自动补跑依赖。

## 原始数据与纯粘结剂

```sh
"$PY" tools/reproduce.py data --execute
"$PY" tools/reproduce.py fit-pib --execute
"$PY" tools/reproduce.py check-tbba-fit --execute
```

- data：GB18030解析、0.01 s连续性和100圈核查、各单次试样独立尺寸换算；不裁剪负载荷、不逐圈归零。
- fit-pib：100圈等权平均加载/卸载中线拟合Ogden，输出本run候选，并更新该run的PIB相G/指数用于SC；不覆盖正式卡。
- check-tbba-fit：保存参数连续重放100圈，核对留出误差；不运行优化，不是新的COMSOL结果。
- fit-tbba：可选的完整联合重新识别，运行冻结目标与固定多起点；循环非5倍数训练、5倍数留出，单次A/B峰前训练、C留出。数值库变化可能得到相近局部最优，新候选不能继承旧卡的原生/物理验证状态。

## 自洽模型与电极卡

- sc-tbba：MATLAB→COMSOL重求原频率组的球形SC复谱；reduce-tbba：缩减未屈服Prony参照与相局部化核，输出本run增量参数。未屈服线性卡不替代完整塑性和相历史。
- sc-pib：COMSOL小应变SC后，生成有限F多轴路径及附加留出路径，可能有较多增量求解；不会运行电池热周期。
- fit-pib-electrode：对本run已有SC路径做当前限定域minimax能量缩减；缺少路径时使用reference/sc_paths/PIB的冻结合成路径，不伪装新SC计算。完整能量/梯度/6系数可复查。正式宏观仍调用冻结PIB_electrode_macro_card，新的拟合需核验后显式提升为新卡。

改变材料需重新编译、建立预压和背景，不能混用旧w_pre或张量。

## TBBA库构建与实现核对

```sh
"$PY" tools/reproduce.py build-library --execute
"$PY" tools/reproduce.py native-check --execute
"$PY" tools/reproduce.py smoke --execute
```

build-library从本run参数生成header，编译C库。二进制散列会受构建路径影响，源码/参数/响应比对更重要。

native-check直接调用重编译C回调，与已保存COMSOL GlobalEquations的小轴向/2%轴向参考逐步核对，再做自由热分解单元检查。**它不等于在新COMSOL服务中完成原生外部材料加载。**

smoke才是在新COMSOL中求解小立方体的30%自由体积增长；检验应力近零、机械应变近零和J≈1.30。当前此步骤受上述权限限制，不应标为通过；即使通过也不能证明受约束30%工况材料适用。

## 宏观重建

```sh
"$PY" tools/reproduce.py build --execute
"$PY" tools/reproduce.py preload --execute
"$PY" tools/reproduce.py cycle --execute
"$PY" tools/reproduce.py figures --execute
```

- build：从零建立五层几何、两材料与4608单元网格，保存无解MPH，不读取旧模板。最终参考面积接触修正已加入。
- preload：1/5/10 MPa递增，锁定w_pre，保存独立STATE0和背景张量；TBBA充分松弛且内部时间为0。PIB可加`--material PIB`单独执行。
- cycle：从各自STATE0保留历史，连续计算0–3600 s。保存总解及扣背景的峰值场、曲线；完整周期可能生成上GB文件，Git忽略这些输出。
- export：从本run已有求解MPH重导出，不重新求解。
- figures：从本run CSV绘图；加`--reference-figures`明确使用仓库的旧参考CSV，不启动求解。

本次未重新运行完整热周期、SC全路径或100圈宏观计算。实际已运行检查与失败项逐项见validation/reproduction_status.json，不能从提供命令推断已经执行。

## 核对标准

PIB平均G相对差<1e-5、指数绝对差<1e-4；TBBA留出NRMSE绝对差<1e-8。C回调对历史COMSOL参考最大应力差<0.1 Pa、塑性差<1e-9。自由热分解应力<1 Pa、机械应变<1e-8。

预压压力误差<1 Pa、反力相对误差<1e-6、接触积分相对误差<1e-5，J正。完整首圈需核对背景映射、起始增量、压力/夹具关系与参考曲线。可暂将厚度/压力2%、局部采样应力5%作为复现差异调查门槛；这是建议，不是本次已达到的结果，也不是物理置信区间。

100圈必须连续传递98状态、绝对材料时间、温度、位移与初始固定w_pre，不在本仓库声称已经验证。
