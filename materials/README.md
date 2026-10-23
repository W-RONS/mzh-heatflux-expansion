# 当前材料卡、共同参数与调用

这里只保留当前PIB平均近弹性和TBBA单参数组粘弹塑性体系。历史80张敏感性条件卡、慢恢复/低屈服/双区间候选没有混入正式调用。全部历史另存本地MZH根目录“自洽模型材料卡”。

## 共用配方与假设

干基质量比例：Si 80%、硫化物电解质11%、替换粘结剂4.66%、合并碳4.34%（CNT 0.15%+VGCF 4.19%）。孔隙为电极参考体积30%。密度：Si 2330、SE 1850、binder 1000、carbon 1800 kg/m³；两粘结剂1000均为估值，非实测。

含孔电极体积分数Si/SE/binder/carbon/void=0.5075693871/0.0878986716/0.0688885861/0.0356433552/0.30；电极参考密度1478.2958398 kg/m³。质量分数先除密度，固相体积归一化，再乘0.70。

Si E=163 GPa、nu=0.223；内部SE E=27.4 GPa、nu=0.37；碳E=10 GPa、nu=0.30。Si/SE为公开参考替代值，碳为文献使用的石墨替代假设，非本批粉体实测。PIB K=2.5 GPa引用公开PIB-85000参考，TBBA K=1.25 GPa为用户指定一半。两者内禀K不松弛，但电极有效K可因相间重分配松弛。

依据与证据性质见common/adopted_setup.json、public_sources.json、material_reference.json。历史来源路径只是元数据，不参与运行文件定位。内部SE 27.4 GPa与宏观独立SSE整层20 GPa属于不同层级。

基线：统计各向同性、等效球形、固相理想结合、参考孔隙零刚度；没有显式粘结剂桥、导电网络、颗粒锂化软化、界面损伤和压密定律。SC合成数据不是实测复合电极数据。

## PIB

- PIB_average_Ogden_verified_card.json：纯粘结剂100圈平均中线，一项Ogden，G=181307.060104 Pa、指数3.719255813、K=2.5 GPa。Wiso=2G/a²*(sum(lambda_bar_i^a)-3)，软件系数需按此能量约定转换。
- PIB_electrode_macro_card.json：均匀复合电极的保守不变量能量。K0=15.324812168 GPa、G0=9.976375387 GPa；6系数与COMSOL_Ws表达式完整给出。调用src/matlab/apply_pib_electrode_macro_material.m。
- parameters.json、finite_sc_expressions.json、path_catalog.json：相参数、有限F平均场方程与虚拟多轴路径。

纯PIB平均曲线拟合NRMSE约2.983%。当前宏观能量函数在选定max|ln(lambda_e)|≤0.05、0.94≤Jel≤1.16范围的已采样路径上，对SC应力的训练/留出/加密最大误差约2.775%/2.217%/2.837%。较宽域同类六项函数最大误差约6.579%，因此相对于当时选定的3%目标，采用缩小范围重拟合版本。0.05是拟合和检查范围选择，不是实验材料极限；原首圈0.0694对应的误差尚未单独量化。无Maxwell/塑性是人为近弹性比较简化，不代表真实PIB零耗散或实测平衡曲线。

## TBBA

- TBBA_joint_candidate.json：当前接受单参数组，保留原candidate名称。纯膜Ginf=146.498465 kPa、Gv=381.260284 kPa、tau=1.479517 s、Y=294.090342 kPa、H1=90.642197 kPa、H3=85231.227731 kPa、Ogden指数2.630748896；K=1.25 GPa。
- incremental_sc_parameters.json：完整小机械应变增量SC、相局部化历史核、J2塑性与立方硬化参数。
- TBBA_updated_linear_SC_card.json：未屈服线性参照，Kinf=14.956133515 GPa、Ginf=9.911019479 GPa，支路K/G约0.259849/0.260570 MPa、tau约1.479603 s。单填该Prony卡会丢失塑性和相历史。

执行build-library，从增量SC卡编译src/native/tbba_sc_thermal.c；configure_sc_external_thermal通过generalStressStrain接口调用。参数是绝对时间、sc_static、lambda_th；1组98状态，hist32为塑性累计，hist97为时间，hist98为粘结剂机械应变上界。张量排列与内部GPa缩放以源码/头文件为准，外部应力SI单位Pa。

当前C源码SHA256=fd4e19688ea885da8c0fe0f2803559efcbb4a9ced67df9972db977ab40e38e41，与冻结Ver1.0部署来源一致，含init修订和静态替代步1e30*tau。不同构建路径可改变二进制散列，源码/参数与响应比对才是主要依据。

纯膜循环训练/留出NRMSE约4.31%/3.85%（180 kPa归一），单次留出C峰值归一RMSE约5.30%。底层采用小机械应变核加客观StVK式扩展，三维电极对应状态的误差尚未单独量化。代码对hist98暂以0.05作监测，没有误差越界试验来确定这一具体数值，触发提示不等于计算错误或材料失效。详见[误差与检查阈值](../docs/fit_accuracy_and_checks.md)。缺少卸载静置恢复数据，永久塑性与慢恢复不可唯一辨识；当前参数在实验循环可预测零永久塑性、约5.36%即时自由残余伸长。失载/皱起及观测背景留在试条观测律，不迁入固体压缩规律。

## 再生成

使用data原始数据与src/python中的PIB平均、TBBA联合拟合；COMSOL SC谱/有限路径及缩减入口见docs/reproduction.md。新拟合候选输出到本run，不能继承正式卡的验证布尔值，也不会自动覆盖仓库材料。当前接受身份见INDEX.json；所有模型均没有真实复合电极实验物理验证。
