# MZH-PC v2.1.0 · P0-B40

零孔隙、40 vol% 粘结剂的五层轴对称复合电极。TBBA 和 PIB 各使用第 1、2、5、100 圈对应的材料卡。共八个独立的 3600 s 算例，圈号标识材料状态。

| 项目 | 入口 |
|---|---|
| 配方与模型参数 | [体积分数](inputs/recipe.json)、[几何和边界条件](inputs/model_config.json)、[算例配置](inputs/batch.json) |
| 8 张电极卡与外部本构 C 源码 | [材料卡](inputs)、[源码及各卡参数头文件](native) |
| 材料点核对与拟合误差 | [材料卡摘要](reference/material_card_summary.csv) |
| 单圈结果、预压扣除后的应力张量 | [八组摘要](reference/cycle_summary.csv)、[1800 s 应力场及各组曲线](reference/data) |
| 英文云图和重绘 | [矢量 PDF](figure/stress_overview.pdf)、[绘图脚本](figure/export.py) |
| 构建、重绘和 COMSOL 重建 | [复现步骤与验证范围](docs/reproduction.md) |

体积分数 Si / SE / 导电碳 / 粘结剂 / 孔隙 = 50 / 8 / 2 / 40 / 0%，参考体密度 1749 kg/m³。模型半径 5 mm，画图范围至 4.8 mm。各材料以第 1 圈的 500 kPa 预压确定夹具位置及应力参考张量。热流幅值为 407.123850 W/m²。八组使用 M0（4608 单元）网格，图示 1800 s 的电池三层增量 von Mises。

![Eight independent TBBA and PIB cycles](figure/stress_overview.png)

TBBA 使用四个有效相的增量自洽响应与客观应力扩展；PIB 使用基于有限变形路径的能量近似与黏弹支路。两种材料卡均为 101 状态。PIB 新增独立留出路径的最大拟合误差为 5.07%–5.11%；压缩路径分支诊断见材料卡摘要。八组原求解完成了反力、状态时间和存盘回读核对。局部应力仍受材料近似、接触假设与网格影响，尚未完成物理验证。归一化色条中 1 对应 2000 MPa。
