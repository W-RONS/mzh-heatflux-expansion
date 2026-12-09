# 复现步骤

归档结果来自 macOS arm64、MATLAB R2025b Update 7、COMSOL 6.4、LiveLink for MATLAB。需要结构与传热接口、本机编译器及有权加载外部材料的 COMSOL 服务。商业软件、字体、许可证、偏好和已求解 MPH 文件不随仓库分发。

## 重绘归档图

Python 需要 NumPy、SciPy、pandas、Matplotlib、pypdf（也可安装仓库根目录 requirements.txt 中的绘图依赖）。传入系统已有的 Times New Roman Bold 字体路径。可选的 pdftoppm 用于渲染 PDF 预览。

```sh
"$PY" figure/export.py --output "$OUT/figure-v2.1" --font "$TNR_BOLD_FONT"
```

从八张 1800 s CSV 读取应力张量增量并重新核对 von Mises。云图沿各层分别插值，显示半径 4.8 mm，切去 90° 扇区，采用 0–1 等间距色条。CI 或目录中的已导出图均不能替代 COMSOL 模型核验。

## 构建材料库和重建宏观模型

从本版本目录执行，`$OUT` 指向本机计算存储。选择尚未存在的工作目录：

```sh
"$PY" prepare_run.py --run-dir "$OUT/mzh-p0-b40"
```

用户自行按本机制度启动能加载外部材料的 COMSOL 服务器，隔离其临时目录、恢复目录和偏好。打开 MATLAB 并添加本目录的 `matlab/`，设置：

```matlab
setenv('MZH_RELEASE_RUN','/path/to/work/mzh-p0-b40')
setenv('MZH_COMSOL_ROOT','/path/to/COMSOL/Multiphysics')
setenv('MZH_COMSOL_PORT','2036')  % 替换为实际端口
run_radial_batch('preflight')  % TBBA 首圈预压、零热流保持和 10 s 小试
```

正式求解时，依次运行各材料首圈，再运行后续圈的材料快照。每组存储可能超过 1 GB。以下为显式启动入口，本版不自动补算或重试：

```matlab
run_radial_batch()
rebase_first_preload()
```

发布版由几何参数重建，不读取作者原有 MPH 模板。热流采用归档校准值，自动重标定未纳入此发布版。八张本构卡已提供参数和源程序，从纯粘结剂实验重新拟合及生成所有自洽路径不属于本版的运行入口。原项目中的八个单圈已求解，移植入口的本机核验以本版本报告为准。
