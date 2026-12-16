# COMSOL 6.4 三维界面截图说明

## 截图对应的模型与工况

| 截图 | 模型 | 航向 ψ | 其它参数 |
| :--- | :--- | :---: | :--- |
| `comsol64_02_confocal_ui.png` | `02_spheroidal_confocal_shell.mph` | 45° | I = 45°, B0 = 50 μT, μr = 200, 共焦壳（赤道 40 mm） |
| `comsol64_04_sail_ui.png` | `04_submarine_with_sail.mph` | 0° | I = 45°, B0 = 50 μT, μr = 200, 等厚主壳 + 30 mm 围壳 |

- 软件：COMSOL Multiphysics 6.4.0.293，AC/DC 模块，接口 `磁场，无电流 (mfnc)`，约化场（Reduced Field）+ 球形无限元域。
- 物理量：后处理表达式 `sqrt((mfnc.Bx-Bx0)^2 + (mfnc.By-By0)^2 + (mfnc.Bz-Bz0)^2)/1[nT]`，即感应磁场模量 |ΔB|（nT）。色标倍率由 COMSOL 自动给出（×10⁴）。
- 显示：三维表面图只选了艇壳/围壳边界；隐藏几何边线；相机使用主艇体侧上方的自定义视角（z 轴向下朝上显示），面板 (a)(b) 分别对应论文图 3 的上下两幅。

## 生成过程（可复现）

1. 将仓库的 `02_spheroidal_confocal_shell.mph`、`04_submarine_with_sail.mph` 放到 `C:/comsol_work/`。
2. 编译并运行 `RenderComsolFigures.java`（`comsolcompile`，再用 `comsolbatch -inputfile ...`）。脚本会执行 `study("std1").run()`、创建 3D 绘图组（表面图 + 边界选择）并保存已求解的 `solved02.mph` / `solved04.mph`（体积约 150–175 MB，仅本地使用，不提交仓库）。
3. 用 COMSOL Desktop 打开求解后的模型，在“结果”下选中对应的三维绘图组，界面即显示带色标的三维云图；截取整个窗口保存为 `simulation/comsol/screenshots/*.png`。
4. 论文图 3 为截图中“图形”区域的裁剪（去掉工具栏），上下两幅拼接并加 (a)/(b) 标注，合并图存为 `paper/figures/fig09_comsol64_3d_surfaces.png`。

## 注意

- 求解后的模型含 1.2–1.4 M 自由度，单文件约 150–175 MB，超过 GitHub 单文件 100 MB 限制，**不要提交**；仓库内仍只保留清除网格/解的原始 `.mph`（约 0.5 MB）。
- 在本机无界面批处理导出 PNG 时 COMSOL 的 Image 导出不带色标，因此截图是在 COMSOL Desktop 中选中绘图组后截取的完整界面。
- 图号变化：加入本图（图 3）后，论文原图 3–图 10 顺延为图 4–图 11，正文引用已同步修改。
