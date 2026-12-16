# COMSOL Multiphysics 6.4 模型目录说明

本目录已包含 4 套由 **COMSOL Multiphysics 6.4 (AC/DC 模块 `mfnc`)** 构建并实测验证通过的工程文件（`.mph`）以及一键批处理源码：

## 1. 现成可用的 `.mph` 模型清单

1. `01_spherical_shell_benchmark.mph` —— 三维实体同心铁磁球壳基准验证模型（$R_2=5\text{ m}, d=0.05\text{ m}, \mu_r=200$，含 `MagneticFluxConservation` 与球坐标无限元域，与严格解析解相对误差 **`0.54%`**）
2. `02_spheroidal_confocal_shell.mph` —— 潜艇共焦长椭球壳模型（$a_2=40\text{ m}, b_2=4.5\text{ m}$，采用共焦精确法向厚度分布表达式，与严格解析解在纵向测线及水平观测面相对误差 **`1.04% ~ 1.16%`**）
3. `03_spheroidal_uniform_shell.mph` —— 工程等厚 $40\text{ mm}$ 潜艇长椭球壳模型（`MagneticShielding` 薄层边界）
4. `04_submarine_with_sail.mph` —— 含三维背部指挥台围壳（布尔并集 + 分区壁厚磁屏蔽边界）的扩展潜艇模型

## 2. 自动化 Java 源码与三维云图截图

- `RunAllComsolModels.java` —— 批量自动构建、剖分、求解上述全部 4 套模型并导出 10 份标准 CSV 的完整批处理程序。
- `BuildSubmarineMagneticModel.java` —— 单模型最小可运行建模示例脚本。
- `RenderComsolFigures.java` —— 自动加载 `02` 与 `04` 号模型求解并创建论文第 3.1 节图 3 对应的 `|ΔB|` 三维表面绘图组与视角。
- `screenshots/` 与 `SCREENSHOT_NOTES.md` —— COMSOL 6.4 Desktop 原始完整软件界面截图（`comsol64_02_confocal_ui.png`、`comsol64_04_sail_ui.png`）及可复现生成说明。

## 3. 打开重算与 Git 提交注意事项

为避免超过 GitHub 100 MB 文件体积限制，上述 `.mph` 在导出全部 CSV 数据后已执行“清除网格与解”（体积约 `480 KB`）。在 COMSOL 6.4 中双击打开任意 `.mph` 后，直接点击 **`研究 1 -> 计算 (=)`** 即可在约 30~50 秒内重现完整 120 万+二阶自由度三维磁场解。若修改模型需重新上传 Git，请务必先清除网格与解再保存。
