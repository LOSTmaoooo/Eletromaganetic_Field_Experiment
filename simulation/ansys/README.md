# Ansys Maxwell 备选模型目录说明

若团队成员使用 **Ansys Electronics Desktop (Maxwell 3D - Magnetostatic)** 进行对比或辅助仿真，请将 `.aedt` 主工程文件存放于此目录。

- `.aedtresults/` 与 `.aedb/` 大体积计算缓存目录已在根目录 `.gitignore` 中自动忽略。
- 场计算器（Fields Calculator）导出的测线与测面数据请转换为 `../../docs/simulation_guide.md` 规定的统一 CSV 列格式后存放于 `../exported_data/`。
