# COMSOL Multiphysics 模型目录说明

本目录用于存放课题阶段 3 与阶段 5 的 COMSOL 有限元工程文件（`.mph`）。

## 建议模型命名规范

1. `01_spherical_shell_benchmark.mph` —— 均匀球壳退化基准验证模型
2. `02_spheroidal_shell_solid.mph` —— 共焦长旋转椭球壳三维实体薄壳模型
3. `03_spheroidal_shell_shielding_bc.mph` —— 基于“磁屏蔽（高磁导率薄层）”边界条件的等厚薄壳模型
4. `04_submarine_with_sail.mph` —— 含指挥台围壳（上层建筑）扩展潜艇模型

## Git 提交体积控制要求

在保存并 `git add` 上传 `.mph` 文件前，请在 COMSOL 菜单栏依次执行：
- **网格 (Mesh) -> 清除所有网格 (Clear All Meshes)**
- **研究 (Study) -> 清除所有解 (Clear All Solutions)**
- **文件 (File) -> 压缩保存 / 重置历史记录 (Compact History)**

这样可将模型文件体积控制在 1~5 MB 以内，便于团队通过 GitHub 顺畅拉取和协作；仿真计算结果统一导出为标准 CSV 存入 `../exported_data/`。
