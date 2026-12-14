# 基于椭球壳模型与数值仿真方法的潜艇空间磁场分布研究

> **Word格式文档+中文工科标准插图版**
>
> [Word 论文](output/word/电磁场课程论文_六章版_工科插图版.docx) · [PDF 预览](output/word/电磁场课程论文_六章版_工科插图版.pdf) · [10 幅 SVG 插图](output/engineering_figures/svg/)
>
> 六章，共 11 页，含 10 幅图、6 张表和 12 个编号公式。
>
> 学院：电子信息与通信学院　班级：电信创新2402班
>
> 成员：朱浩升、向宇涵、陈侃侃、鱼智浩、郝子轩
>
> 学号仍待补充。

> 基于共焦长旋转椭球壳严格解析解、三维约化标量磁位有限元（3D-FEM / COMSOL `mfnc` 同步架构）与三维地磁模拟线圈非均匀场耦合的潜艇地磁感应空间磁场分布研究。

![图 4 共焦椭球壳解析解与有限元结果对比](output/engineering_figures/svg/Fig04.svg)

---

## 1. 核心交付文档导航

| 交付物类别 | 文件链接 | 内容简介 |
| :--- | :--- | :--- |
| **项目交接与接手清单（交接必看）** | **[docs/HANDOVER_CHECKLIST.md](docs/HANDOVER_CHECKLIST.md)** | 已完成资产盘点、5 分钟验证流程、剩余排版/截图待办清单与 Git 注意事项 |
| **项目研究报告（技术长稿）** | **[paper/PROJECT_REPORT.md](paper/PROJECT_REPORT.md)** | 含中英文摘要、严格解析推导、COMSOL 6.4 交叉验证定量误差表、全套 8 幅实验图与参考文献 |
| **全流程教学讲义（理论 + COMSOL + Python）** | **[docs/TEACHING_TUTORIAL.md](docs/TEACHING_TUTORIAL.md)** | 五讲完整教程：物理与坐标系、长椭球拉普拉斯手把手推导、薄壳有限元变分原理、COMSOL GUI 七步实操与 Python 演练 |
| **COMSOL 6.4 模型与自动脚本** | **[simulation/comsol/](simulation/comsol/)** | 含 4 套实测验证 `.mph` 模型文件及 `RunAllComsolModels.java` 批处理源码 |
| **项目整体规划书** | **[docs/PROJECT_PLAN.md](docs/PROJECT_PLAN.md)** | 六阶段路线图、基准算例物理参数与分工协作规范 |
| **理论与仿真建模规范** | **[docs/theory_specification.md](docs/theory_specification.md)** / **[docs/simulation_guide.md](docs/simulation_guide.md)** | 坐标系约定、边值方程与导出 CSV 标准字段规范 |

---

## 2. 核心研究成果摘要

1. **退化球壳三维有限元验证**：在 $R_2=5.0\text{ m}, d=0.05\text{ m}, \mu_r=200$ 算例中，**COMSOL 6.4 二阶四面体实体模型**相对 $L_2$ 误差达 **`0.54%`**（自研一阶有限元加密网格收敛至 `0.99%`）。
2. **潜艇长椭球壳 COMSOL 6.4 交叉验证**（$2a_2=80\text{ m}, 2b_2=9\text{ m}, d=0.04\text{ m}, \mu_r=200$，原项目汇总约 122.6 万二阶自由度）：
   - 正北航向（$\psi=0^\circ$）龙骨纵向测线相对 $L_2$ 误差：**`1.09%`**（RMSE $20.55\text{ nT}$）；
   - 东北斜航向（$\psi=45^\circ$，全三分量激励）龙骨纵向测线相对 $L_2$ 误差：**`1.16%`**，横向测线 **`1.34%`**，$z=9.0\text{ m}$ 水平观测面全场相对 $L_2$ 误差：**`1.04%`**；
   - 定量揭示了“共焦变厚椭球壳（极点厚 $4.48\text{ mm}$）”与“工程等厚 $40\text{ mm}$ 磁屏蔽薄壳”在艏艉极值区的物理差异（`14.12%`）。
3. **多工况与工程拓展结论**：
   - 基准潜艇远场等效纵向磁极化率（$876.15\text{ m}^3$）为横向（$259.36\text{ m}^3$）的 **`3.38` 倍**，横向短轴在 $\mu_r > 300$ 后呈现显著退磁饱和，近场（$z < a_2$）严重偏离单磁偶极 $1/r^3$ 衰减律；
   - **COMSOL 6.4 带指挥台围壳模型**（原项目汇总约 141.6 万自由度）证实：背部围壳在龙骨下方 $z=+9.0\text{ m}$ 测线仅引起 **`4.48%`** 局部平缓扰动，而在背部上方 $z=-10.5\text{ m}$ 浅水测线引起 **`82.69%`**（峰值增量 $10\,268.6\text{ nT}$）尖锐磁异常峰；
   - 八组线圈算例支持趋势比较。文献中的 91% 仅作参考，项目未验证同一阈值。

> 论文中的误差统计取自仓库内原算例导出数据；COMSOL 6.4 另重算两个模型，用于展示网格和计算结果。自由度与统计值若来自原项目汇总，正文和图注已单独注明。

---

## 3. 仓库完整目录结构

```text
Eletromaganetic_Field_Experiment/
├── README.md                          # 项目总览与成果导航主页
├── requirements.txt                   # Python 科学计算依赖包清单
├── configs/
│   └── default_params.yaml            # 统一物理、几何与测线参数真源 (YAML)
├── docs/
│   ├── TEACHING_TUTORIAL.md           # 理论推导 + COMSOL + Python 五讲完整教学文档
│   ├── PROJECT_PLAN.md                # 项目整体规划书与 6 阶段里程碑（已全部完成）
│   ├── theory_specification.md        # 椭球壳静磁感应数学物理模型规范
│   ├── simulation_guide.md            # COMSOL / Ansys 建模与 CSV 标准格式规范
│   └── assets/topic_selection.png     # 课程选题原图归档
├── src/
│   ├── config_loader.py               # 参数配置文件读取与结构化校验
│   ├── geomagnetic.py                 # 地磁场矢量分解与船体欧拉姿态旋转变换
│   ├── analytical/
│   │   ├── spherical_shell.py         # 同心铁磁球壳三区域严格解析求解器
│   │   └── spheroidal_shell.py        # 共焦长旋转椭球壳无奇点严格解析求解器
│   ├── numerical/
│   │   ├── fem3d_solver.py            # 三维四面体约化磁位 + 薄层磁屏蔽 + 围壳有限元求解器
│   │   └── coil_simulator.py          # 三维正交矩形地磁模拟线圈阵列求解器 (Biot-Savart)
│   ├── simulation_io/comsol_parser.py # 有限元标准 CSV 数据集读取器
│   ├── evaluation/metrics.py          # RMSE、最大绝对误差与相对 L2 误差评估模块
│   └── visualization/field_plots.py   # 测线三分量与水平面磁异常等值线绘图接口
├── simulation/
│   ├── comsol/
│   │   ├── BuildSubmarineMagneticModel.java  # COMSOL Java API 自动化建模脚本
│   │   └── README.md
│   ├── ansys/README.md
│   └── exported_data/                 # 7 份标准仿真对比 CSV 与 experiment_summary.json
├── scripts/
│   ├── run_pipeline.py                # 命令行主入口 (--mode check / --mode all)
│   └── run_all_experiments.py         # 6 组完整实验与 8 幅 300-DPI 论文图表生成引擎
├── tests/
│   ├── test_framework.py              # 配置、旋转矩阵正交性与椭球坐标变换单元测试
│   ├── test_analytical.py             # 球壳极限、椭球退化球壳收敛性、无散无旋与界面连续性测试
│   └── test_numerical.py              # 线圈均匀度标定与三维有限元交叉验证测试
└── paper/
    ├── PROJECT_REPORT.md              # 课程论文 / 项目研究报告完整终稿
    ├── outline.md                     # 论文初始大纲
    └── figures/                       # 全套 8 幅 300-DPI 高清学术论文图表 (fig01 ~ fig08)
```

---

## 4. 一键复现指南

```bash
# 1. 安装依赖
pip install -r requirements.txt

# 2. 运行全套 9 项数学物理与三维有限元交叉验证单元测试
pytest tests/ -v

# 3. 查看基准参数与共焦几何派生量自检
python scripts/run_pipeline.py --mode check

# 4. 一键重跑全部 6 组实验、导出 CSV 数据集并生成 8 幅 300-DPI 论文图表（约 90 秒）
python scripts/run_pipeline.py --mode all
```
