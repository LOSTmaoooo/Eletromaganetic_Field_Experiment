# 基于椭球壳模型与数值仿真方法的潜艇空间磁场分布研究

> **电磁场课程论文正式交付仓库（选题 6 —— 六章工科插图定稿版）**
>
> - **最终提交文件**：**[Word 课程论文 (.docx)](output/word/电磁场课程论文_六章版_工科插图版.docx)** · **[PDF 终稿预览 (13 页)](output/word/电磁场课程论文_六章版_工科插图版.pdf)** · **[10 幅工科标准 SVG 插图](output/engineering_figures/svg/)** · **[COMSOL 6.4 三维界面截图](simulation/comsol/screenshots/)**
> - **版面规格**：六章，共 13 页，含 12 幅图（含 COMSOL 6.4 三维表面云图）、7 张三线表和 12 个编号公式
> - **学院与班级**：电子信息与通信学院 · 电信创新 2402 班
> - **小组成员与学号**：朱浩升（`U202413720`）、向宇涵（`U202413697`）、陈侃侃（`U202413682`）、鱼智浩（`U202413700`）、郝子轩（`U202413684`）

![图 5 共焦椭球壳解析解与有限元结果对比](output/engineering_figures/svg/Fig04.svg)

---

## 1. 核心交付资产导航

| 交付物类别 | 文件链接 | 内容简介 |
| :--- | :--- | :--- |
| **课程论文最终提交版 (Word / PDF)** | **[output/word/](output/word/)** | 六章 13 页正式排版定稿，含封面署名与学号、12 幅图（10 幅工科插图 + COMSOL 三维云图 + 均匀场对比图）、7 张三线表与 12 个编号公式 |
| **答辩准备与核心追问速查** | **[docs/DEFENSE_QA.md](docs/DEFENSE_QA.md)** | 数字速记卡、3 个核心答辩追问（约化场、共焦与等厚壳差异、文献对照口径）及常见提问 |
| **项目交接与提交核对清单** | **[docs/HANDOVER_CHECKLIST.md](docs/HANDOVER_CHECKLIST.md)** | 已完成资产总表、5 分钟环境复验命令与最终交稿前核对事项 |
| **项目技术研究长稿 (Markdown)** | **[paper/PROJECT_REPORT.md](paper/PROJECT_REPORT.md)** | 含完整解析推导细节、COMSOL 6.4 交叉验证表与 8 幅原始实验对比图 |
| **全流程教学讲义（理论 + COMSOL + Python）** | **[docs/TEACHING_TUTORIAL.md](docs/TEACHING_TUTORIAL.md)** | 五讲完整教程：物理与坐标系、长椭球拉普拉斯推导、薄壳有限元变分原理、COMSOL 七步实操与代码演练 |
| **COMSOL 6.4 真实模型与批处理脚本** | **[simulation/comsol/](simulation/comsol/)** | 含 4 套验证通过的 `.mph` 模型文件及 `RunAllComsolModels.java` 自动化建模求解源码 |
| **理论与仿真数据规范** | **[docs/theory_specification.md](docs/theory_specification.md)** / **[docs/simulation_guide.md](docs/simulation_guide.md)** | 坐标系约定、边值方程与导出 CSV 标准字段规范 |

---

## 2. 核心研究成果摘要

1. **退化球壳三维有限元验证**：在 $R_2=5.0\text{ m}, d=0.05\text{ m}, \mu_r=200$ 算例中，**COMSOL 6.4 二阶四面体实体模型**相对 $L_2$ 误差达 **`0.54%`**；自研 Python 一阶有限元四级网格加密后单调收敛至 **`0.99%`**。
2. **潜艇长椭球壳 COMSOL 6.4 交叉验证**（$2a_2=80\text{ m}, 2b_2=9\text{ m}, d=0.04\text{ m}, \mu_r=200$）：
   - 正北航向（$\psi=0^\circ$）龙骨纵向测线相对 $L_2$ 误差：**`1.09%`**（RMSE $20.55\text{ nT}$）；
   - 东北斜航向（$\psi=45^\circ$，全三分量激励）龙骨纵向测线相对 $L_2$ 误差：**`1.16%`**，横向测线 **`1.34%`**，$z=9.0\text{ m}$ 水平观测面全场相对 $L_2$ 误差：**`1.04%`**；
   - 定量揭示了“共焦变厚椭球壳（极点厚 $4.48\text{ mm}$）”与“工程等厚 $40\text{ mm}$ 磁屏蔽薄壳”在艏艉极值区的物理差异（三分量综合相对差异 `14.12%`）。
3. **多工况与文献对照结论**：
   - **第 4.5 节（第 9 页，图 8、表 6）** 复现了[王锴松等（2022）](https://doi.org/10.12382/bgxb.2021.0110)图 2 的均匀场工况。[加密网格结果与原文数值曲线读数](paper/figures/fig10_uniform_field_comparison.png)的 43 点相对 L₂ 偏差约为 **1.37%**。原文报告的数值解相对解析解的 3.0% 误差、另一舰船算例的 91% 均匀度条件均未定量复现。
   - 基准潜艇远场等效纵向磁极化率（$876.15\text{ m}^3$）为横向（$259.36\text{ m}^3$）的 **`3.38` 倍**；
   - **COMSOL 6.4 带指挥台围壳模型**证实：背部围壳在龙骨下方 $z=+9.0\text{ m}$ 测线仅引起 **`4.48%`** 局部平缓扰动，而在背部上方 $z=-10.5\text{ m}$ 浅水测线引起 **`82.69%`** 尖锐局部畸变峰；
   - 八组三维矩形线圈非均匀场算例表明，模拟场平均均匀度由 `79.75%` 升至 `99.40%` 时，感应场三分量计算精度由 `84.10%` 升至 `99.49%`（在 `88.86% → 93.78%` 区间跨过 `90%`），变化趋势与文献《地磁模拟法测量舰船感应磁场的数值模拟》一致，并在文中严谨辨析了两者的统计口径差异。

---

## 3. 仓库目录结构

```text
Eletromaganetic_Field_Experiment/
├── README.md                          # 项目总览与交付资产导航主页
├── requirements.txt                   # Python 科学计算与文档依赖包清单
├── configs/
│   └── default_params.yaml            # 统一物理、几何与测线参数真源 (YAML)
├── output/
│   ├── word/                          # 【正式提交目录】六章版 Word (.docx) 与 13 页终稿 (.pdf)
│   └── engineering_figures/svg/       # 论文配套 10 幅中文工科标准矢量插图 (Fig01 ~ Fig10.svg)
├── docs/
│   ├── HANDOVER_CHECKLIST.md          # 项目交接与最终提交核对清单
│   ├── DEFENSE_QA.md                  # 答辩问答准备（数字速记、3 个核心追问与常见提问）
│   ├── TEACHING_TUTORIAL.md           # 理论推导 + COMSOL + Python 五讲完整教学讲义
│   ├── PROJECT_PLAN.md                # 项目整体规划书与 6 阶段里程碑记录
│   ├── theory_specification.md        # 椭球壳静磁感应数学物理模型规范
│   ├── simulation_guide.md            # COMSOL 建模与 CSV 标准格式规范
│   └── assets/topic_selection.png     # 课程选题原图归档
├── src/
│   ├── config_loader.py               # 参数配置文件读取与结构化校验
│   ├── geomagnetic.py                 # 地磁场矢量分解与船体欧拉姿态旋转变换
│   ├── analytical/                    # 同心球壳与共焦长椭球壳无奇点严格解析求解器
│   ├── numerical/                     # 自研三维约化磁位有限元与三维矩形线圈磁场求解器
│   ├── simulation_io/comsol_parser.py # COMSOL 导出 CSV 标准化读取器
│   ├── evaluation/metrics.py          # RMSE 与相对 L2 误差/差异评估模块
│   └── visualization/field_plots.py   # 测线曲线与水平面磁异常等值线绘图模块
├── simulation/
│   ├── comsol/                        # 4 套 COMSOL 6.4 (.mph) 模型、Java 建模/渲染脚本与软件界面三维截图
│   ├── validation/fig2_uniform/       # 第 4.5 节两套网格导出和 43 点对比表
│   └── exported_data/                 # COMSOL 6.4 与 Python 导出的 17 份 CSV 及 experiment_summary.json
├── scripts/
│   ├── run_pipeline.py                # 命令行主入口 (--mode check / --mode all)
│   ├── run_all_experiments.py         # 6 组完整实验与对比图批量生成脚本
│   ├── evaluate_comsol_results.py     # COMSOL 6.4 导出数据交叉验证评估脚本
│   └── finalize_paper.py              # Word 论文署名与文本规范化修订脚本
├── tests/                             # 9 项理论边值连续性、坐标变换与有限元交叉验证单元测试
└── paper/
    ├── PROJECT_REPORT.md              # Markdown 版完整项目技术研究报告
    └── figures/                       # 8 幅 300-DPI 实验对比彩图 + 1 幅 COMSOL 三维云图 + 1 幅均匀场对比图 (fig01 ~ fig10.png)
```

---

## 4. 一键验证与复现指南

```bash
# 1. 安装依赖
pip install -r requirements.txt

# 2. 运行全套 9 项数学物理与三维有限元交叉验证单元测试
pytest tests/ -v

# 3. 基于 COMSOL 6.4 实测导出 CSV 复核表 3 至表 5 的误差统计
python scripts/evaluate_comsol_results.py

# 4. (可选) 全量重跑 Python 解析/有限元/线圈仿真实验（约 90 秒）
python scripts/run_pipeline.py --mode all
```
