# 项目交接与接手清单（Handover Checklist）

> **课题名称**：选题 6 —— 基于椭球壳模型与数值仿真方法（COMSOL 或 Ansys）的潜艇空间磁场分布研究  
> **GitHub 仓库**：https://github.com/LOSTmaoooo/Eletromaganetic_Field_Experiment.git  
> **交接状态**：核心理论解析代码、COMSOL 6.4 四套 `.mph` 仿真模型、实测导出 CSV 数据、8 幅 300-DPI 论文高清图、教学讲义与项目报告初稿均已完成并验证通过。

---

## 一、 已完成资产盘点（可直接拿来用）

| 类别 | 路径 | 当前完成状态与说明 |
| :--- | :--- | :--- |
| **COMSOL 6.4 真实模型 (4 个)** | `simulation/comsol/*.mph` | 1. `01_spherical_shell_benchmark.mph`（三维实体球壳基准，误差 `0.54%`）<br>2. `02_spheroidal_confocal_shell.mph`（潜艇共焦椭球壳，测线/测面误差 `1.04%~1.34%`）<br>3. `03_spheroidal_uniform_shell.mph`（潜艇等厚 `40mm` 工程壳体模型）<br>4. `04_submarine_with_sail.mph`（潜艇椭球主艇体 + 背部指挥台围壳扩展模型）<br>*注：为方便 Git 传输，已清除大体积网格缓存（每个仅 ~480 KB），双击打开点 **“计算 (=)”** 约 40 秒即可重算完毕。* |
| **COMSOL 导出实测数据** | `simulation/exported_data/comsol_*.csv` | 共 10 份由 COMSOL 6.4 批处理实测导出的纵向测线、横向测线、水平观测面与围壳对比数据，及汇总指标 `experiment_summary.json`。 |
| **Python 解析与仿真代码** | `src/`、`scripts/`、`tests/` | 含球壳解析解、长椭球壳无奇点严格解析解、自研三维有限元与三维地磁模拟线圈程序，9 项单元测试全部 `PASSED`。 |
| **论文全套高清图表** | `paper/figures/fig01~fig08.png` | 共 8 幅 300-DPI 中文出版级配图（已用 COMSOL 6.4 真实数据更新对比曲线与残差云图）。 |
| **项目报告（论文正文）** | `paper/PROJECT_REPORT.md` | 完整 6 章结构课程论文稿（含中英文摘要、公式推导、COMSOL 误差表、多工况与文献扩展讨论）。 |
| **原理与操作教学讲义** | `docs/TEACHING_TUTORIAL.md` | 含公式手把手推导与 COMSOL GUI 七步建模操作说明，方便接手人快速理解答辩细节。 |

---

## 二、 接手人 5 分钟环境验证流程

```bash
# 1. 克隆仓库并安装 Python 依赖
git clone https://github.com/LOSTmaoooo/Eletromaganetic_Field_Experiment.git
cd Eletromaganetic_Field_Experiment
pip install -r requirements.txt

# 2. 运行单元测试验证代码环境正常
pytest tests/ -v

# 3. 基于已导出的 COMSOL 6.4 数据一键重新计算误差指标并刷新论文对比图（约 5 秒）
python scripts/evaluate_comsol_results.py
```

若本机安装了 **COMSOL Multiphysics 6.4**：直接双击打开 `simulation/comsol/04_submarine_with_sail.mph` -> 点击顶部 **研究 -> 计算**，即可在图形界面直接查看三维潜艇与围壳空间磁场分布。

---

## 三、 接手后待办工作清单（Todo Checklist）

### 必做收尾项（排版提交）
- [ ] **1. 截取 COMSOL 三维软件界面立体云图（推荐补充 1~2 张）**  
  打开 `simulation/comsol/02_spheroidal_confocal_shell.mph` 和 `04_submarine_with_sail.mph`，点击“计算”后，在 `结果` 中新建三维表面图（艇壳磁标量位 `Vm`）+ 多切面图（磁异常模量 `sqrt((mfnc.Bx-Bx0)^2+(mfnc.By-By0)^2+(mfnc.Bz-Bz0)^2)/1[nT]`），截图插入论文第 3 章以展示 COMSOL 建模直观效果。
- [ ] **2. 套用课程论文 Word / LaTeX 提交模板**  
  将 `paper/PROJECT_REPORT.md` 的文字、公式、三线表及 `paper/figures/fig01~fig08.png` 按任课教师要求的课程论文封面、姓名学号、字体字号规范排版定稿。
- [ ] **3. 核对小组分工署名与参考文献格式**  
  检查文末参考文献编号与国标 `GB/T 7714` 引用格式是否符合课程评分细则。

### 可选深化项（按需扩展）
- [ ] **参数定制调整**：若想改用其他潜艇尺寸或海域磁倾角，同步修改 `configs/default_params.yaml` 与 COMSOL `.mph` 中的 `全局定义 -> 参数 1`，导出 CSV 后运行 `python scripts/evaluate_comsol_results.py` 即可自动出新图。
- [ ] **答辩准备**：阅读 `docs/TEACHING_TUTORIAL.md`，重点熟悉以下 3 个核心答辩亮点：
  1. 为什么要开启 **约化场（Reduced Field）**？（消除 $50\,000\text{ nT}$ 背景地磁场带来的远场大数吃小数截断误差）；
  2. 为什么 **共焦椭球壳** 与 **等厚 $40\text{ mm}$ 壳体** 在艏艉两端有约 $14\%$ 的峰值差异？（共焦几何在极点厚度缩减至 $4.48\text{ mm}$，而等厚壳在艏艉保留 $40\text{ mm}$ 铁磁钢板）；
  3. 文献拓展结论：地磁模拟线圈均匀度达到 **$\sim 91\%$** 即可实现 **$>90\%$** 的潜艇感应磁场测量精度。

---

## 四、 Git 协作注意事项

- **切勿直接提交带未清理网格和解的 `.mph` 文件**：求解后的 120 万自由度 `.mph` 文件体积会达到 `300~500 MB`（超过 GitHub 单文件 `100 MB` 限制导致 push 失败）。修改 `.mph` 后提交前，务必在 COMSOL 菜单执行 **`网格 -> 清除所有网格`** 和 **`研究 -> 清除所有解`**，再保存提交！
