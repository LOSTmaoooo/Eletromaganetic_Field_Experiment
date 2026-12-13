# 基于椭球壳模型与数值仿真方法的潜艇空间磁场分布研究

> **电磁场课程论文项目（选题 6）**  
> 基于共焦长旋转椭球壳严格解析模型（Python）与三维有限元数值仿真（COMSOL Multiphysics / Ansys Maxwell）的潜艇地磁感应空间磁场分布研究。

---

## 1. 项目简介

高磁导率铁磁性潜艇壳体在地磁场中磁化后会产生显著的空间感应磁场（磁异常）。本项目围绕课程选题 6（核心参考文献：《地磁模拟法测量舰船感应磁场的数值模拟》），采用 **“理论解析建模 + 有限元数值仿真 + 交叉验证与工程多工况分析”** 的技术路线开展研究：

1. **解析建模线**：在长椭球坐标系 $(\xi, \eta, \varphi)$ 下建立共焦铁磁椭球壳静磁标量位拉普拉斯边值问题，分解纵向轴对称磁化（$m=0$）与横向磁化（$m=1$）求解空间任意点三维感应磁场（同时包含均匀球壳退化基准解）。
2. **数值仿真线**：利用 COMSOL Multiphysics（`磁场，无电流 mfnc` 接口 + 约化场 + 无限元域 + 薄层过渡边界/实体薄壳对比）或 Ansys Maxwell 构建潜艇椭球壳及带指挥台围壳扩展模型。
3. **验证与拓展**：在统一几何与地磁基准参数下完成解析解与有限元解的定量误差评估，系统分析**航向角、地磁倾角、相对磁导率、长细比、探测深度、局部上层建筑（围壳）及背景模拟场均匀度**对潜艇空间磁场特征的影响规律。

完整的阶段推进计划、基准参数设计及团队分工详见 **[docs/PROJECT_PLAN.md](docs/PROJECT_PLAN.md)**。

---

## 2. 仓库目录结构

```text
Eletromaganetic_Field_Experiment/
├── README.md                          # 项目总览与快速开始指南
├── requirements.txt                   # Python 科学计算依赖包清单
├── .gitignore                         # Git 版本控制忽略规则
├── configs/
│   └── default_params.yaml            # 统一物理、几何与测线参数真源 (YAML)
├── docs/
│   ├── PROJECT_PLAN.md                # 项目整体规划书与 6 阶段实施路线图
│   ├── theory_specification.md        # 椭球壳静磁感应数学物理模型与坐标系规范
│   ├── simulation_guide.md            # COMSOL / Ansys 建模规范与标准导出格式
│   └── assets/
│       └── topic_selection.png        # 课程论文选题原图归档
├── src/
│   ├── __init__.py
│   ├── config_loader.py               # 参数配置文件读取与结构化校验
│   ├── geomagnetic.py                 # 地磁场矢量分解与船体姿态旋转变换
│   ├── analytical/
│   │   ├── __init__.py
│   │   ├── spherical_shell.py         # 退化球壳解析基准解模块框架
│   │   └── spheroidal_shell.py        # 共焦长旋转椭球壳解析求解器框架
│   ├── simulation_io/
│   │   ├── __init__.py
│   │   └── comsol_parser.py           # COMSOL / Ansys 导出 CSV/TXT 标准化读取器
│   ├── evaluation/
│   │   ├── __init__.py
│   │   └── metrics.py                 # 解析-仿真对比误差评估指标 (RMSE / L2 / Max)
│   └── visualization/
│       ├── __init__.py
│       └── field_plots.py             # 测线三分量曲线与水平面磁异常云图绘制模块
├── simulation/
│   ├── comsol/                        # COMSOL (.mph) 模型存放目录及建模约定
│   ├── ansys/                         # Ansys Maxwell 备选模型目录
│   └── exported_data/                 # 有限元导出的标准 CSV 测线与测面数据
├── scripts/
│   └── run_pipeline.py                # 项目自动化主流程命令行入口
├── tests/
│   └── test_framework.py              # 框架连通性与基础变换单元测试
└── paper/
    ├── outline.md                     # 课程论文结构大纲与图表规划
    └── figures/                       # 论文最终矢量图表归档目录
```

---

## 3. 快速开始（Quick Start）

### 3.1 环境安装

建议使用 Python 3.10+ 环境：

```bash
pip install -r requirements.txt
```

### 3.2 运行框架自检与主流程骨架

```bash
# 1. 运行基础框架单元测试
pytest tests/

# 2. 查看配置加载与地磁场姿态分解状态（框架阶段）
python scripts/run_pipeline.py --mode check
```

---

## 4. 文档索引

- **[项目整体规划与里程碑](docs/PROJECT_PLAN.md)**：六阶段路线图、基准算例参数与分工规范
- **[理论建模规范](docs/theory_specification.md)**：船体坐标系、长椭球坐标系变换与拉普拉斯边值条件定义
- **[数值仿真指南](docs/simulation_guide.md)**：COMSOL / Ansys 物理场接口设置、网格策略与 CSV 字段导出约定
- **[课程论文大纲](paper/outline.md)**：论文各章节撰写要点与核心图表清单
