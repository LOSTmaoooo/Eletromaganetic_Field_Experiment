# 教学讲义：基于椭球壳模型与有限元方法的潜艇空间磁场分布研究（从理论推导到 COMSOL / Python 实战）

> **适用课程**：工程电磁场 / 电磁场数值计算与仿真实验（选题 6 配套完整教学文档）  
> **配套代码库**：https://github.com/LOSTmaoooo/Eletromaganetic_Field_Experiment.git  
> **学习目标**：通过本讲义，读者能够从零掌握 **(1) 铁磁壳体在地磁场中的静磁标量位边值理论**、**(2) 长旋转椭球坐标系分离变量解析求解技巧**、**(3) 约化磁位三维有限元（3D-FEM）与薄层磁屏蔽降维原理**，以及 **(4) COMSOL Multiphysics 与 Python 代码库的完整复现操作**。

---

## 目录

1. [第一讲：物理图像与坐标系——如何把“地磁场中的潜艇”转化为数学方程？](#第一讲物理图像与坐标系如何把地磁场中的潜艇转化为数学方程)
2. [第二讲：解析理论手把手推导——共焦长旋转椭球壳的拉普拉斯严格解](#第二讲解析理论手把手推导共焦长旋转椭球壳的拉普拉斯严格解)
3. [第三讲：有限元数值方法核心原理——约化场公式与高磁导率薄壳降维](#第三讲有限元数值方法核心原理约化场公式与高磁导率薄壳降维)
4. [第四讲：COMSOL Multiphysics 建模手把手实战教程（GUI + Java 自动化）](#第四讲comsol-multiphysics-建模手把手实战教程gui--java-自动化)
5. [第五讲：Python 代码库实操演练、二次开发与常见问题排查](#第五讲python-代码库实操演练二次开发与常见问题排查)

---

## 第一讲：物理图像与坐标系——如何把“地磁场中的潜艇”转化为数学方程？

### 1.1 为什么没有电流也会产生空间磁场畸变？

潜艇耐压壳体通常采用高强度特种合金钢制造，其相对磁导率 $\mu_r$ 远大于海水与空气（典型线性区等效 $\mu_r \approx 150 \sim 500$）。当潜艇浸没在地球磁场 $\mathbf{B}_0$（中纬度地区约为 $50\,000\text{ nT} = 50\ \mu\text{T}$）中时：

1. 铁磁壳体内部磁畴在外磁场激励下发生定向磁化，壳壁成为一条“低磁阻通道”，将周围空间的磁力线“吸入”壳壁内部汇聚导通；
2. 这一磁通重分布使得艇体外部海水中叠加了一个显著的**感应磁异常场（Induced Magnetic Anomaly）** $\Delta\mathbf{B}(\mathbf{r}) = \mathbf{B}(\mathbf{r}) - \mathbf{B}_0$，这正是航空磁探仪（MAD）、海底磁力计阵列探测潜艇以及消磁站开展“地磁模拟法测量”的核心物理对象。

### 1.2 从麦克斯韦方程组到标量磁位拉普拉斯方程

在无传导电流的静磁区域（$\mathbf{J} = \mathbf{0}$），静磁场基本方程为：

$$\nabla \times \mathbf{H} = \mathbf{0}, \qquad \nabla \cdot \mathbf{B} = 0, \qquad \mathbf{B} = \mu(\mathbf{r})\mathbf{H}$$

- 因为磁场强度 $\mathbf{H}$ 无旋（$\nabla \times \mathbf{H} = \mathbf{0}$），根据矢量分析恒等式，必然可以引入**标量磁位（Magnetic Scalar Potential）** $\Phi$，使得：
  $$\mathbf{H} = -\nabla \Phi$$
- 在磁导率分片均匀的三个子区域（区域 I 艇内空腔 $\mu_0$、区域 II 铁磁壳壁 $\mu_0\mu_r$、区域 III 艇外海水 $\mu_0$）内部，$\mu$ 为常数，代入 $\nabla \cdot (\mu \mathbf{H}) = 0$ 立即得到经典的**拉普拉斯方程（Laplace Equation）**：
  $$\nabla^2 \Phi = 0$$

### 1.3 为什么要拆分“背景场 + 约化场（扰动场）”？

这是本课题最重要的第一个数值计算思想。在距离潜艇几十米处：
- 背景地磁场 $|\mathbf{B}_0| \approx 50\,000\text{ nT}$；
- 潜艇感应磁异常 $|\Delta\mathbf{B}| \approx 5 \sim 500\text{ nT}$。

如果在数值计算中直接求解总磁位 $\Phi$ 再用 $\mathbf{B} - \mathbf{B}_0$ 相减，大数吃小数会引发严重的**灾难性有效数字抵消（Catastrophic Cancellation）**，且截断外边界上很难精确施加均匀场边界条件。因此，无论是解析法还是 COMSOL 有限元法，我们都将总磁位拆分为：

$$\Phi(\mathbf{r}) = \Phi_0(\mathbf{r}) + \phi(\mathbf{r})$$

其中 $\Phi_0 = -\mathbf{H}_0 \cdot \mathbf{r}$ 是已知外加背景场的磁位，而 $\phi(\mathbf{r})$ 称为**约化标量磁位（Reduced Scalar Magnetic Potential）**。在无穷远处 $\phi(\infty) \to 0$，在艇外空间 $\Delta\mathbf{B} = -\mu_0 \nabla \phi$ 直接就是我们要测量的潜艇感应磁异常！

### 1.4 地理坐标系与潜艇姿态坐标变换（对应 `src/geomagnetic.py`）

地磁场通常在**地理北东地坐标系（NED）**中给出：设总场为 $B_0$、磁倾角为 $I$（向下与水平面夹角）、磁偏角为 $D$，则：

$$\mathbf{B}_{0,\text{NED}} = \begin{bmatrix} B_0 \cos I \cos D \\ B_0 \cos I \sin D \\ B_0 \sin I \end{bmatrix}$$

而椭球壳的对称轴固定在潜艇自身上。建立**船体固连坐标系** $(x, y, z)$：原点位于艇中心，$x$ 轴指向艇艏（长轴），$y$ 轴指向右舷，$z$ 轴垂直指向龙骨下方。当潜艇航向角为 $\psi$（$0^\circ$ 为正北，$90^\circ$ 为正东）且水平航行（纵倾 $\theta=0$、横摇 $\phi=0$）时，背景场投影到船体系的分量为：

$$\begin{bmatrix} B_{0x} \\ B_{0y} \\ B_{0z} \end{bmatrix} = \begin{bmatrix} \cos\psi & \sin\psi & 0 \\ -\sin\psi & \cos\psi & 0 \\ 0 & 0 & 1 \end{bmatrix} \mathbf{B}_{0,\text{NED}}$$

> **教学检查点**：当 $B_0 = 50\,000\text{ nT}, I = 45^\circ, D = 0^\circ$ 时：
> - 若潜艇朝**正北航行（$\psi = 0^\circ$）**：$B_{0x} = 35\,355.34\text{ nT}, B_{0y} = 0, B_{0z} = 35\,355.34\text{ nT}$（无横向磁化，$y=0$ 平面内 $\Delta B_y \equiv 0$）；
> - 若潜艇朝**东北斜航（$\psi = 45^\circ$）**：$B_{0x} = 25\,000\text{ nT}, B_{0y} = -25\,000\text{ nT}, B_{0z} = 35\,355.34\text{ nT}$（同时激发纵向、横向、垂向全部三分量磁化，最适合做三维全分量交叉验证！）。

---

## 第二讲：解析理论手把手推导——共焦长旋转椭球壳的拉普拉斯严格解

### 2.1 长旋转椭球坐标系 $(\xi, \eta, \varphi)$

设潜艇外壳长半轴为 $a_2$（沿 $x$ 轴），短半轴为 $b_2$（沿 $y, z$ 轴，$a_2 > b_2$），则半焦距为：

$$f = \sqrt{a_2^2 - b_2^2}$$

定义长椭球坐标 $(\xi, \eta, \varphi)$ 与直角坐标 $(x, y, z)$ 的变换关系：

$$\begin{cases}
x = f\,\xi\,\eta \\
y = f\sqrt{(\xi^2 - 1)(1 - \eta^2)}\cos\varphi \\
z = f\sqrt{(\xi^2 - 1)(1 - \eta^2)}\sin\varphi
\end{cases}$$

- $\xi \in [1, +\infty)$ 是**类径向坐标**：固定 $\xi = \xi_0 > 1$，满足 $\dfrac{x^2}{(f\xi_0)^2} + \dfrac{y^2 + z^2}{f^2(\xi_0^2 - 1)} = 1$，恰好是一个半长轴 $a = f\xi_0$、半短轴 $b = f\sqrt{\xi_0^2 - 1}$ 的长旋转椭球面！
- $\eta \in [-1, 1]$ 是**类余纬度角坐标**：$\eta = +1$ 对应艇艏极点，$\eta = -1$ 对应艇艉极点，$\eta = 0$ 对应舯部赤道面。
- **反变换（如何由空间点 $(x,y,z)$ 求 $\xi, \eta$）**：利用椭球面到两焦点 $(\pm f, 0, 0)$ 的距离之和与距离之差：
  $$r_1 = \sqrt{(x+f)^2 + y^2 + z^2}, \quad r_2 = \sqrt{(x-f)^2 + y^2 + z^2} \implies \xi = \frac{r_1 + r_2}{2f}, \quad \eta = \frac{r_1 - r_2}{2f}$$
  这个公式完全不需要迭代，精确到机器精度！

### 2.2 共焦内外壳面与“艏艉厚度微变效应”

为了让壳体内外两个表面都能写成单一坐标常数面 $\xi = \xi_1$ 和 $\xi = \xi_2$（否则无法分离变量），内外椭球面必须**共焦**（共用同一个焦距 $f$）：
1. 外表面：已知 $a_2 = 40\text{ m}, b_2 = 4.5\text{ m} \implies f = 39.746069\text{ m}, \xi_2 = a_2 / f = 1.006389$；
2. 内表面：在舯部赤道处匹配真实钢壳厚度 $d = 0.04\text{ m}$，即 $b_1 = b_2 - d = 4.46\text{ m}$，由共焦关系唯一确定内长半轴：
   $$a_1 = \sqrt{f^2 + b_1^2} = 39.995520\text{ m}, \qquad \xi_1 = a_1 / f = 1.006276$$

> **深入思考（解析模型与工程等厚壳体的微妙差异）**：  
> 注意看艏艉极点处的轴向壳厚：$d_{\text{pole}} = a_2 - a_1 = 0.00448\text{ m} \approx \dfrac{b_2}{a_2} d$，比赤道厚度 $0.04\text{ m}$ 薄！因此，严格共焦解析模型描述的是“赤道厚 $40\text{ mm}$、向两端渐薄”的共焦壳；而实际潜艇耐压壳接近等厚 $40\text{ mm}$。在本项目中，我们同时用 **三维共焦实体有限元** 和 **等厚 $40\text{ mm}$ 磁屏蔽薄层有限元** 与解析解对比，就能把“数值网格离散误差”与“共焦几何物理差异”彻底剥离开来！

### 2.3 纵向磁化（$m=0$）与横向磁化（$m=1$）两个 $4\times 4$ 方程组

由于拉普拉斯方程是线性的，我们可以分别求解纵向外场 $B_{0x}$ 和横向外场 $B_{0y}, B_{0z}$，再将结果线性叠加。均匀外场的磁位只含有 $n = 1$ 阶角向谐波，因此根据勒让德函数正交性，高阶项系数全部严格为零！

#### （1）纵向磁化（$m = 0$，外场沿 $x$ 轴）
外场磁位 $\Phi_{0,x} = -H_{0x} x = -H_{0x} f \xi \eta$。角向因子为 $P_1(\eta) = \eta$，径向基函数为：
- 第一类勒让德函数（在焦点连线 $\xi=1$ 处有限）：$P_1(\xi) = \xi, \quad P_1'(\xi) = 1$
- 第二类勒让德函数（在 $\xi \to \infty$ 处以 $1/(3\xi^2)$ 衰减为零）：
  $$Q_1(\xi) = \frac{\xi}{2}\ln\frac{\xi+1}{\xi-1} - 1, \qquad Q_1'(\xi) = \frac{1}{2}\ln\frac{\xi+1}{\xi-1} - \frac{\xi}{\xi^2-1}$$

三区域径向函数设为：
- 艇内空腔（$1 \le \xi < \xi_1$）：$u_x^{(1)}(\xi) = A_0 P_1(\xi)$
- 铁磁壳壁（$\xi_1 \le \xi \le \xi_2$）：$u_x^{(2)}(\xi) = B_0 P_1(\xi) + C_0 Q_1(\xi)$
- 艇外海水（$\xi > \xi_2$）：$u_x^{(3)}(\xi) = -H_{0x} f P_1(\xi) + D_0 Q_1(\xi)$

在 $\xi = \xi_1$ 与 $\xi = \xi_2$ 两个界面上施加 **磁位连续（切向 $H_t$ 连续）** 与 **法向磁通密度 $\mu \frac{1}{h_\xi}\frac{\partial \Phi}{\partial \xi}$ 连续**（两侧公共因子 $h_\xi$ 与 $\eta$ 约去），直接得到 $4 \times 4$ 线性方程组：

$$\begin{bmatrix}
P_1(\xi_1) & -P_1(\xi_1) & -Q_1(\xi_1) & 0 \\
P_1'(\xi_1) & -\mu_r P_1'(\xi_1) & -\mu_r Q_1'(\xi_1) & 0 \\
0 & P_1(\xi_2) & Q_1(\xi_2) & -Q_1(\xi_2) \\
0 & \mu_r P_1'(\xi_2) & \mu_r Q_1'(\xi_2) & -Q_1'(\xi_2)
\end{bmatrix}
\begin{bmatrix} A_0 \\ B_0 \\ C_0 \\ D_0 \end{bmatrix}
=
\begin{bmatrix} 0 \\ 0 \\ -H_{0x} f P_1(\xi_2) \\ -H_{0x} f P_1'(\xi_2) \end{bmatrix}$$

#### （2）横向磁化（$m = 1$，外场沿 $y$ 或 $z$ 轴）
外场磁位 $\Phi_{0,y} = -H_{0y} y = -H_{0y} f \sqrt{\xi^2 - 1}\sqrt{1 - \eta^2}\cos\varphi$。径向基函数换成 $m=1$ 阶连带勒让德对：
- $p_{11}(\xi) = \sqrt{\xi^2 - 1}, \qquad p_{11}'(\xi) = \dfrac{\xi}{\sqrt{\xi^2 - 1}}$
- $q_{11}(\xi) = \sqrt{\xi^2 - 1}\,Q_1'(\xi), \qquad q_{11}'(\xi) = \dfrac{2Q_1(\xi) - \xi Q_1'(\xi)}{\sqrt{\xi^2 - 1}}$

把上面 $4\times 4$ 矩阵中的 $(P_1, Q_1)$ 对应替换为 $(p_{11}, q_{11})$，立刻解出横向外部感应系数 $D_{1y}, D_{1z}$！

### 2.4 消除 $x$ 轴极点奇异性的无奇点梯度算法（对应 `src/analytical/spheroidal_shell.py`）

传统教材直接在 $(\xi, \eta, \varphi)$ 球面/椭球正交基下求偏导，遇到 $x$ 轴延长线（$y=z=0 \implies |\eta|=1$）时，拉梅系数 $h_\varphi = f\sqrt{(\xi^2-1)(1-\eta^2)} = 0$ 会出现 $0/0$ 除零奇点！

我们在代码 `spheroidal_shell.py` 中利用恒等式 $\eta = \dfrac{x}{f\xi}$ 与 $\sqrt{1-\eta^2}\cos\varphi = \dfrac{y}{f\sqrt{\xi^2-1}}$，将艇外感应磁位改写为纯直角-径向光滑函数：

$$\Phi_{\text{ind}}(x, y, z) = D_0 \underbrace{\frac{Q_1(\xi)}{f\xi}}_{F_L(\xi)} x + \underbrace{\frac{Q_1'(\xi)}{f}}_{F_T(\xi)} \left(D_{1y} y + D_{1z} z\right)$$

在艇外任意位置 $\xi(x,y,z) \ge \xi_2 > 1$，$F_L(\xi)$ 与 $F_T(\xi)$ 均无穷次可微（$C^\infty$），直接利用链式法则对 $(x,y,z)$ 求梯度，完全消除了三角函数与极点奇异性！

---

## 第三讲：有限元数值方法核心原理——约化场公式与高磁导率薄壳降维

### 3.1 约化标量磁位的三维变分弱形式

将 $\mathbf{H} = \mathbf{H}_0(\mathbf{r}) - \nabla\phi(\mathbf{r})$ 代入 $\nabla \cdot (\mu \mathbf{H}) = 0$，由于背景场本身无散（$\nabla \cdot (\mu_0 \mathbf{H}_0) = 0$），两边同除以 $\mu_0$ 得偏微分方程：

$$\nabla \cdot \left(\mu_r(\mathbf{r}) \nabla \phi\right) = \nabla \cdot \left[\left(\mu_r(\mathbf{r}) - 1\right)\mathbf{H}_0(\mathbf{r})\right]$$

乘以任意检验函数 $w \in H_0^1(\Omega)$ 并运用分部积分（高斯散度定理），会自动把界面上的法向磁通跃变自然融合到积分中，得到**三维约化磁位有限元弱形式**：

$$\int_{\Omega} \mu_r(\mathbf{r}) \nabla\phi \cdot \nabla w\,\mathrm{d}V = \int_{\Omega_{\text{ferro}}} (\mu_r - 1)\mathbf{H}_0(\mathbf{r}) \cdot \nabla w\,\mathrm{d}V$$

> **关键亮点**：
> 1. 右端源项积分**仅在铁磁材料域 $\Omega_{\text{ferro}}$（$\mu_r > 1$）非零**！广阔的外部海水域与内部舱室空腔（$\mu_r = 1$）右端项全为 0。
> 2. 外背景场 $\mathbf{H}_0(\mathbf{r})$ 不必是常数！当我们把三维矩形线圈阵列的毕奥-萨伐尔（Biot-Savart）非均匀磁场 $\mathbf{H}_{\text{coil}}(\mathbf{r})$ 代入右端积分时，无需改变左端刚度矩阵，就能直接仿真**地磁模拟线圈场均匀度对潜艇感应磁场的影响**！

### 3.2 高磁导率薄壳降维（磁屏蔽边界条件 Magnetic Shielding BC）

潜艇总长 $80\text{ m}$、壁厚仅 $0.04\text{ m}$，长厚比达 $2000:1$。如果在壳壁厚度内强行剖分三维四面体网格：
- 要么为了保证单元形状正交而生成数千万个微型四面体；
- 要么使用高纵横比扁平单元，导致刚度矩阵条件数高达 $10^8$（必须借助不完全 LU 分解预条件器才能收敛）。

**降维思想**：对于高磁导率薄壳（$\mu_r \gg 1, d_s \ll b_2$），磁通主要沿着壳体二维切平面导通。将壳壁体积分沿法向厚度 $d_s$ 积分压缩到二维曲面 $\Gamma_s$ 上，得到曲面三角形切向梯度弱形式：

$$\int_{\Omega} \nabla\phi \cdot \nabla w\,\mathrm{d}V + \int_{\Gamma_s} (\mu_r - 1) d_s (\nabla_t \phi \cdot \nabla_t w)\,\mathrm{d}S = \int_{\Gamma_s} (\mu_r - 1) d_s (\mathbf{H}_0 \cdot \nabla_t w)\,\mathrm{d}S$$

其中 $\nabla_t$ 是壳面切向梯度算子。这正是 **COMSOL `mfnc` 接口中“磁屏蔽（Magnetic Shielding）”边界条件** 以及本项目 `src/numerical/fem3d_solver.py` 中 `mode="shielding_bc"` 的精确数学内核！

---

## 第四讲：COMSOL Multiphysics 建模手把手实战教程（GUI + Java 自动化）

本节提供在 COMSOL Multiphysics 5.6 / 6.x 中从零建立潜艇空间磁场模型并导出对比数据的完整点击步骤。

### 4.1 方式一：图形界面（GUI）七步建模法

#### 第一步：新建三维无电流静磁场模型
1. 打开 COMSOL -> **模型向导 (Model Wizard)** -> 选择 **三维 (3D)**；
2. 展开 **AC/DC -> 磁场，无电流 (Magnetic Fields, No Currents, `mfnc`)** -> 点击 **添加**；
3. 点击 **研究 (Study)** -> 选择 **稳态 (Stationary)** -> 点击 **完成**。

#### 第二步：录入统一全局参数
在模型开发器顶部右键 **全局定义 -> 参数 1**，按表填入（与仓库 `configs/default_params.yaml` 完全一致）：

| 名称 | 表达式 | 描述 |
| :--- | :--- | :--- |
| `a2` | `40[m]` | 潜艇外椭球半长轴 |
| `b2` | `4.5[m]` | 潜艇外椭球半短轴 |
| `d_shell` | `0.04[m]` | 耐压壳体厚度 |
| `mu_r_hull` | `200` | 铁磁钢壳相对磁导率 |
| `B0_tot` | `50000[nT]` | 地磁场总强度 |
| `I_inc` | `45[deg]` | 地磁倾角 |
| `psi_head` | `45[deg]` | 航向角（`0[deg]` 正北，`45[deg]` 东北斜航） |
| `Bx0` | `B0_tot*cos(I_inc)*cos(psi_head)` | 船体系纵向背景场 |
| `By0` | `-B0_tot*cos(I_inc)*sin(psi_head)` | 船体系横向背景场 |
| `Bz0` | `B0_tot*sin(I_inc)` | 船体系垂向背景场 |

#### 第三步：构建几何与无限元截断域
1. **外部水域与无限元球壳**：右键 `几何 1` -> **球体 (Sphere)**，半径设为 `140[m]`，展开 **层 (Layers)** 填入 `20[m]`（外层 `120~140 m` 球壳作为无限元域）。
2. **潜艇椭球面**：右键 `几何 1` -> **椭球 (Ellipsoid)**，`a-半轴` 填 `a2`，`b-半轴` 填 `b2`，`c-半轴` 填 `b2`。
   - *（进阶：若做共焦三维实体薄壳对比，再建一个内椭球 `a1=39.99552[m], b1=4.46[m], c1=4.46[m]`；若做指挥台围壳扩展，再建一个长方体 `宽9[m]、深2.7[m]、高3.5[m]`，中心位于 `(10.5[m], 0, -6.0[m])` 并与椭球求并集。）*
3. 点击 **构建所有对象**。
4. 右键 `组件 1 -> 定义` -> **无限元域 (Infinite Element Domain)**，选中最外层 `120~140 m` 的 8 个球壳扇区，坐标类型切换为 **球坐标 (Spherical)**。

#### 第四步：材料属性设置
右键 `材料 -> 空材料`，作用域选 **所有域**，在相对磁导率填入 `1`（代表海水/空气及艇内空腔）。

#### 第五步：设置约化场与磁屏蔽薄壳边界（最关键一步！）
1. 单击 **磁场，无电流 (`mfnc`)** 主节点：
   - 将 **背景磁场** 从“求解全尺度的场”切换为 **求解约化场 (Solve for reduced field)**；
   - 在背景磁通密度 $\mathbf{B}_b$ 三分量依次填入 `Bx0`、`By0`、`Bz0`。
2. 右键 `mfnc` -> **磁屏蔽 (Magnetic Shielding)**（边界条件）：
   - 在视图中选中潜艇椭球体的全部外表面（8 个曲面分块）；
   - **表面厚度** $d_s$ 填入 `d_shell`；
   - **相对磁导率** 选择“用户定义”，填入 `mu_r_hull`。
3. 右键 `mfnc` -> 点级别 -> **零磁标量位 (Zero Magnetic Scalar Potential)**，任选最外球面上的 1 个顶点以固定标量位参考零点。

#### 第六步：网格加密策略
1. 右键 `网格 1` -> 添加 **自由三角形网格**（仅选潜艇椭球表面），为其添加 **大小 (Size)** 子节点，最大单元大小设为 `0.8[m]`（保证高曲率艏艉光滑离散）；
2. 右键 `网格 1` -> 添加 **自由四面体网格**（应用于剩余所有三维域），常规大小选“较细化”，对无限元层可使用扫掠网格（Swept）；点击 **全部构建**。

#### 第七步：稳态求解与标准化 CSV 导出
1. 点击 `研究 1 -> 计算`；
2. 右键 `结果 -> 数据集 -> 三维截线 (Cut Line 3D)`，起点设为 `(-80, 0, 9)`，终点设为 `(80, 0, 9)`；
3. 右键 `结果 -> 导出 -> 数据`，数据集选该三维截线，添加三个导出表达式（直接导出单位为 `nT` 的约化感应磁异常！）：
   - `(mfnc.Bx - Bx0)*1e9`（或直接用约化场变量 `(mfnc.Bx - mfnc.Bb_x)*1e9`）
   - `(mfnc.By - By0)*1e9`
   - `(mfnc.Bz - Bz0)*1e9`
4. 将导出表头整理为 `x_m,y_m,z_m,dBx_nT,dBy_nT,dBz_nT` 存入 `simulation/exported_data/`，即可直接调用本项目 Python 评估脚本与解析解自动生成误差报告！

### 4.2 方式二：使用仓库内置 Java API 脚本一键生成模型

仓库已在 `simulation/comsol/BuildSubmarineMagneticModel.java` 中编写好完整的 COMSOL Java API 自动化建模源码。在装有 COMSOL 的电脑终端中执行：

```bash
# 1. 编译 Java 模型脚本为 COMSOL .class 文件
comsolcompile simulation/comsol/BuildSubmarineMagneticModel.java

# 2. 直接在 COMSOL 桌面端打开（File -> Open 选择生成的 .class 文件），或命令行批处理运行：
comsol batch -inputfile simulation/comsol/BuildSubmarineMagneticModel.class -outputfile simulation/comsol/submarine_baseline.mph
```

---

## 第五讲：Python 代码库实操演练、二次开发与常见问题排查

### 5.1 核心模块导读

| 模块路径 | 功能职责 | 核心类 / 函数 |
| :--- | :--- | :--- |
| `configs/default_params.yaml` | 统一物理几何参数真源 | 修改此文件即可全局改变艇长、磁导率、航向角 |
| `src/geomagnetic.py` | 地磁环境与潜艇欧拉姿态旋转 | `background_field_in_ship_frame()` |
| `src/analytical/spherical_shell.py` | 均匀球壳退化严格解析解 | `SphericalShellSolver.solve_induced_field()` |
| `src/analytical/spheroidal_shell.py` | 共焦长旋转椭球壳严格解析解 | `ConfocalSpheroidalShellSolver.solve_induced_field()` |
| `src/numerical/fem3d_solver.py` | 三维约化磁位有限元求解器（实体薄壳 / 磁屏蔽边界 / 围壳） | `ReducedPotentialFEM3DSolver.solve()` |
| `src/numerical/coil_simulator.py` | 三维矩形地磁模拟线圈阵列（Biot-Savart 定律） | `TriAxialCoilFacility.evaluate_background_field()` |
| `src/evaluation/metrics.py` | RMSE、最大误差与相对 $L_2$ 误差计算 | `compare_magnetic_fields()` |
| `scripts/run_all_experiments.py` | 一键复现全套 6 组实验、7 份 CSV 与 8 幅高清论文图 | `python scripts/run_pipeline.py --mode all` |

### 5.2 三条命令完整复现项目

```bash
# 1. 安装依赖
pip install -r requirements.txt

# 2. 运行全部数学物理验证与有限元交叉测试（9 项自动化测试）
pytest tests/ -v

# 3. 一键运行全部 6 组实验并重新生成 CSV 数据与 8 幅 300-DPI 论文图表
python scripts/run_pipeline.py --mode all
```

### 5.3 动手实验练习（推荐课堂/小组拓展）

1. **练习 1（观测磁屏蔽效应）**：调用 `ConfocalSpheroidalShellSolver.solve_induced_field([[0, 0, 0]], b0)` 计算潜艇**舱室内部中心点**的磁异常 $\Delta\mathbf{B}$，加回 $\mathbf{B}_0$ 得到舱内总磁场，观察当 $\mu_r$ 从 `200` 增大到 `2000` 时舱内磁屏蔽效率的变化！
2. **练习 2（探测深度设计）**：修改 `configs/default_params.yaml` 中的观测深度 `z`，验证为什么水下磁探传感器距离潜艇超过 $1.5$ 倍半艇长（$z > 60\text{ m}$）后，复杂的椭球壳磁场几乎退化为一个简单的点磁偶极子（按 $1/r^3$ 衰减）。
3. **练习 3（消磁站线圈尺寸优化）**：在 `scripts/run_all_experiments.py` 实验 6 中调整 `TriAxialCoilFacility` 的 `scale_factor`，观察线圈尺寸增大 $20\%$ 时建设成本（体积 $\propto \kappa^3$）与感应场测量精度提升之间的工程效费比权衡。

### 5.4 常见问题排查（FAQ）

- **Q1：COMSOL 中导出的磁场数值与解析解相差 $50\,000\text{ nT}$ 左右？**  
  **排查**：说明导出的是**总磁通密度** $\mathbf{B}$ 而非**感应磁异常** $\Delta\mathbf{B} = \mathbf{B} - \mathbf{B}_b$，或单位未乘 `1e9`（特斯拉 $\text{T}$ 转纳特 $\text{nT}$）。
- **Q2：正北航向（$\psi = 0^\circ$）下为什么龙骨正下方测线（$y = 0$）的横向分量 $\Delta B_y$ 恒等于 0？**  
  **排查**：这是严格的镜面对称物理规律！当潜艇朝正北且磁偏角 $D=0^\circ$ 时，外磁场完全处于 $x$-$z$ 纵向对称面内，由对称性可知 $y=0$ 平面上不可能产生横向分量 $\Delta B_y$。若要测试横向磁化，请将航向角设为 $\psi = 45^\circ$ 或 $\psi = 90^\circ$。
- **Q3：三维实体薄壳有限元迭代求解器收敛缓慢怎么办？**  
  **排查**：薄壳厚度方向极薄导致刚度矩阵条件数极高。在 COMSOL 中建议优先使用 **直接求解器（MUMPS / PARDISO）** 或改用 **磁屏蔽（Magnetic Shielding）薄层边界条件**；在 Python `fem3d_solver.py` 中已自动启用不完全 LU 分解（`spilu`）预条件器解决此问题。
