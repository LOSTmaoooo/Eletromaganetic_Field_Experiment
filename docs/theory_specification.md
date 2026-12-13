# 理论建模规范：共焦长旋转椭球壳地磁感应解析模型

本文档统一规定课题阶段 2 解析推导与阶段 3 有限元建模所遵循的坐标系、几何约束与电磁场边值方程，确保理论与仿真严格对齐。

---

## 1. 坐标系约定

### 1.1 地理北东地坐标系（NED）与船体固连坐标系
- **地理坐标系** $(X_g, Y_g, Z_g)$：$X_g$ 指向地理正北，$Y_g$ 指向地理正东，$Z_g$ 垂直向下。设当地地磁场总强度为 $B_0$，磁倾角为 $I$，磁偏角为 $D$，则背景地磁场矢量为：
  $$\mathbf{B}_{0,\text{NED}} = B_0 \begin{bmatrix} \cos I \cos D \\ \cos I \sin D \\ \sin I \end{bmatrix}$$
- **潜艇固连坐标系** $(x, y, z)$：原点 $O$ 位于椭球壳几何中心，$x$ 轴沿长轴指向艇艏，$y$ 轴指向右舷，$z$ 轴指向龙骨正下方。通过航向角 $\psi$、纵倾角 $\theta$、横摇角 $\phi$ 的正交旋转矩阵 $\mathbf{R}$ 将背景场投影至艇体三轴：
  $$\mathbf{B}_{0,\text{ship}} = (B_{0x}, B_{0y}, B_{0z})^{\mathsf{T}} = \mathbf{R}(\psi, \theta, \phi)\,\mathbf{B}_{0,\text{NED}}$$

### 1.2 长旋转椭球坐标系 $(\xi, \eta, \varphi)$
以 $x$ 轴为旋转对称长轴，设半焦距 $f = \sqrt{a_2^2 - b_2^2}$，引入长椭球坐标 $(\xi, \eta, \varphi)$：
$$\begin{cases}
x = f\,\xi\,\eta \\
y = f\sqrt{(\xi^2 - 1)(1 - \eta^2)}\cos\varphi \\
z = f\sqrt{(\xi^2 - 1)(1 - \eta^2)}\sin\varphi
\end{cases}$$
其中径向坐标 $\xi \in [1, +\infty)$，角向坐标 $\eta \in [-1, 1]$，方位角 $\varphi \in [0, 2\pi)$。

对应的拉梅系数（度规因子）为：
$$h_\xi = f\sqrt{\frac{\xi^2 - \eta^2}{\xi^2 - 1}}, \quad h_\eta = f\sqrt{\frac{\xi^2 - \eta^2}{1 - \eta^2}}, \quad h_\varphi = f\sqrt{(\xi^2 - 1)(1 - \eta^2)}$$

---

## 2. 共焦椭球壳几何与厚度特性

为使拉普拉斯方程在壳体内外表面同时可分离变量，内外表面必须为**共焦长旋转椭球面**（共用焦距 $f$）：
- 外表面 $\xi = \xi_2 = a_2 / f$，长短半轴分别为 $(a_2, b_2)$；
- 内表面 $\xi = \xi_1 = a_1 / f$，以赤道处（$\eta = 0$）壳体厚度 $d$ 为基准确定内短半轴 $b_1 = b_2 - d$，则共焦内长半轴为：
  $$a_1 = \sqrt{f^2 + b_1^2}$$

> **重要物理讨论点（阶段 4 论文亮点）**：共焦椭球壳在艏艉极点处（$|\eta|=1$）的轴向厚度 $d_{\text{pole}} = a_2 - a_1 \approx \frac{b_2}{a_2} d$ 小于赤道厚度 $d$。在 COMSOL 中分别建立“严格共焦实体壳”与“等厚磁屏蔽薄壳”，即可定量分离数值离散误差与几何等厚近似误差！

---

## 3. 静磁标量位边值问题

无传导电流静磁区域满足 $\mathbf{H} = -\nabla \Phi$ 及拉普拉斯方程 $\nabla^2 \Phi = 0$。将全空间划分为三个区域：
1. **区域 I（艇内空腔，$1 \le \xi < \xi_1$，$\mu = \mu_0$）**：标量磁位 $\Phi^{(1)}$ 在焦点连线 $\xi = 1$ 处有界（仅含第一类勒让德函数 $P_n^m(\xi)$）；
2. **区域 II（铁磁壳层，$\xi_1 \le \xi \le \xi_2$，$\mu = \mu_0 \mu_r$）**：标量磁位 $\Phi^{(2)}$ 同时含第一类与第二类勒让德函数 $P_n^m(\xi), Q_n^m(\xi)$；
3. **区域 III（艇外空间，$\xi > \xi_2$，$\mu = \mu_0$）**：$\Phi^{(3)} = \Phi_0 + \Phi_{\text{ind}}$，其中外加均匀场磁位 $\Phi_0 = -\mathbf{H}_0 \cdot \mathbf{r}$，感应磁位 $\Phi_{\text{ind}}$ 在 $\xi \to \infty$ 时趋于零（仅含第二类勒让德函数 $Q_n^m(\xi)$）。

由于均匀外磁场仅激发 $n = 1$ 阶谐波分量，利用线性叠加原理将其拆分为**纵向磁化（$m=0$，外场 $H_{0x}$）**与**横向磁化（$m=1$，外场 $H_{0y}, H_{0z}$）**两个独立的 $4 \times 4$ 线性边值方程组：

### 边界连续性条件（在 $\xi = \xi_1$ 与 $\xi = \xi_2$ 处）
$$\begin{cases}
\Phi^{(k)}(\xi_i, \eta, \varphi) = \Phi^{(k+1)}(\xi_i, \eta, \varphi) & (\text{切向磁场连续}) \\
\mu_k \left.\dfrac{\partial \Phi^{(k)}}{\partial \xi}\right|_{\xi=\xi_i} = \mu_{k+1} \left.\dfrac{\partial \Phi^{(k+1)}}{\partial \xi}\right|_{\xi=\xi_i} & (\text{法向磁通密度连续})
\end{cases}$$

求得艇外感应磁位系数后，通过正交曲线坐标梯度公式计算 $(\Delta B_\xi, \Delta B_\eta, \Delta B_\varphi)$，再投影回船体直角坐标系即可获得空间任意观测点的 $(\Delta B_x, \Delta B_y, \Delta B_z)$。
