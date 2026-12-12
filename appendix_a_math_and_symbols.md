# 附录 A：全书统一符号表、矩阵维度规范与常用恒等式

> 导航： [18.3 全书收束](./vol5_unified_extensions/ch18_calibration_evaluation_and_outlook/03_unified_synthesis_and_open_problems.md) | [全书目录](./README.md) | [附录 B：两级论文主线与延伸路标](./appendix_b_backbone_papers.md)

五卷 18 章 59 节共用本附录定义的坐标系、李群流形算子、滤波与因子图变量以及地图特征记号，以保证各章的数学语言一致。阅读任意一节时若需要核对维度或导数恒等式，可回查此处。

---

## 一、坐标系与物理量记号（A.1）

本节约定全书使用的坐标系、刚体变换方向与状态分量记号。

| 符号 | 维度 / 集合 | 含义与约定 |
|---|---|---|
| $W$ | — | 惯性对齐的世界系（重力方向沿 $-z_W$，标定或已知 $g_W \in \mathbb{R}^3$） |
| $I, L, C$ | — | 载体/IMU 系、激光雷达系、相机光学中心系 |
| $T_{AB} = (R_{AB}, t_{AB})$ | $\mathrm{SE}(3)$ | 将 $B$ 系点变到 $A$ 系的刚体变换：$p_A = R_{AB}\,p_B + t_{AB}$ |
| $T_{IL}, T_{CL}$ | $\mathrm{SE}(3)$ | LiDAR 到 IMU、LiDAR 到相机的固定或在线微调外参 |
| $\Delta t$ | $\mathbb{R}$ | 传感器之间相对于参考时钟的时间同步偏移（单位：$\mathrm{s}$） |
| $X_i = T_{WI_i} = (R_i, p_i)$ | $\mathrm{SE}(3)$ | 第 $i$ 帧载体在世界系下的旋转姿态与位置 |
| $v_i,\; b_{g,i},\; b_{a,i}$ | $\mathbb{R}^3$ | 第 $i$ 帧载体速度、陀螺仪零偏与加速度计零偏 |
| $p, q$ | $\mathbb{R}^3$ | 三维扫描点与地图参考目标点（或体素内平面质心） |
| $n$ | $\mathbb{S}^2 \subset \mathbb{R}^3$ | 单位法向量（$\|n\|_2 = 1$），定向时指向传感器视线一侧 |
| $K_C$ | $\mathbb{R}^{3\times 3}$ | 相机内参矩阵 |
| $u = (u_x, u_y)^\top$ | $\mathbb{R}^2$ | 图像像素坐标 |
| $\mathcal{X},\; \mathcal{M}$ | 流形空间 | 待估状态全集（可含位姿、速度、零偏、物体位姿或标定参数）与地图全集 |

以上记号确定了状态与观测所在的坐标系。下一节规定在这些状态上做扰动和求导时使用的算子。

---

## 二、李群、李代数与流形微积分规范（A.2）

位姿与姿态属于流形而非向量空间，本节给出全书统一使用的李群算子、扰动约定与常用求导恒等式。

| 算子 / 记号 | 维度与定义 | 物理意义与注意事项 |
|---|---|---|
| $[\omega]_\times$ 或 $\omega^\wedge$ | $\mathbb{R}^3 \to \mathfrak{so}(3) \subset \mathbb{R}^{3\times 3}$ | 反对称矩阵：$[\omega]_\times v = \omega \times v$；满足 $[\omega]_\times^\top = -[\omega]_\times$ |
| $\vee$（Vee） | $\mathfrak{so}(3) \to \mathbb{R}^3$ | 反对称算子的逆操作，$(\omega^\wedge)^\vee = \omega$ |
| $\xi = [\rho^\top, \phi^\top]^\top$ | $\mathbb{R}^6$ | $\mathfrak{se}(3)$ 向量，平移前段 $\rho \in \mathbb{R}^3$、旋转后段 $\phi \in \mathbb{R}^3$ |
| $\exp(\phi^\wedge)$ | $\mathbb{R}^3 \to \mathrm{SO}(3)$ | 罗德里格斯公式：$I + \sin\theta\,\hat{\phi}^\wedge + (1-\cos\theta)(\hat{\phi}^\wedge)^2$，$\theta=\|\phi\|_2$ |
| $\log(R)^\vee$ | $\mathrm{SO}(3) \to \mathbb{R}^3$ | 旋转矩阵的对数映射（轴角向量），需在 $\theta \to 0$ 用泰勒展开、$\theta \to \pi$ 防除零 |
| $J_r(\phi),\; J_l(\phi)$ | $\mathbb{R}^{3\times 3}$ | 右雅可比与左雅可比；$J_l(\phi) = J_r(-\phi) = J_r(\phi)^\top$ |
| $\delta\phi \in \mathbb{R}^3,\; \delta\xi \in \mathbb{R}^6$ | 切空间向量 | 默认采用**右扰动**局部增量：$R \boxplus \delta\phi = R\exp(\delta\phi^\wedge)$ |
| $X_1 \boxminus X_2$ | $\mathrm{SE}(3) \times \mathrm{SE}(3) \to \mathbb{R}^6$ | 广义差：把两状态之差拉回右侧或参考切空间 |
| $\mathrm{Ad}_T$ | $\mathbb{R}^{6\times 6}$ | $\mathrm{SE}(3)$ 伴随矩阵，把右扰动搬运为左扰动：$T\exp(\delta\xi^\wedge) = \exp((\mathrm{Ad}_T\delta\xi)^\wedge)T$ |

### 1. 常用李群求导恒等式（右扰动约定）

1. **罗德里格斯右雅可比及其逆**（记 $\theta=\|\phi\|_2$，$\theta \neq 0$）：

   $$J_r(\phi) = I - \frac{1-\cos\theta}{\theta^2}\phi^\wedge + \frac{\theta - \sin\theta}{\theta^3}(\phi^\wedge)^2$$

   $$J_r^{-1}(\phi) = I + \frac{1}{2}\phi^\wedge + \left(\frac{1}{\theta^2} - \frac{1+\cos\theta}{2\theta\sin\theta}\right)(\phi^\wedge)^2$$

   当 $\theta \to 0$ 时，$J_r(\phi) \approx I - \frac{1}{2}\phi^\wedge$，$J_r^{-1}(\phi) \approx I + \frac{1}{2}\phi^\wedge$。

2. **BCH 一阶切空间复合近似**：

   $$\log\!\left(\exp(\phi^\wedge)\exp(\delta\phi^\wedge)\right)^\vee \approx \phi + J_r^{-1}(\phi)\,\delta\phi$$

   $$\exp\!\left((\phi + \delta\phi)^\wedge\right) \approx \exp(\phi^\wedge)\exp\!\left((J_r(\phi)\,\delta\phi)^\wedge\right)$$

3. **旋转点变换对右扰动的导数**：若 $p_W = R\,p_I + t$，施加右扰动 $R \leftarrow R\exp(\delta\phi^\wedge)$ 与平动 $t \leftarrow t + R\,\delta t$（或者在世界系加 $\delta t_W$）：

   $$\frac{\partial (R\,p_I)}{\partial \delta\phi} = -R\,[p_I]_\times \in \mathbb{R}^{3\times 3}$$

   于是激光点到面残差 $r_k = n_k^\top (R\,p_k + t - q_k) \in \mathbb{R}$ 对右扰动 $[\delta t_W^\top, \delta\phi^\top]^\top$ 的行雅可比为：

   $$J_k = \begin{bmatrix} n_k^\top & -n_k^\top R\,[p_k]_\times \end{bmatrix} \in \mathbb{R}^{1\times 6}$$

4. **双位姿相对误差及其雅可比**：对于位姿图残差 $r_{ij} = \log\!\left(T_{ij}^{-1} X_i^{-1} X_j\right)^\vee$，利用 $\mathrm{Ad}$ 搬运与 $J_r^{-1}(r_{ij})$ 可写为：

   先按本附录 $[\rho,\phi]$ 排列，令 $X_k^+=X_k\exp(\delta\xi_k^\wedge)$，两端都施加完整的右扰动。记 $D=J_{r,\mathrm{SE}(3)}^{-1}(r_{ij})$，在对数映射光滑处有

   $$J_{X_j}=D,\qquad J_{X_i}=-D\,\mathrm{Ad}_{X_j^{-1}X_i}.$$

   若优化器采用 §2.4 的 $[\delta\phi_k,\delta p_{W,k}]$ 顺序，平移直接在世界系相加，先将增量映成 $[R_k^\top\delta p_{W,k},\delta\phi_k]$，再乘上式的雅可比。若同时交换残差分量的排列，残差、雅可比行及协方差行列须同步换序。

以上恒等式给出了残差对流形状态的导数。下一节统一把这些导数组装进优化器时用到的矩阵与统计量记号。

---

## 三、统一目标函数、优化器与统计量记号（A.3）

本节列出统一目标函数中的残差、权重、信息矩阵等记号，以及跨章节反复使用的两个代数工具。

| 符号 | 维度 | 含义 |
|---|---|---|
| $r_{ik}(\mathcal{X}, \mathcal{M})$ | $\mathbb{R}^{d}$ | 第 $i$ 帧、第 $k$ 条观测在当前状态与地图下的预测误差残差 |
| $\Sigma_{ik},\; W_{ik}$ | $\mathbb{R}^{d\times d}$ | 观测协方差与信息权重矩阵（含鲁棒核重加权与先验风险折扣） |
| $\rho(\cdot)$ | $\mathbb{R}_{\ge 0} \to \mathbb{R}_{\ge 0}$ | 鲁棒核函数（L2 / Huber / Cauchy），对应 IRLS 权重 $w = \psi(e)/e$ |
| $J,\; H,\; g$ | 随问题维数 | 堆叠雅可比 $J$、海森近似/信息矩阵 $H = J^\top W J$、梯度 $g = J^\top W r$ |
| $\lambda D$ | $\mathbb{R}^{n\times n}$ | Levenberg-Marquardt 阻尼项，保证 $(H+\lambda D)\delta x = -g$ 正定有界 |
| $P,\; K$ | $\mathbb{R}^{n\times n},\; \mathbb{R}^{n\times m}$ | 滤波器先验/后验误差协方差与卡尔曼增益 |
| $M_c \in \mathbb{R}^{4\times 4}$ | 10 个独立标量 | 体素充分统计量：$N_c \in \mathbb{R}$，$v_c = \sum p \in \mathbb{R}^3$，$S_c = \sum pp^\top \in \mathbb{R}^{3\times 3}$（对称 6 元） |
| $A_c \in \mathbb{R}^{3\times 3}$ | 对称半正定 | 体素点云协方差矩阵 $\frac{1}{N_c}(S_c - \frac{1}{N_c}v_c v_c^\top)$，最小特征值 $\lambda_{\min}(A_c)$ 即平均点到最紧平面距离平方 |
| $\mathrm{NEES}$ | $\mathbb{R}_{\ge 0}$ | 归一化估计误差平方 $e^\top \Sigma^{-1} e$，理想校准的 $d$ 维无偏估计期望值为 $d$ |

### 1. 跨章节常用的两个代数工具：Woodbury 引理与 Schur 补

1. **Woodbury 矩阵求逆引理（第 4 章 ESIKF、第 9 章共享面消元）**：

   $$(P^{-1} + H^\top R^{-1} H)^{-1} H^\top R^{-1} = P H^\top (H P H^\top + R)^{-1}$$

   当观测维数 $m \gg n$（如每帧激光 $m=2000$ 点、状态 $n=18$ 维）时，左端把求逆复杂度从 $O(m^3)$ 降为 $O(n^3)$；反之当大平面的中间潜变量远少于点数时，同样把耦合稀疏块消成小矩阵。

2. **Schur 补边缘化与带宽衰减（第 5 章滑窗、第 11/17 章纹素协同）**：对分块对称法方程

   $$\begin{bmatrix} H_{mm} & H_{mr} \\ H_{rm} & H_{rr} \end{bmatrix} \begin{bmatrix} \delta x_m \\ \delta x_r \end{bmatrix} = \begin{bmatrix} -g_m \\ -g_r \end{bmatrix}$$

   消去内部或历史变量 $\delta x_m$ 后，保留变量 $\delta x_r$ 上的等效线性方程为：

   $$\underbrace{\left(H_{rr} - H_{rm} H_{mm}^{-1} H_{mr}\right)}_{H_{\text{prior}} \text{ 或 } H_{\text{eff}}}\,\delta x_r = -\left(g_r - H_{rm} H_{mm}^{-1} g_m\right)$$

   当多个独立帧共享一个一维未知潜变量（如表面灰度纹素 $g^*$）且该变量具有先验精度 $1$ 与单帧精度 $K$ 对等贡献时，单帧有效增益收缩为封闭形式 $\frac{K}{1+K}$。

Woodbury 引理用于把求逆降到小维数，Schur 补用于消去变量而保留其信息，正文中涉及降维求解与边缘化的推导都以这两个恒等式为基础。

> 导航： [18.3 全书收束](./vol5_unified_extensions/ch18_calibration_evaluation_and_outlook/03_unified_synthesis_and_open_problems.md) | [全书目录](./README.md) | [附录 B：两级论文主线与延伸路标](./appendix_b_backbone_papers.md)
