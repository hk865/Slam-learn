> 导航： [上一节：3.2 信息矩阵与几何退化](./02_information_matrix_and_degeneracy.md) | [全书目录](../../README.md) | [下一节：4.1 从两把尺子推出 KF](../ch04_kalman_filter_ladder/01_kf_essence_from_two_rulers.md)

# 3.3 面对外点：Huber/Cauchy 鲁棒核与迭代重加权最小二乘（IRLS）

在 3.1 节和 3.2 节中，我们讨论了二次最小二乘的性质：它等价于一张理想胡克弹簧网，信息矩阵 $H = J^\top W J$ 对称半正定，且残差越大拉力越大。然而，户外机器人的点云往往包含动态物体或错误的数据关联。

当激光击中飘过的树叶，或配准时将点匹配到错误的邻近平面时，该点的马氏残差 $e_i$ 会远超正常传感器噪声，形成**外点（Outlier）**。在纯二次代价下，外点会产生极大的拉力，足以压过周围正常的墙面点（内点），使整帧位姿估计产生明显偏移。本节将回答：如何通过鲁棒核函数限制或消除外点的拉力，并使用迭代重加权最小二乘在现有高斯-牛顿框架内高效求解。

---

## 一、二次代价的局限性：无限增长的拉力

把第 $i$ 条观测的白化（无量纲）残差范数记为：

$$
e_i(x) \triangleq \|r_i(x)\|_{\Sigma_i} = \sqrt{r_i(x)^\top \Sigma_i^{-1} r_i(x)} \ge 0,
\qquad
s_i(x) \triangleq e_i(x)^2 = r_i(x)^\top \Sigma_i^{-1} r_i(x).
$$

在标准高斯-牛顿法中，每条观测对总目标函数的贡献是 $\tilde{\rho}_{\mathrm{L2}}(e_i) = \frac{1}{2} e_i^2$。为了看清这条观测对状态施加了多大的拉力，我们对弹性势能 $\tilde{\rho}(e)$ 关于无量纲误差 $e$ 求一阶导数，工程与统计学中称之为**影响函数（Influence Function）**，记作 $\psi(e) \triangleq \frac{\mathrm{d}\tilde{\rho}(e)}{\mathrm{d}e}$：

$$
\text{对于 L2 平方代价：}\quad \tilde{\rho}_{\mathrm{L2}}(e) = \frac{1}{2} e^2 \quad \Longrightarrow \quad \psi_{\mathrm{L2}}(e) = e.
$$

对于 $\psi_{\mathrm{L2}}(e) = e$ 这条斜率为 $1$ 的直线，当一条误匹配带来 $e_i = 50$（相当于 $50\sigma$ 的外点）时，它对状态施加的拉力 $\psi(e_i) = 50$，是正常 $1\sigma$ 测量点的 $50$ 倍。与此同时，二次代价使该误匹配在信息矩阵 $H$ 中的权重与正常点相同，而在梯度 $g$ 中的拉力却没有上限。只要少量错误关联的树枝或灌木点距离目标平面较远，其线性增长的拉力就足以使整帧位姿偏离真值。

要抑制这种影响，可以改变弹簧在大伸长量下的力学特性：当伸长量 $e$ 超过正常误差阈值 $c$ 之后，要么令其进入“塑性屈服”，将拉力上限封顶（软限幅）；要么令其“断开”，在超过阈值后使拉力降为零（忽略外点）。

---

## 二、三种经典鲁棒核函数与它们的影响函数

在统一优化母式 $\min_{\mathcal{X},\mathcal{M}} \sum w_{ik}\rho(\|r_{ik}\|_{\Sigma_{ik}}^2)$ 中，为了与全书平方参数形式 $s = e^2$ 对齐，我们记 $\tilde{\rho}(e) = \frac{1}{2}\rho(e^2)$，两者完全等价。下面从物理弹簧特性推出最常用的三种 M-估计鲁棒核函数（均取阈值参数 $c > 0$，例如 $c = 1.345$ 或卡方门限对应的标准差倍数）。

### 1. Huber 核：屈服封顶的“安全弹簧”

Huber 核在误差较小时（$|e| \le c$）完全保持二次弹簧行为，保证在零点附近光滑、强凸、收敛快；一旦 $|e| > c$，势能从抛物线平滑过渡为直线（L1 绝对值增长）：

$$
\tilde{\rho}_{\mathrm{Huber}}(e) =
\begin{cases}
\dfrac{1}{2} e^2, & |e| \le c, \\[6pt]
c\left(|e| - \dfrac{1}{2} c\right), & |e| > c.
\end{cases}
$$

对 $e$ 求导，得到其影响函数 $\psi_{\mathrm{Huber}}(e)$：

$$
\psi_{\mathrm{Huber}}(e) =
\begin{cases}
e, & |e| \le c, \\
c \cdot \operatorname{sign}(e), & |e| > c.
\end{cases}
$$

**无论外点偏离了 $10\sigma$ 还是 $1000\sigma$，它能施加的最大拉力均被限制在 $c$ 以内。** 这相当于给弹簧串联了一个限力滑块；但需注意它并未完全断开，若场景中存在大量方向一致的外点，这些恒定拉力叠加后仍可能拖动估计结果。

### 2. Cauchy（Lorentzian）核：越拉越软、最终泄力的弹簧

如果我们希望严重外点不只是封顶，而是偏离得越远、拉力反而主动衰减回零，就需要非凸的抑制型核函数。最典型的是 Cauchy 核：

$$
\tilde{\rho}_{\mathrm{Cauchy}}(e) = \frac{c^2}{2} \ln\!\left(1 + \left(\frac{e}{c}\right)^2\right),
\qquad
\text{对应平方形式 }\rho_{\mathrm{Cauchy}}(s) = c^2 \ln\!\left(1 + \frac{s}{c^2}\right).
$$

对 $e$ 求导，得到它先升后降的“钟形”影响函数：

$$
\psi_{\mathrm{Cauchy}}(e) = \frac{e}{1 + (e/c)^2}.
$$

当 $|e| \ll c$ 时，分母接近 $1$，$\psi(e) \approx e$，行为与正常二次弹簧一致；在 $|e| = c$ 处拉力达到峰值 $\frac{c}{2}$；当 $|e| \to \infty$ 时，分母随平方增大，拉力按 $\psi(e) \propto 1/e \to 0$ 衰减。因此，偏差极大的外点对梯度的贡献会自动趋近于零，且目标函数处处连续可微，在激光与视觉前端中应用广泛。

### 3. Tukey 双权重（Biweight）核：超限截断的保险丝

有些场合下，不希望保留缓慢衰减的尾部——只要误差越过硬边界 $c$，就希望这根弹簧完全断开，对梯度和海森矩阵的贡献严格为零。这就是 Tukey 双权重核：

$$
\tilde{\rho}_{\mathrm{Tukey}}(e) =
\begin{cases}
\dfrac{c^2}{6}\left[1 - \left(1 - \left(\dfrac{e}{c}\right)^2\right)^3\right], & |e| \le c, \\[8pt]
\dfrac{c^2}{6}, & |e| > c.
\end{cases}
$$

对 $e$ 求导，得到它的硬截断影响函数：

$$
\psi_{\mathrm{Tukey}}(e) =
\begin{cases}
e \left(1 - \left(\dfrac{e}{c}\right)^2\right)^2, & |e| \le c, \\[4pt]
0, & |e| > c.
\end{cases}
$$

一旦 $|e| > c$，影响函数直接置零，$\psi_{\mathrm{Tukey}}(e) \equiv 0$。但硬截断也存在风险：**若迭代初期位姿初值偏差较大，正常墙面点的初始误差也可能超过 $c$，Tukey 核会将这些内点全部截断，导致优化难以收敛。** 因此工程上通常先用 Huber 核或较大阈值迭代数轮后再收紧，或结合渐进非凸（GNC）策略由宽到窄逐步退火。

---

## 三、等价变形：迭代重加权最小二乘（IRLS）

面对上述对数函数 $\ln(1 + e^2/c^2)$、分段函数或三次截断形式，一个自然的问题是：3.1 节推导的高斯-牛顿法方程 $H\delta x = -g$ 针对的是二次目标函数，引入这些非线性鲁棒核后，是否需要重新设计一套优化器。

答案是否定的。**迭代重加权最小二乘（Iteratively Reweighted Least Squares, IRLS）** 通过一个恒等变形，将光滑鲁棒核的优化转化为每步迭代一次的标准加权高斯-牛顿求解。

考察第 $i$ 条观测对总梯度 $\nabla_x \sum_i \tilde{\rho}(e_i)$ 的贡献，按链式法则展开：

$$
\frac{\partial \tilde{\rho}(e_i)}{\partial x}
= \frac{\mathrm{d}\tilde{\rho}(e_i)}{\mathrm{d}e_i} \cdot \frac{\partial e_i}{\partial x}
= \psi(e_i) \cdot \frac{\partial \sqrt{r_i^\top \Sigma_i^{-1} r_i}}{\partial x}.
$$

对平方根求导会产生因子 $\frac{1}{e_i}$：

$$
\frac{\partial e_i}{\partial x}
= \frac{1}{2 e_i} \cdot \frac{\partial (r_i^\top \Sigma_i^{-1} r_i)}{\partial x}
= \frac{1}{e_i} \, r_i^\top \Sigma_i^{-1} J_i,
\qquad \text{其中 } J_i = \frac{\partial r_i}{\partial \delta x} \in \mathbb{R}^{d_i \times n}.
$$

将两步结果相乘，可得：

$$
\frac{\partial \tilde{\rho}(e_i)}{\partial x}
= \underbrace{\left(\frac{\psi(e_i)}{e_i}\right)}_{w_i(e_i)} \cdot r_i^\top \Sigma_i^{-1} J_i
= \left(J_i^\top \bigl[w_i(e_i) \Sigma_i^{-1}\bigr] r_i\right)^\top.
\tag{3.14}
$$

对照 3.1 节标准二次代价的梯度表达式 $J_i^\top W_i r_i$ 可以发现，两者形式完全相同，唯一的区别是在原有信息矩阵 $W_i = \Sigma_i^{-1}$ 前乘以了一个标量衰减系数 $w_i(e_i) \triangleq \frac{\psi(e_i)}{e_i}$（在平方形式 $\rho(s_i)$ 下等价于 $w_i = \rho'(s_i)$）：

$$
w_{\mathrm{Huber}}(e) =
\begin{cases}
1, & |e| \le c, \\
\dfrac{c}{|e|}, & |e| > c,
\end{cases}
\qquad
w_{\mathrm{Cauchy}}(e) = \frac{1}{1 + (e/c)^2},
\qquad
w_{\mathrm{Tukey}}(e) =
\begin{cases}
\left(1 - \left(\dfrac{e}{c}\right)^2\right)^2, & |e| \le c, \\
0, & |e| > c.
\end{cases}
\tag{3.15}
$$

（当 $e_i \to 0$ 时，三种核的极限都有 $w_i(0) = 1$，不存在除零奇异性。）

由此可以得到求解非线性鲁棒最小二乘的 **IRLS 标准循环**：
1. 在当前状态 $\hat{x}$ 处，计算每条观测的无量纲误差 $e_i = \|r_i(\hat{x})\|_{\Sigma_i}$ 与雅可比 $J_i(\hat{x})$；
2. 根据式 (3.15) 为每条观测动态评估当前的“折扣权重” $w_i = w_i(e_i) \in [0, 1]$，构造等效信息矩阵 $W_i^{\mathrm{eff}} = w_i \Sigma_i^{-1}$；
3. **冻结这组权重**，组装带折扣的法方程并求解一步高斯-牛顿或 LM：
   $$
   \left(\sum_{i=1}^K J_i^\top W_i^{\mathrm{eff}} J_i + \lambda D\right) \delta x = -\sum_{i=1}^K J_i^\top W_i^{\mathrm{eff}} r_i;
   \tag{3.16}
   $$
4. 更新状态 $\hat{x} \leftarrow \hat{x} \boxplus \delta x$，如果尚未收敛，回到第 1 步，用新位姿重新算 $e_i$ 并重新调整每根弹簧的软硬权重 $w_i$。

**通过 IRLS，当某条观测的残差过大时，求解器会在下一轮迭代中自动降低其权重（$w_i \ll 1$），从而使误差较小的正常墙面点重新主导位姿更新。**

需要说明的是，若按平方形式 $\rho(s)$ 直接求精确二阶牛顿海森矩阵，还应包含一项负曲率的二阶修正 $2\rho''(s) J_i^\top \Sigma_i^{-1} r_i r_i^\top \Sigma_i^{-1} J_i$。工程上普遍采用仅保留第一项正定部分 $w_i J_i^\top \Sigma_i^{-1} J_i$ 的 IRLS/Triggs 近似：只要 $\rho'(s) \ge 0$，它就能保证 $H$ 半正定、避免发散；尽管在强非凸尾部可能由二阶收敛退化为线性收敛，但换来了更高的数值稳定性。

---

## 四、鲁棒核的盲区：成群一致的外点

尽管 Cauchy 核与 IRLS 能有效抑制孤立外点，但鲁棒核存在一个固有的**盲区**：它只能识别“与多数观测不一致的少数外点”，却无法识别“内部自洽、成群出现的一致性外点”。

例如，当一辆集装箱货车在激光雷达旁并排行驶时，车体可能占据右侧近 $40\%$ 的视场，且其侧面平整，点云内部残差极小。在 IRLS 迭代中，若静止背景特征较稀疏，而某一步更新使位姿向货车运动方向偏移，货车点云的残差会进一步减小（$w_i \to 1$），静止楼房点的残差反而增大，进而被 Cauchy 核当作外点降权（如 $w_i \to 0.05$）。

后端闭环中的**错误回环边**以及前端**结构对称走廊中的整帧错配**也存在同样的问题：仅依靠单帧或单次迭代内部的 M-估计残差大小，无法区分成群出现的一致性外点。要解决这一问题，需要跳出静态单帧残差的局限：一方面在第 4 章引入 IMU 等高频跨物理模态的**时序先验分布**，利用刚体惯性约束抑制被动态物体带偏的位姿更新；另一方面在后续前端和动态环境章节中引入基于多帧一致性的外点剔除方法（如 RANSAC、PCM 与自由空间射线穿空检验）。

至此，本章完成了非线性最小二乘的几何直觉、信息矩阵退化分析与鲁棒核迭代重加权求解的讨论。下一章将从两把精度不同的测量尺子出发，推导卡尔曼滤波家族，并说明它与本章最小二乘优化在数学结构上的等价性。

---

## 本章延伸查阅与变种路标

以下文献记录了本章非线性最小二乘、退化处理与鲁棒估计在 SLAM 中的关键理论奠基与工程变种（严格区分同行评审发表与预印本，并标注各自修改了统一框架 $\min \sum w_{ik}\rho(\|r_{ik}\|_{\Sigma_{ik}}^2)$ 中的哪一环）：

1. **Levenberg (1944) & Marquardt (1963)**（*Q. Appl. Math.* / *J. SIAM*，已发表）：提出在高斯-牛顿法方程 $H$ 上加入缩放阻尼 $\lambda D$ 并按信赖域比值调整步长，**改动了法方程左侧正则项 $(H+\lambda D)$**，成为现代所有非线性后端求解器（如 Ceres、g2o、GTSAM）的默认引擎。
2. **Triggs 等 (2000)**，*Bundle Adjustment — A Modern Synthesis*（ICCV 1999 / LNCS 2000，已发表）：系统给出了视觉/三维重建光束平差中鲁棒核一阶/二阶修正矩阵、舒尔补消元与局部规范自由度处理的现代标准公式，**改动了雅可比/海森构造与鲁棒核二阶近似形式**。
3. **Zhang, Kaess & Singh (2016)**，*On Degeneracy of Optimization-Based State Estimation Problems*（IEEE ICRA，已发表）：将 $6\times 6$ 信息矩阵特征值分解用于退化诊断并提出 Solution Remapping，**改动了线性求解后的更新子空间投影 $\delta x \leftarrow V_u V_u^\top \delta x$**（未直接改动目标函数残差本身）。
4. **KISS-ICP — Vizzo 等 (2023)**（IEEE RA-L，已发表）：在基础的点到点 ICP 框架下验证了 Geman-McClure 核与自适应距离门控在鲁棒配准中的作用，**改动了鲁棒核函数 $\rho(\cdot)$ 与动态阈值策略**，证明了无复杂特征下鲁棒核对运动外点的抑制能力。
5. **X-ICP — Tuna 等 (2024)**（IEEE TRO，已发表；arXiv 2022 预印本）：把 $6\times 6$ 信息矩阵的旋转块与平移块解耦后按特征向量评估“局部可定位性”，在优化中施加软/硬方向约束，**改动了退化判定尺度分离与法方程局部约束项**。
6. **GNC — Yang 等 (2020)**，*Graduated Non-Convexity for Robust Spatial Perception*（IEEE RA-L，已发表）：针对非凸鲁棒核（如 TLS / Tukey）极易陷入初值局部极小的问题，提出从凸到非凸逐步退火的求解策略，**改动了鲁棒核超参数 $c$ 的迭代调度路径**，以低代价逼近全局抗外点最优解。
7. **Probabilistic Degeneracy Detection — Hatleskog & Alexis (2024)**（arXiv:2410.10784，**预印本**）：指出传感器噪声本身会抬高信息矩阵最小特征值从而制造“虚假满秩”，推导了噪声对 $H$ 谱分布的期望抬升，**改动了退化判定的阈值基准（把固定常数阈值替换为噪声驱动的统计置信检验）**。

> 导航： [上一节：3.2 信息矩阵与几何退化](./02_information_matrix_and_degeneracy.md) | [全书目录](../../README.md) | [下一节：4.1 从两把尺子推出 KF](../ch04_kalman_filter_ladder/01_kf_essence_from_two_rulers.md)
