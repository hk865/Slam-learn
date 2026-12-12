> 导航： [上一节：4.3 ESKF 误差态分离](./03_eskf_error_state_separation.md) | [全书目录](../../README.md) | [下一节：5.1 从概率图模型到稀疏块状海森矩阵](../ch05_factor_graphs/01_probabilistic_graph_to_sparse_hessian.md)

# 4.4 迭代误差状态滤波（ESIKF = 流形高斯-牛顿）与 Woodbury 降维

上一节通过名义态与误差态分离构建了 18 维无奇异的 ESKF，但实际应用仍面临两个瓶颈：

1. 单步线性化误差：标准 ESKF 仅在 IMU 预测名义态 $\hat{x}^-$ 处搜索近邻并计算一次雅可比 $H$。若遇到大转弯或 $2^\circ$ 的预测偏角，$30\,\mathrm{m}$ 外的墙点可能匹配到错误的邻近平面，导致更新不充分且后验协方差 $P^+$ 过小。
2. 高维求逆开销：在卡尔曼增益 $K = P H^\top (H P H^\top + R)^{-1}$ 中，待求逆矩阵的维度为 $m \times m$。若一帧激光保留 $m = 2000$ 个有效平面点，对 $2000 \times 2000$ 的稠密矩阵按 $O(m^3)$ 复杂度求逆需要几十亿次浮点运算，难以满足 20 Hz 乃至 1 Hz 的实时性要求。

本节将证明**迭代误差状态卡尔曼滤波（ESIKF / IEKF）**与流形高斯-牛顿法的等价性，以解决单步线性化误差，再利用 **Woodbury 矩阵求逆引理**将求逆维度从 $m \times m$ 降至 $18 \times 18$。

---

## 一、从单步更新到多轮迭代：ESIKF 与流形高斯-牛顿的等价性

由 4.1 节的推导可知，卡尔曼更新步等价于结合先验分布与当前帧观测的带先验最小二乘问题。

在当前激光帧到达的时刻，IMU 递推已经给了我们一组先验分布：中心在名义态 $\hat{x}^-$，先验误差协方差为 $P^- \in \mathbb{R}^{18\times 18}$。以下假设先验误差与观测噪声独立，两者协方差均正定。把所有 $m$ 个激光点到面观测打包成向量残差 $h(x) - z \in \mathbb{R}^m$，噪声协方差为 $R \in \mathbb{R}^{m\times m}$。于是，在流形上寻找当前帧真正最优后验状态 $x$ 的最大后验（MAP）目标函数是：

$$
\min_{x}\; F(x) = \frac{1}{2} \bigl\| x \boxminus \hat{x}^- \bigr\|_{P^-}^2 + \frac{1}{2} \bigl\| h(x) - z \bigr\|_{R}^2.
\tag{4.25}
$$

标准 ESKF 在大误差下精度下降的原因在于非线性最小二乘只做了一次线性化（第 3 章已说明其局限）。若第一次更新得到了更接近真值的位置，应当在该新位置上重新搜索点云最近邻平面、重新计算雅可比 $H$，再沿新的切线继续迭代，直至步长收敛。

设当前已经迭代了 $\kappa$ 轮（从初始预测值 $\hat{x}^{(0)} = \hat{x}^-$ 出发），现在我们站在第 $\kappa$ 步的猜测点 $\hat{x}^{(\kappa)}$ 处，试探性地往前迈出一个切空间微步 $\delta x \in \mathbb{R}^{18}$，目标状态记为 $x = \hat{x}^{(\kappa)} \boxplus \delta x$。下面把式 (4.25) 里的两项残差都在当前点 $\hat{x}^{(\kappa)}$ 的切空间里做一阶线性化：

### 1. 观测残差的线性化（在当前点 $\hat{x}^{(\kappa)}$ 重算）

令当前点残差记作 $r_\kappa \triangleq h(\hat{x}^{(\kappa)}) - z \in \mathbb{R}^m$，把这一轮固定的观测协方差记作 $R_\kappa$，当前点的观测雅可比记作 $H_\kappa \triangleq \left.\frac{\partial h(\hat{x}^{(\kappa)} \boxplus \delta x)}{\partial \delta x}\right|_{\delta x = 0} \in \mathbb{R}^{m\times 18}$，则：

$$
h(\hat{x}^{(\kappa)} \boxplus \delta x) - z \approx r_\kappa + H_\kappa\, \delta x.
$$

### 2. 先验残差的线性化与切空间雅可比校正 $J_\kappa$

接着处理第一项先验残差 $(\hat{x}^{(\kappa)} \boxplus \delta x) \boxminus \hat{x}^-$。在 $\kappa = 0$ 时，$\hat{x}^{(0)} = \hat{x}^-$，两者重合，先验残差就是 $\delta x$ 本身；一旦迭代推进，$\hat{x}^{(\kappa)}$ 偏离了 $\hat{x}^-$，设它们的流形差为：

$$
\Delta x_\kappa \triangleq \hat{x}^{(\kappa)} \boxminus \hat{x}^- \in \mathbb{R}^{18}.
$$

对于平移、速度、零偏和重力（后 15 维欧氏部分），$\bigl((\hat{p}^{(\kappa)} + \delta p) - \hat{p}^-\bigr) = \Delta p_\kappa + \delta p$，雅可比就是单位阵 $I_{15}$。但对于旋转部分，记 $\phi_\kappa = \operatorname{Log}\bigl((\hat{R}^-)^\top \hat{R}^{(\kappa)}\bigr) \in \mathbb{R}^3$，代入李群右扰动与 BCH 近似：

$$
(\hat{R}^{(\kappa)} \exp([\delta\phi]_\times)) \boxminus \hat{R}^-
= \operatorname{Log}\bigl(\exp([\phi_\kappa]_\times) \exp([\delta\phi]_\times)\bigr)
\approx \phi_\kappa + J_r^{-1}(\phi_\kappa)\, \delta\phi.
$$

其中 $J_r^{-1}(\phi_\kappa) \approx I_3 + \frac{1}{2}[\phi_\kappa]_\times$ 是 $\mathrm{SO}(3)$ 右雅可比的逆。把所有分量拼起来，先验残差在 $\hat{x}^{(\kappa)}$ 切空间的一阶展开是：

$$
(\hat{x}^{(\kappa)} \boxplus \delta x) \boxminus \hat{x}^- \approx \Delta x_\kappa + J_\kappa\, \delta x,
\qquad
J_\kappa \triangleq \begin{bmatrix} J_r^{-1}(\phi_\kappa) & 0 \\ 0 & I_{15} \end{bmatrix} \in \mathbb{R}^{18\times 18}.
\tag{4.26}
$$

矩阵 $J_\kappa$ 起着切空间校准的作用：因为新起点 $\hat{x}^{(\kappa)}$ 的坐标系相对先验中心 $\hat{x}^-$ 转了一个小角度 $\phi_\kappa$，必须乘上 $J_\kappa$ 才能把 $\delta x$ 从新切空间严密对齐回先验切空间。

### 3. 推导迭代更新步的等价形式

现在把上述两个一阶展开代回 MAP 目标函数 (4.25)，注意把 $J_\kappa$ 从第一项二次型里提出来，定义**投影到当前切空间的等效先验协方差** $\tilde{P}_\kappa$：

$$
\tilde{P}_\kappa \triangleq J_\kappa^{-1} P^- J_\kappa^{-\top} \in \mathbb{R}^{18\times 18}.
\tag{4.27}
$$

于是先验项改写为 $\frac{1}{2}\bigl\| J_\kappa^{-1}\Delta x_\kappa + \delta x \bigr\|_{\tilde{P}_\kappa}^2$。把整个目标函数关于 $\delta x \in \mathbb{R}^{18}$ 求导并令其为零，便得到第 $\kappa$ 步迭代的高斯-牛顿法方程：

$$
\bigl(\tilde{P}_\kappa^{-1} + H_\kappa^\top R_\kappa^{-1} H_\kappa\bigr)\, \delta x
= -\tilde{P}_\kappa^{-1} (J_\kappa^{-1}\Delta x_\kappa) - H_\kappa^\top R_\kappa^{-1} r_\kappa.
\tag{4.28}
$$

为了直接看出它与卡尔曼增益的关系，我们在等号两边同时加上 $\bigl(\tilde{P}_\kappa^{-1} + H_\kappa^\top R_\kappa^{-1} H_\kappa\bigr)(J_\kappa^{-1}\Delta x_\kappa)$，左边变成 $\bigl(\tilde{P}_\kappa^{-1} + H_\kappa^\top R_\kappa^{-1} H_\kappa\bigr)(\delta x + J_\kappa^{-1}\Delta x_\kappa)$，右边恰好把 $\tilde{P}_\kappa^{-1} J_\kappa^{-1}\Delta x_\kappa$ 消掉，只剩下：

$$
\bigl(\tilde{P}_\kappa^{-1} + H_\kappa^\top R_\kappa^{-1} H_\kappa\bigr)\bigl(\delta x + J_\kappa^{-1}\Delta x_\kappa\bigr)
= H_\kappa^\top R_\kappa^{-1}\bigl(-r_\kappa + H_\kappa J_\kappa^{-1}\Delta x_\kappa\bigr).
$$

若把后面证明的卡尔曼增益记为 $K_\kappa = \bigl(\tilde{P}_\kappa^{-1} + H_\kappa^\top R_\kappa^{-1} H_\kappa\bigr)^{-1} H_\kappa^\top R_\kappa^{-1}$，上式立刻写成迭代步的闭式更新律：

$$
\delta x^{(\kappa+1)} = -J_\kappa^{-1}\Delta x_\kappa + K_\kappa \Bigl(z - h(\hat{x}^{(\kappa)}) + H_\kappa J_\kappa^{-1}\Delta x_\kappa\Bigr),
\qquad
\hat{x}^{(\kappa+1)} = \hat{x}^{(\kappa)} \boxplus \delta x^{(\kappa+1)}.
\tag{4.29}
$$

观察式 (4.29) 的结构，可以得出三点性质：
- **第 $0$ 次迭代（$\kappa = 0$）**：$\hat{x}^{(0)} = \hat{x}^-$，$\Delta x_0 = 0$，$J_0 = I_{18}$，式 (4.29) 自动退化为 $\delta x^{(1)} = K_0(z - h(\hat{x}^-))$，即上一节的标准单步 ESKF。
- **第 $1, 2, \dots$ 次迭代**：系统并不抛弃先验中心 $\hat{x}^-$，而是通过 $-J_\kappa^{-1}\Delta x_\kappa$ 保持与 $\hat{x}^-$ 的先验约束，同时在更新后的位置 $\hat{x}^{(\kappa)}$ 上重新搜索点云近邻、重新计算雅可比 $H_\kappa$，再迈出下一记高斯-牛顿步，直到 $\|\delta x^{(\kappa+1)}\|$ 收敛。
- **收敛之后**：若在最终位置 $\hat{x}^+$ 重新线性化，用原先验得到 $P^+ \approx (I_{18}-K_\kappa H_\kappa)\tilde{P}_\kappa$。若沿用最后一次注入之前的线性化结果，协方差仍在旧切空间，需按式 (4.24) 用最后一步增量重置。每轮都用同一份 $P^-$，避免把同一帧观测重复计权。

由此得到本节的核心结论：**ESIKF 的每一轮迭代更新，在代数上等价于流形上带先验信息矩阵 $(P^-)^{-1}$ 的高斯-牛顿法**。这种等价性针对同一轮的固定对应和权重。迭代可以减轻线性化误差，仍可能收敛到错配的局部极小值。

---

## 二、Woodbury 矩阵求逆引理：将 $2000\times 2000$ 求逆降维至 $18\times 18$

解决精度问题后，下面处理高维矩阵求逆的计算开销问题。观察标准卡尔曼增益矩阵的写法：

$$
K_\kappa = \tilde{P}_\kappa H_\kappa^\top \bigl(H_\kappa \tilde{P}_\kappa H_\kappa^\top + R_\kappa\bigr)^{-1} \in \mathbb{R}^{18 \times m}.
\tag{4.30}
$$

在 LiDAR 里程计中，状态维数 $d = 18$ 极小，而一帧点云的观测残差维数 $m$ 动辄上千甚至上万（$m \gg d$）。如果按式 (4.30) 计算，对括号里那个 $m \times m$ 的大矩阵求逆，计算复杂度高达 $O(m^3)$；而反观我们在法方程 (4.28) 里已经瞥见过的另一个等效表达式：

$$
K_\kappa^{\text{info}} = \bigl(\tilde{P}_\kappa^{-1} + H_\kappa^\top R_\kappa^{-1} H_\kappa\bigr)^{-1} H_\kappa^\top R_\kappa^{-1}.
\tag{4.31}
$$

在式 (4.31) 中，需要求逆的矩阵 $\tilde{P}_\kappa^{-1} + H_\kappa^\top R_\kappa^{-1} H_\kappa$ 维度固定为 $18 \times 18$，即无论一帧包含多少观测点，求逆规模始终保持在 $18 \times 18$。同时，若各激光残差的噪声相互独立，$R_\kappa = \operatorname{diag}(\sigma_1^2, \dots, \sigma_m^2)$ 为对角矩阵，计算 $R_\kappa^{-1}$ 只需对对角元素逐个取倒数，复杂度仅为 $O(m)$。

下面给出式 (4.30) 中的 $K_\kappa$ 与式 (4.31) 中的 $K_\kappa^{\text{info}}$ 相等的代数证明，并引出 Woodbury 矩阵求逆引理。

### 1. 第一步：证明两种增益形式相等

从 $\bigl(\tilde{P}_\kappa^{-1} + H_\kappa^\top R_\kappa^{-1} H_\kappa\bigr)$ 右乘以 $\tilde{P}_\kappa H_\kappa^\top$ 出发，展开括号：

$$
\begin{aligned}
\bigl(\tilde{P}_\kappa^{-1} + H_\kappa^\top R_\kappa^{-1} H_\kappa\bigr) \tilde{P}_\kappa H_\kappa^\top
&= H_\kappa^\top + H_\kappa^\top R_\kappa^{-1} H_\kappa \tilde{P}_\kappa H_\kappa^\top \\
&= H_\kappa^\top R_\kappa^{-1} R_\kappa + H_\kappa^\top R_\kappa^{-1} H_\kappa \tilde{P}_\kappa H_\kappa^\top \\
&= H_\kappa^\top R_\kappa^{-1} \bigl(R_\kappa + H_\kappa \tilde{P}_\kappa H_\kappa^\top\bigr).
\end{aligned}
$$

由于 $\tilde{P}_\kappa \succ 0$ 且 $R_\kappa \succ 0$，左右两端括号里的对称矩阵全都严格正定可逆。于是两边同时左乘 $\bigl(\tilde{P}_\kappa^{-1} + H_\kappa^\top R_\kappa^{-1} H_\kappa\bigr)^{-1}$、右乘 $\bigl(H_\kappa \tilde{P}_\kappa H_\kappa^\top + R_\kappa\bigr)^{-1}$，即刻证得：

$$
\tilde{P}_\kappa H_\kappa^\top \bigl(H_\kappa \tilde{P}_\kappa H_\kappa^\top + R_\kappa\bigr)^{-1}
= \bigl(\tilde{P}_\kappa^{-1} + H_\kappa^\top R_\kappa^{-1} H_\kappa\bigr)^{-1} H_\kappa^\top R_\kappa^{-1}.
\tag{4.32}
$$

### 2. 第二步：用 Woodbury 恒等式化简后验协方差

更广义地，对任意可逆矩阵 $A \in \mathbb{R}^{d\times d}$、$C \in \mathbb{R}^{m\times m}$ 与匹配矩阵 $U, V$，当 $A+UCV$ 也可逆时，经典的 **Woodbury 矩阵求逆引理（Matrix Inversion Lemma）** 指出：

$$
(A + U C V)^{-1} = A^{-1} - A^{-1} U \bigl(C^{-1} + V A^{-1} U\bigr)^{-1} V A^{-1}.
\tag{4.33}
$$

（将 $(A + UCV)$ 与等号右边相乘并合并同类项，即可验证结果为单位阵 $I_d$。）现在令 $A = \tilde{P}_\kappa^{-1}$、$C = R_\kappa^{-1}$、$U = H_\kappa^\top$、$V = H_\kappa$，直接代入式 (4.33)：

$$
\bigl(\tilde{P}_\kappa^{-1} + H_\kappa^\top R_\kappa^{-1} H_\kappa\bigr)^{-1}
= \tilde{P}_\kappa - \tilde{P}_\kappa H_\kappa^\top \bigl(R_\kappa + H_\kappa \tilde{P}_\kappa H_\kappa^\top\bigr)^{-1} H_\kappa \tilde{P}_\kappa
= (I_{18} - K_\kappa H_\kappa)\,\tilde{P}_\kappa.
\tag{4.34}
$$

对照式 (4.32) 和式 (4.34) 可知，左边的 $\bigl(\tilde{P}_\kappa^{-1} + H_\kappa^\top R_\kappa^{-1} H_\kappa\bigr)^{-1}$ 即为本轮线性化点切空间里的后验协方差近似。在 FAST-LIO（Xu & Zhang, 2021）中，作者正是将传统卡尔曼增益从式 (4.30) 改写为等效的式 (4.31)（并在源码中实现为对 $(H^\top R^{-1} H + \tilde{P}^{-1})$ 求逆）：
- 传统形式需要计算和求逆 $m \times m$ 矩阵，耗时随点数按立方 $O(m^3)$ 增长；
- 经 Woodbury 降维后，计算 $H_\kappa^\top R_\kappa^{-1} H_\kappa$ 的复杂度为 $O(m \cdot 18^2)$，随后对 $18 \times 18$ 信息矩阵求逆的复杂度为与点数无关的常数 $O(18^3)$。当 $m = 2000$ 时，单步求逆运算量从约 $8\times 10^9$ 次降至约 $6\times 10^5$ 次，降低了四个数量级，使高频稠密点云直接配准的 LiDAR-Inertial 里程计能够在机载 CPU 上以百赫兹级频率实时运行。

---

## 三、第 3 章与第 4 章的汇合：滤波与优化的统一

至此，本章从最简单的线性融合出发，梳理了激光-惯性滤波器的完整演进脉络：
- 第 3 章把所有传感器约束摆在同一时间窗口里，用弹簧网和法方程 $(H + \lambda D)\delta x = -g$ 一次性求解平衡点；
- 第 4 章先用两把尺子证明单次滤波更新就是“先验弹簧 + 当前观测弹簧”的最小二乘；再顺着三维旋转与高频 IMU 的真实痛点，依次推导出 EKF 的流形局限 $\to$ ESKF 的名义/误差分离 $\to$ ESIKF 的多轮重线性化流形高斯-牛顿 $\to$ Woodbury 恒等式把 $m\times m$ 求逆化为固定 $18\times 18$ 维信息矩阵求逆。

然而，单步 ESIKF 将全部历史信息压缩为当前帧的 $18$ 维先验协方差矩阵 $P^-$（即 $18\times 18$ 先验矩阵），这意味着无法再回头修正历史帧（例如过去 $10$ 帧滑窗或更早轨迹与闭环）的线性化点与匹配关系。为了在保留历史约束结构的同时避免矩阵维数无限制增长，第 5 章将介绍因子图（Factor Graph）与稀疏矩阵消元方法。

---

## 本章延伸查阅与变种路标

以下文献是现代滤波器、流形状态空间与高效 LiDAR-Inertial 里程计演进的关键路标（严格区分同行评审发表与预印本，并注明各自改动了统一框架中的哪一环）：

1. **Kalman (1960)**，*A New Approach to Linear Filtering and Prediction Problems*（ASME *J. Basic Eng.*，已发表）：确立线性高斯系统递推最优估计的五条基础方程，奠定了以状态预测协方差传递历史信息的递归框架。
2. **Solà (2017/2018)**，*Quaternion kinematics for the error-state Kalman filter*（arXiv:1711.02508，**预印本**）与 *A micro Lie theory for state estimation in robotics*（arXiv:1812.01537，**预印本**）：系统梳理了名义态/误差态分离、连续/离散 IMU 误差微分矩阵、重置雅可比 $G$ 及 $\mathrm{SO}(3)/\mathrm{SE}(3)$ 微积分符号规范，成为现代 ESKF 工程实现的标准案头参考。
3. **Hartley 等 (2020)**，*Contact-Aided Invariant Extended Kalman Filtering for Robot State Estimation*（IJRR，已发表）：利用李群上的对称不变性构造 InEKF，**改动了误差定义方式（在群上定义对数线性不变误差使雅可比独立于当前状态估计）**，从而解决姿态与世界系偏置耦合导致的一致性漂移问题。
4. **FAST-LIO — Xu & Zhang (2021)**（IEEE RA-L，已发表）：首次将紧耦合 ESIKF 与 Woodbury 矩阵求逆引理结合应用于 3D LiDAR-Inertial 里程计，**改动了卡尔曼增益的求逆维度（从 $m\times m$ 观测空间降维至 $18\times 18$ 误差状态切空间）** 并配套帧内 IMU 反向传播去畸变，突破高频实时瓶颈。
5. **IKFoM — He, Xu & Zhang (2022)**（*Information Fusion*，已发表；arXiv 2021 预印本）：提出一般可微流形上的通用迭代误差状态卡尔曼滤波框架，**将复合流形 $\mathcal{M}$、广义加减 $\boxplus/\boxminus$ 与切空间投影雅可比 $J_\kappa$ 形式化为通用算子**（含 $S^2$ 球面重力自由度参数化），做到代码只需填写系统微分方程即可自动生成紧耦合 ESIKF。
6. **FAST-LIO2 — Xu 等 (2022)**（IEEE TRO，已发表）：沿用同一套 Woodbury 降维 ESIKF 核，**改动了前端观测与地图数据结构（废除线/面曲率特征提取，直接以全量原始点配准增量 `ikd-Tree`）**，在算力下降的同时大幅提升了特征贫乏环境的鲁棒性。
7. **Point-LIO — He 等 (2023)**（*Advanced Intelligent Systems*，已发表）：针对剧烈冲击下 IMU 满量程削顶饱和难题，**改动了更新频次与状态向量构成（将单帧批量更新拆为 4–8 kHz 逐点顺序更新，并把角速度 $\omega$ 与比力加速度 $a$ 扩维塞进滤波器状态）**。

> 导航： [上一节：4.3 ESKF 误差态分离](./03_eskf_error_state_separation.md) | [全书目录](../../README.md) | [下一节：5.1 从概率图模型到稀疏块状海森矩阵](../ch05_factor_graphs/01_probabilistic_graph_to_sparse_hessian.md)
