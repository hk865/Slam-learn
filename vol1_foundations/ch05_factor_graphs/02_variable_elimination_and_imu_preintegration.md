# 5.2 稀疏消元（Cholesky/QR）与 IMU 预积分

> 导航： [上一节：5.1 从概率图模型到稀疏块状海森矩阵](./01_probabilistic_graph_to_sparse_hessian.md) | [全书目录](../../README.md) | [下一节：5.3 滑窗为何不能硬删旧帧：Schur 补边缘化](./03_sliding_window_and_schur_marginalization.md)

上一节将因子图线性化后，得到了维度为 $18 \times 18$ 的海森矩阵 $H$。在短轨迹上直接调用 `np.linalg.inv(H) @ (-g)` 即可求解，但若换成一段 15 分钟的城市建图——即使每 0.2 秒插入一个关键帧，图中也有 $N = 4{,}500$ 个位姿节点，状态总维度达到 $d = 27{,}000$。

此时不能直接求 $H^{-1}$。原因在于：虽然 $H$ 中 99.9% 的元素为零，但它的逆矩阵 $\Sigma = H^{-1}$ 通常是**稠密**的。以首尾相连的弹簧链为例：局部力平衡关系（$H$）仅存在于相邻节点之间；而协方差（$H^{-1}$）衡量任意两个节点之间的全局耦合，整条链上的所有节点都会产生非零相关性。一个 $27{,}000 \times 27{,}000$ 的稠密双精度矩阵仅内存就需要 5.8 GB，直接求逆的 $O(d^3)$ 浮点运算耗时可达数十秒。

为避免显式求逆带来的计算与存储开销，本节首先介绍保持稀疏性的变量消元与排序方法，随后讨论如何通过流形上的 IMU 预积分，将高频惯性测量压缩为低频关键帧之间的约束因子。

---

## 一、稀疏消元：Cholesky、QR 与消元顺序的影响

本小节回答如何在不显式求逆的前提下求解稀疏正规方程 $H \delta\xi = -g$，并说明变量消元顺序对填充量的影响。

求解线性方程组 $H \delta\xi = -g$ 并不需要算出 $H^{-1}$，只需把对称正定的 $H$ 分解成三角形因子，再做一次前代和一次回代即可。工程上主要有两条路：

1. **稀疏 Cholesky 分解**：把 $H$ 分解为下三角矩阵乘积 $H = L L^\top$（或写成上三角 $H = R^\top R$）。随后先解 $L y = -g$（前代），再解 $L^\top \delta\xi = y$（回代）。优点是直接工作在对称方阵上，计算量小、效率高；缺点是先算 $H = J^\top W J$ 会把满列秩加权雅可比 $A=W^{1/2}J$ 的二范数条件数平方（$\kappa_2(H)=\kappa_2(A)^2$）。例如，一条长直走廊的加权雅可比条件数达到 $\kappa_2(A) = 10^4$ 时，平方之后 $\kappa(H)$ 会增大至 $10^8$，在单精度浮点数下已可能丢失全部有效数字，微小的矩阵误差就可能引入较大的数值误差。
2. **稀疏 QR 分解**：跳过形成 $H$ 的步骤，直接对加权雅可比 $A = W^{1/2} J \in \mathbb{R}^{m \times d}$ 做正交三角分解 $A = Q R_{\text{qr}}$（其中 $Q^\top Q = I$，$R_{\text{qr}} \in \mathbb{R}^{d \times d}$ 为上三角阵），把正规方程化归为直接解 $R_{\text{qr}} \delta\xi = -Q^\top (W^{1/2} r)$。因为没有对雅可比做平方运算，上三角因子满足 $\kappa_2(R_{\text{qr}})=\kappa_2(A)$，数值稳定性显著更好，代价是计算量大约是 Cholesky 的两倍。

无论是 Cholesky 里的 $L$ 还是 QR 里的 $R_{\text{qr}}$，它们都面临同一个关键问题：**零元填充（Fill-in）**。

来看一个 4 变量星形图：中心节点 $X_0$ 通过因子分别连着 3 个外围节点 $X_1, X_2, X_3$，但 $X_1, X_2, X_3$ 彼此之间没有任何直接因子（$H_{12} = H_{23} = H_{13} = 0$）。把非零块记作 `X`、零块记作 `0`，在两种不同消元顺序下，海森矩阵的骨架和分解后的三角因子骨架对照如下：

```text
顺序 A（中心 X_0 排最先）：       顺序 B（外围先消，X_0 排最后）：
    X0  X1  X2  X3                  X1  X2  X3  X0
X0 [ X   X   X   X ]            X1 [ X   0   0   X ]
X1 [ X   X   0   0 ]            X2 [ 0   X   0   X ]
X2 [ X   0   X   0 ]            X3 [ 0   0   X   X ]
X3 [ X   0   0   X ]            X0 [ X   X   X   X ]
    | 高斯消元后 L 的骨架            | 高斯消元后 L 的骨架
L: [ X             ]            L: [ X             ]
   [ X   X         ]               [ 0   X         ]
   [ X   *   X     ]  (* 全填满!)  [ 0   0   X     ]  (零填充!)
   [ X   *   *   X ]               [ X   X   X   X ]
```

在高斯消元过程中，不同的变量消元顺序会产生截然不同的填充数量：
- **坏顺序（先消中心节点 $X_0$）**：用第一行把 $X_0$ 从 $X_1, X_2, X_3$ 的方程里消去时，更新项 $-H_{i0} H_{00}^{-1} H_{0j}$ 通常会在原本是零的 $(1,2), (2,3), (1,3)$ 位置全部填入非零数（图上标 `*` 号处）——星形图变为全连通的稠密三角矩阵。如果中心节点连着 100 个路标，消去它就会额外产生 $100 \times 99 / 2 = 4{,}950$ 个新非零块。
- **好顺序（先消外围节点 $X_1, X_2, X_3$，最后消 $X_0$）**：消去 $X_1$ 只影响它唯一相连的 $X_0$，不会在 $X_2$ 和 $X_3$ 之间产生任何新边；接着消 $X_2$ 和 $X_3$ 同理。整个消元过程零填充为 0，$L$ 保持与 $H$ 相同的稀疏度。

寻找全局最少填充的最佳消元顺序是 NP-hard 问题，但现代后端（如 GTSAM、Ceres、g2o）都会在分解前用**近似最小度列排序（COLAMD）**或嵌套剖分（Nested Dissection）自动重排变量编号：前者估计消元带来的填充，后者优先处理子图内部、把分隔节点留到后面。通过变量重排，一条长走廊轨迹的稀疏 Cholesky 复杂度可以从 $O(N^3)$ 降低到近乎线性的 $O(N)$，实际开销还取决于回环边和消元时的填充量。本小节说明了稀疏消元与变量重排如何降低求解复杂度；下一小节将讨论如何将高频 IMU 采样接入因子图。

---

## 二、高频 IMU 接入因子图的重积分问题

在解决稀疏线性求解之后，本小节分析将高频 IMU 观测直接加入因子图时面临的维度与重积分开销问题。

LiDAR 关键帧一般每 $50\sim 100\text{ ms}$ 生成一帧（10–20 Hz），而 IMU 陀螺仪和加速度计以 $200\sim 500\text{ Hz}$ 输出测量 $\tilde{\omega}_k, \tilde{a}_k$。

如果直接为每一次 IMU 采样都建一个状态节点 $(R_k, p_k, v_k, b_{g,k}, b_{a,k}) \in \mathrm{SO}(3)\times\mathbb{R}^{12}$（旋转 3 维、位置 3 维、速度 3 维、陀螺零偏 3 维、加计零偏 3 维），按 400 Hz 计算，10 分钟就有 24 万个 IMU 变量节点、360 万维局部增量，超出实时优化器的计算能力。

一种直接的想法是只在相邻两个关键帧 $i$ 和 $j$（例如间隔 100 ms，包含 40 个 IMU 采样点）建立状态节点，中间按运动学方程从时刻 $\tau_i$ 到 $\tau_j$ 递推积分。假设期间零偏 $b_{g,i}, b_{a,i}$ 恒定，世界重力加速度为 $g_W \in \mathbb{R}^3$，第 $k$ 步时间步长为 $\Delta\tau$，总跨度 $\Delta\tau_{ij} = \sum_{k=i}^{j-1}\Delta\tau$，离散惯性递推为：

$$
R_j = R_i \prod_{k=i}^{j-1} \exp\!\Bigl(\bigl(\tilde{\omega}_k - b_{g,i} - \eta_{gd,k}\bigr)\Delta\tau\Bigr),
$$

$$
v_j = v_i + g_W \Delta\tau_{ij} + \sum_{k=i}^{j-1} R_k \bigl(\tilde{a}_k - b_{a,i} - \eta_{ad,k}\bigr)\Delta\tau,
$$

$$
p_j = p_i + \sum_{k=i}^{j-1}\left[ v_k \Delta\tau + \frac{1}{2} \bigl(g_W + R_k (\tilde{a}_k - b_{a,i} - \eta_{ad,k})\bigr)\Delta\tau^2 \right].
$$

这里 $v_k$ 是第 $k$ 步开始时的世界系速度，已包含初速和此前的加速度贡献。以水平方向匀速 $1\,\mathrm{m/s}$ 为例，$0.1\,\mathrm{s}$ 的位移为 $0.1\,\mathrm m$。若在求和外再加一次 $v_i\Delta\tau_{ij}$，位移就会翻倍。[数值核对](../../verify/check_estimation.py)也检验了转动时的多步积分。

观察第二行和第三行的求和项：每一步都乘以当前的**世界系姿态 $R_k$**，而 $R_k = R_i \Delta R_{ik}$ 直接依赖起始帧姿态 $R_i$（第三行还包含起始速度 $v_i$）。这会带来一个计算瓶颈：每当后端高斯-牛顿迭代更新 $R_i$（例如回环闭合后微调第 3 帧的俯仰角），后续所有 40 步积分里的 $R_k$ 都会改变，必须将这 40 步 IMU 采样重新积分。整张图上千条关键帧边每次迭代都要重算数十万次积分，这在实时优化中难以承受。本小节指出了世界系下直接积分在姿态更新时必须重积分的瓶颈；下一小节通过将积分转换到起始帧局部坐标系，消除对起始位姿与速度的依赖。

---

## 三、流形上的 IMU 预积分（Forster et al. 2017）

针对上节的重积分瓶颈，本小节推导局部坐标系下的 IMU 预积分量、零偏一阶修正及 15 维预积分因子。

消除上述依赖的代数方法是将求和号中每一项左乘的 $R_i$ 提到求和号之外，从而将旋转、速度和位置写成在起始关键帧自身坐标系 $I_i$ 下定义的相对增量。

下面先令测量噪声为零，噪声的协方差在本节末尾单独传播。先看旋转：在去除了 $R_i$ 之后，从 $\tau_i$ 到任意中间时刻 $\tau_k$ 的相对旋转增量只依赖陀螺读数和零偏：

$$
\Delta R_{ik} \triangleq R_i^\top R_k = \prod_{m=i}^{k-1} \exp\!\Bigl(\bigl(\tilde{\omega}_m - b_{g,i}\bigr)\Delta\tau\Bigr) \in \mathrm{SO}(3).
$$

把 $R_k = R_i \Delta R_{ik}$ 代入速度积分式，并从所有项的左边公因式提出 $R_i$：

$$
R_i^\top (v_j - v_i - g_W \Delta\tau_{ij}) = \sum_{k=i}^{j-1} \Delta R_{ik} (\tilde{a}_k - b_{a,i}) \Delta\tau \triangleq \Delta v_{ij} \in \mathbb{R}^3.
$$

再把速度递推 $v_k = v_i + g_W \Delta\tau_{ik} + R_i \Delta v_{ik}$ 代入位置积分式，两边左乘 $R_i^\top$，把所有只含 $v_i$ 和 $g_W$ 的部分挪到左边：

$$
R_i^\top \left(p_j - p_i - v_i \Delta\tau_{ij} - \frac{1}{2} g_W \Delta\tau_{ij}^2\right) = \sum_{k=i}^{j-1}\left[ \Delta v_{ik} \Delta\tau + \frac{1}{2}\Delta R_{ik}(\tilde{a}_k - b_{a,i})\Delta\tau^2 \right] \triangleq \Delta p_{ij} \in \mathbb{R}^3.
$$

这样一来，三个**预积分测量量** $(\Delta R_{ij}, \Delta v_{ij}, \Delta p_{ij})$ 就在第 $i$ 帧的局部惯性系里完全固定——它们不依赖起始世界位姿 $R_i, p_i$、起始世界速度 $v_i$，也不依赖重力向量 $g_W$ 的选取。这也是重力项 $g_W\Delta\tau_{ij}$ 与 $\frac{1}{2}g_W\Delta\tau_{ij}^2$ 必须留在左侧世界系一侧、而不能并入 $\Delta v_{ij}$ 或 $\Delta p_{ij}$ 中积分的原因：只有在重力尚未对齐世界 $z$ 轴的冷启动初始化阶段、或者后端调整了第 $i$ 帧的俯仰滚转角之后，把重力留在左侧才能使这组局部积分量在重力朝向改变时无需重新计算。无论后端如何调整第 $i$ 帧的位姿和速度，这一组 $(\Delta R_{ij}, \Delta v_{ij}, \Delta p_{ij})$ 都保持不变。

### 1. 零偏更新时的一阶雅可比修正

预积分量虽然摆脱了位姿 $R_i, p_i, v_i$，却依然用到了积分起始时刻的零偏估计 $(\bar{b}_{g,i}, \bar{b}_{a,i})$。优化过程中，后端会微调零偏 $\delta b_g = b_{g,i} - \bar{b}_{g,i}$ 和 $\delta b_a = b_{a,i} - \bar{b}_{a,i}$；如果零偏每次微调 $10^{-4}$ 就重新积分，仍会带来较大计算开销。

零偏变化足够小时，同样可以避免重积分。在预积分最初执行的那一遍循环里，可以同时把每个预积分量对零偏的**一阶偏导数（雅可比矩阵）**递推计算并保存。设第 $k$ 步的角速度旋转微分为 $\phi_k = (\tilde{\omega}_k - \bar{b}_{g,i})\Delta\tau$，当陀螺零偏存在微调 $\delta b_g$ 时，利用第 2 章学过的 $\mathrm{SO}(3)$ BCH 右雅可比近似 $\exp(\phi_k - \delta b_g \Delta\tau) \approx \exp(\phi_k)\exp(-J_r(\phi_k)\delta b_g\Delta\tau)$，把这个局部小转动顺着后面所有步的相对旋转 $\Delta R_{k+1,j}$ 通过伴随关系 $\Delta R_{k+1,j}^\top$ 推到整个积分链条的最右端：

$$
\Delta R_{ij}(\bar{b}_g + \delta b_g) \approx \Delta\bar{R}_{ij} \exp\!\left( \left[ \sum_{k=i}^{j-1} -\Delta R_{k+1,j}^\top J_r(\phi_k)\,\Delta\tau \;\cdot\; \delta b_g \right]_\times \right).
$$

括号里对 $\delta b_g$ 的求和系数，正是旋转预积分右侧切空间中对陀螺零偏的雅可比矩阵 $\frac{\partial \Delta R_{ij}}{\partial b_g} \in \mathbb{R}^{3\times 3}$。同理在速度与位置求和号里同步递推旋转扰动与加计零偏扰动，即可得到全部五块 $3 \times 3$ 的零偏敏感度矩阵：
$\frac{\partial \Delta R_{ij}}{\partial b_g},\, \frac{\partial \Delta v_{ij}}{\partial b_g},\, \frac{\partial \Delta v_{ij}}{\partial b_a},\, \frac{\partial \Delta p_{ij}}{\partial b_g},\, \frac{\partial \Delta p_{ij}}{\partial b_a} \in \mathbb{R}^{3\times 3}$。

于是只要零偏变化量 $\delta b_g, \delta b_a$ 还在小信号线性范围内，修正后的预积分测量值直接用一阶展开得出：

$$
\Delta\tilde{R}_{ij}(b_{g,i}) \approx \Delta\bar{R}_{ij} \exp\!\left( \left[ \frac{\partial \Delta R_{ij}}{\partial b_g}\,\delta b_g \right]_\times \right),
$$

$$
\Delta\tilde{v}_{ij}(b_{g,i}, b_{a,i}) \approx \Delta\bar{v}_{ij} + \frac{\partial \Delta v_{ij}}{\partial b_g}\,\delta b_g + \frac{\partial \Delta v_{ij}}{\partial b_a}\,\delta b_a,
$$

$$
\Delta\tilde{p}_{ij}(b_{g,i}, b_{a,i}) \approx \Delta\bar{p}_{ij} + \frac{\partial \Delta p_{ij}}{\partial b_g}\,\delta b_g + \frac{\partial \Delta p_{ij}}{\partial b_a}\,\delta b_a.
$$

每次迭代只需几次 $3 \times 3$ 矩阵乘向量，算力开销极小；只有当累计零偏改动超过设定阈值（说明最初线性化点偏离过大）时，才触发一次重积分。

### 2. 15 维预积分因子残差与噪声递推

除了位置、速度、姿态的 9 维运动学约束，相邻两帧的零偏本身也满足随机游走模型：$b_{g,j} - b_{g,i} \sim \mathcal{N}(0, \Sigma_{b_g})$，$b_{a,j} - b_{a,i} \sim \mathcal{N}(0, \Sigma_{b_a})$。把它们和经过零偏一阶修正后的 $(\Delta\tilde{R}_{ij}, \Delta\tilde{v}_{ij}, \Delta\tilde{p}_{ij})$ 拼在一起，一个标准的 **IMU 预积分因子** 就连接了 $i$ 帧和 $j$ 帧的两组完整状态 $(X_i, v_i, b_i)$ 与 $(X_j, v_j, b_j)$（共 30 维变量），输出 15 维残差向量 $r_{\mathcal{I}_{ij}} \in \mathbb{R}^{15}$：

$$
r_{\mathcal{I}_{ij}} = \begin{bmatrix}
r_{\Delta R_{ij}} \\ r_{\Delta v_{ij}} \\ r_{\Delta p_{ij}} \\ r_{b_g} \\ r_{b_a}
\end{bmatrix}
= \begin{bmatrix}
\operatorname{Log}\!\Bigl(\Delta\tilde{R}_{ij}(b_{g,i})^\top \, R_i^\top R_j\Bigr) \\[4pt]
R_i^\top \bigl(v_j - v_i - g_W \Delta\tau_{ij}\bigr) - \Delta\tilde{v}_{ij}(b_{g,i}, b_{a,i}) \\[4pt]
R_i^\top \bigl(p_j - p_i - v_i \Delta\tau_{ij} - \frac{1}{2}g_W \Delta\tau_{ij}^2\bigr) - \Delta\tilde{p}_{ij}(b_{g,i}, b_{a,i}) \\[4pt]
b_{g,j} - b_{g,i} \\[2pt]
b_{a,j} - b_{a,i}
\end{bmatrix} \in \mathbb{R}^{15}.
$$

与此同时，在最初遍历 IMU 原始数据时，9 维预积分测量误差 $\delta\eta_{ik} = [\delta\phi_{ik}^\top, \delta v_{ik}^\top, \delta p_{ik}^\top]^\top \in \mathbb{R}^9$ 随每步离散测量噪声 $\eta_{gd,k}, \eta_{ad,k}$ 按线性误差转移 $\delta\eta_{i,k+1} = A_k \delta\eta_{i,k} + B_k \eta_k$ 同步传播出协方差 $\Sigma_{\Delta,ij} \in \mathbb{R}^{9\times 9}$（这里每一步 $A_k$ 同样在旋转块上通过 $J_r$ 对齐到右切空间），在忽略区间内零偏漂移对运动增量的影响、两组噪声独立时，最后与零偏随机游走协方差按块对角合并，求逆得到 $15 \times 15$ 权重矩阵 $W_{\mathcal{I}_{ij}} = \Sigma_{\mathcal{I}_{ij}}^{-1}$。

实际实现时还有两处细节直接关系到精度：
- **中值积分替代欧拉积分**：当四足机器人或无人机剧烈转身时，用相邻两拍的去偏陀螺均值和转到同一坐标系的去偏加计均值 $\tfrac{1}{2}(\tilde{\omega}_k + \tilde{\omega}_{k+1})-b_{g,i}$、$\tfrac{1}{2}\bigl(\Delta R_{ik}(\tilde{a}_k-b_{a,i})+\Delta R_{i,k+1}(\tilde{a}_{k+1}-b_{a,i})\bigr)$ 来推进增量，可在运动平滑时降低离散截断误差。
- **时间跨度控制**：仅考虑单轴连续加速度白噪声（谱密度 $q_a$）时，位置方差为 $q_a\Delta\tau_{ij}^3/3$。姿态误差和零偏还会带来其他随时间增长的项。因此相邻两关键帧的预积分跨度通常控制在 $0.1\sim 0.5\text{ s}$ 以内，并由相邻关键帧之间的随机游走残差 $b_{g,j}-b_{g,i}$ 与 $b_{a,j}-b_{a,i}$ 持续吸收缓慢的温度漂移，不应以数分钟为间隔才插入关键帧。

本节介绍了保持稀疏性的 Cholesky/QR 消元方法与流形上的 IMU 预积分，将 500 Hz 的惯导测量压缩为关键帧之间的 15 维预积分因子。然而，机器人在长时间运行中即使每秒只保留 5 到 10 个关键帧，数小时后节点数依然会上万。若要让局部里程计后端保持毫秒级的恒定计算开销，必须把视界限制在最近 $N$ 帧的**滑动窗口**内。当最老帧 $X_0$ 移出窗口时，如何处理连在 $X_0$ 上的约束而不丢失信息，将在下一节通过 Schur 补边缘化来解决。

> 导航： [上一节：5.1 从概率图模型到稀疏块状海森矩阵](./01_probabilistic_graph_to_sparse_hessian.md) | [全书目录](../../README.md) | [下一节：5.3 滑窗为何不能硬删旧帧：Schur 补边缘化](./03_sliding_window_and_schur_marginalization.md)
