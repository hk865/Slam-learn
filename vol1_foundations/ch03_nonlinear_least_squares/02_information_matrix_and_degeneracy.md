> 导航： [上一节：3.1 弹簧网络与高斯-牛顿](./01_spring_network_and_gauss_newton.md) | [全书目录](../../README.md) | [下一节：3.3 面对外点：鲁棒核与 IRLS](./03_robust_kernels_and_irls.md)

# 3.2 信息矩阵 H = J^T W J：特征值、零空间与几何退化

上一节得到了高斯-牛顿法方程 $H\,\delta x = -g$，其中 $H = J^\top W J \in \mathbb{R}^{n \times n}$ 称为**信息矩阵（Information Matrix）**，也常称为高斯-牛顿近似海森矩阵。在工程实践中，如果只将其视为凑出 $6\times 6$ 对称矩阵再交给线性求解器算出 $\delta x$ 的黑箱，当激光里程计进入笔直、光滑、缺少特征的长隧道时，定位就可能顺着隧道前后漂移，甚至连带引起滚转角偏差，而直接打印 $H$ 的元素往往难以看出原因。

本节将解剖 $H = J^\top W J$ 的内部结构，借助物理刚度与特征分解回答一个具体问题：如何定量判断系统在哪些方向上约束充分、在哪些方向上缺乏约束。

---

## 一、信息矩阵是“总刚度”，协方差矩阵是“总柔度”

继续沿用 3.1 节的弹簧网络类比。在当前最优估计点 $x^*$ 附近，如果已经到达了平衡位置（梯度 $g = J^\top W r \approx 0$），我们试探性地给系统施加一个微小偏移 $\delta x \in \mathbb{R}^n$。根据式 (3.4)，整张弹簧网的总势能相对最低点多出来的增量是：

$$
\Delta \tilde{F}(\delta x) = \tilde{F}(\delta x) - \tilde{F}(0) = \frac{1}{2}\, \delta x^\top H\, \delta x.
\tag{3.8}
$$

为了看清每条观测是怎么贡献出这个 $H$ 的，我们把 $H = J^\top W J$ 拆成逐条观测累加的形式。设第 $k$ 条观测的雅可比为 $J_k \in \mathbb{R}^{d_k \times n}$、权重为 $W_k = \Sigma_k^{-1} \in \mathbb{R}^{d_k \times d_k}$：

$$
H = \sum_{k=1}^{K} J_k^\top W_k J_k.
\tag{3.9}
$$

以点到平面观测（$d_k=1$）为例。假设只关注平移自由度 $\delta p \in \mathbb{R}^3$，第 $k$ 个激光点打在单位法向为 $n_k \in \mathbb{R}^3$ 的墙面上，观测方差为 $\sigma_k^2$，此时 $J_k = n_k^\top \in \mathbb{R}^{1\times 3}$，$W_k = \sigma_k^{-2}$，那么这一条观测往总信息矩阵的平移块里存入了一块小刚度：

$$
H_{k,pp} = \frac{1}{\sigma_k^2}\, n_k n_k^\top \in \mathbb{R}^{3\times 3}.
$$

这对应于沿着法向 $n_k$ 支起的一根单向弹簧：若顺着法向推动，弹簧会提供恢复力；若贴着墙面切向滑移（$\delta p \perp n_k$），则 $n_k^\top \delta p = 0$，这根弹簧提供的能量增量为零。

将房间里地板（$n_z$）、左右墙（$n_y$）与前后墙（$n_x$）上的所有单向弹簧按 (3.9) 式累加进同一个 $H$ 中，各个方向上的约束直接相加。因此每增加一条有效观测，信息矩阵的刚度便随之增大，这也是“信息矩阵”名称的由来。

而一旦我们要求估计结果的不确定度，在局部高斯线性近似 $p(x \mid z) \propto \exp\bigl(-\frac{1}{2}\delta x^\top H \delta x\bigr)$ 下，若 $H$ 正定，后验协方差矩阵就是信息矩阵的逆：

$$
\Sigma_x = H^{-1} \in \mathbb{R}^{n\times n}.
$$

在力学上，刚度矩阵的逆称为**柔度矩阵（Compliance Matrix）**。刚度 $H$ 越大，柔度 $\Sigma_x$ 越小，意味着微小的状态扰动就会引起较大的势能增量，系统在该方向上的不确定度较低；反之，若某个方向没有弹簧约束，刚度为零，柔度则趋于无穷大。

---

## 二、特征分解：把耦合的刚度拆成彼此正交的“主轴弹簧”

直接观察 $H$ 的非对角线元素往往难以判断约束强弱，因为传感器坐标系通常不与环境墙面坐标轴对齐，不同自由度（例如 $x$ 平移与 $y$ 平移，或滚转与横向平移）之间存在耦合。

由于 $W_k \succ 0$，矩阵 $H = J^\top W J$ 必然是实对称半正定矩阵。根据**实对称矩阵谱分解（特征分解）**定理，一定存在一组相互正交的单位方向向量 $v_1, v_2, \dots, v_n \in \mathbb{R}^n$（构成正交阵 $V = [v_1, \dots, v_n]$，$V^\top V = I_n$），可将 $H$ 对角化为：

$$
H = V \Lambda V^\top = \sum_{j=1}^{n} \lambda_j\, v_j v_j^\top,
\qquad
\Lambda = \operatorname{diag}(\lambda_1, \lambda_2, \dots, \lambda_n), \quad 0 \le \lambda_1 \le \lambda_2 \le \dots \le \lambda_n.
\tag{3.10}
$$

**在局部平衡点附近，无论原始观测弹簧如何斜向交错，整张弹簧网都等价于沿着 $n$ 个互成直角的“主轴方向 $v_j$”分别挂接了 $n$ 根互不干扰的独立弹簧，第 $j$ 根弹簧的等效劲度系数即为特征值 $\lambda_j$。**

将沿第 $k$ 个特征方向、步长为 $\alpha$ 的扰动 $\delta x = \alpha\, v_k$ 代入势能增量式 (3.8)，即可验证这一等价性：

$$
\Delta \tilde{F}(\alpha\, v_k) = \frac{1}{2} (\alpha\, v_k)^\top \left(\sum_{j=1}^n \lambda_j v_j v_j^\top\right) (\alpha\, v_k) = \frac{1}{2}\, \alpha^2 \lambda_k\, (v_k^\top v_k)^2 = \frac{1}{2}\, \lambda_k\, \alpha^2.
\tag{3.11}
$$

特别地，当沿着特征向量 $v_k$ 扰动单位距离（$\alpha = 1$）时，总代价增加 $\frac{1}{2}\lambda_k$。同时，在所有特征值都为正时，后验协方差 $\Sigma_x = H^{-1} = \sum_{j=1}^n \frac{1}{\lambda_j} v_j v_j^\top$ 也随之解耦，沿 $v_k$ 方向上的估计方差为 $\sigma_{v_k}^2 = \frac{1}{\lambda_k}$。

---

## 三、几何退化的数学实质：零空间与“走廊滑移”

有了式 (3.11)，**几何退化（Geometric Degeneration）**便可以表述为一个精确的数学事实：

> **当存在某个单位方向 $v_1$，使得 $H$ 在该方向上的特征值 $\lambda_1 \to 0$（理想情况下 $\lambda_1 = 0$，即 $v_1$ 落入 $H$ 的零空间 $\ker(H) = \{v : Jv = 0\}$）时，在当前线性化点沿 $v_1$ 作微小移动，加权残差的一阶变化很小（$\Delta \tilde{F} \approx 0$）。**

回到开篇那条光滑笔直的长走廊：假设走廊沿着世界系 $x$ 轴延伸，只有左右两面光滑竖直墙（法向 $\pm e_y$）和天花板、地面（法向 $\pm e_z$），前后两端通向无限远，没有任何垂直于 $x$ 轴的障碍物。将所有激光点代入式 (3.9) 的平移块里：

$$
H_{pp} = \sum_{k \in \text{左右墙}} \frac{1}{\sigma^2} e_y e_y^\top + \sum_{k \in \text{地顶}} \frac{1}{\sigma^2} e_z e_z^\top = \begin{bmatrix} 0 & 0 & 0 \\ 0 & N_y/\sigma^2 & 0 \\ 0 & 0 & N_z/\sigma^2 \end{bmatrix}.
$$

可以看到，$H_{pp}$ 的最小特征值 $\lambda_1 = 0$，对应的特征向量为走廊轴向 $v_1 = [1, 0, 0]^\top$。在该方向上，物理弹簧的刚度为零，仅靠这些观测无法确定有限的轴向方差。$1/\lambda_1\to\infty$ 是 $\lambda_1\to0^+$ 时的极限。

在实际工程中，激光点云带有毫米级的测距随机噪声，再加上墙面微小起伏或扫描线离散采样误差，$\lambda_1$ 通常不严格等于 $0$，而是一个极小的正数（例如其他方向特征值为 $10^5$，而 $\lambda_1 = 0.02$）。这会导致一种极具误导性的情况：矩阵在数值上“满秩可逆”，但求解出的位移步长 $\delta x_1 = -\frac{v_1^\top g}{\lambda_1}$ 中被除的是投影梯度，不能直接代入以毫米计的测距噪声。若采用正确白化、固定雅可比，且 $\lambda_1=0.02\,\mathrm{m}^{-2}$，轴向标准差为 $1/\sqrt{\lambda_1}\approx7.07\,\mathrm m$。

从物理上看，这相当于用两根高刚度钢丝从左右夹住积木，而前后方向仅连接了一根弹力极弱的细丝；此时传感器随机噪声在 $v_1$ 方向上的微小投影分量，就足以使积木沿光滑轨道产生大幅滑动。

进一步分析完整的六自由度（$6\times 6$）位姿信息矩阵 $H \in \mathbb{R}^{6\times 6}$ 时，还会遇到一个工程问题：**旋转与平移的量纲混叠**。在增量向量 $\delta\xi = [\delta\phi^\top, \delta p^\top]^\top$ 中，前三维 $\delta\phi$ 的单位是弧度（$\mathrm{rad}$），后三维 $\delta p$ 的单位是米（$\mathrm{m}$）。假设一束激光打在距离机器人 $30\,\mathrm{m}$ 远的墙面上，机器人原地旋转 $0.1\,\mathrm{rad}$（约 $5.7^\circ$）会使击中点横移 $30 \times 0.1 = 3\,\mathrm{m}$，而平移 $0.1\,\mathrm{m}$ 仅使墙面点移动 $0.1\,\mathrm{m}$。代入雅可比 $J_{k,\mathrm{pl}} = [({}^L p_k \times R^\top n_k)^\top,\; n_k^\top]$ 可知，数十米的旋转杠杆臂 ${}^L p_k$ 会使信息矩阵左上角旋转子块 $H_{\phi\phi}$ 的数值比右下角平移子块 $H_{pp}$ 大出 $30^2 = 900$ 倍甚至更多。

如果直接对量纲未对齐的完整 $6\times 6$ 矩阵 $H$ 做特征分解，大特征值主要由旋转方向主导，小特征值集中在平移通道；同时在非对称环境中，旋转与平移的交叉耦合项 $H_{\phi p}$ 会产生兼具弧度与米混合单位的斜向特征向量。此时若采用单一的固定数值阈值去截断 $\lambda_k$，容易将正常的平移方向误判为退化，或在发生旋转退化（如在完全球对称的穹顶内旋转无约束）时漏报。

因此，工程上（例如 Zhang et al. 2016 的解重映射方法与后续局部可定位性分析）可用舒尔补消去另一组变量，或先统一尺度再检查完整矩阵的特征值。尺度归一化本身不会消除交叉耦合。一旦发现某些特征方向满足 $\lambda_k < \epsilon_{\text{deg}}$，就在更新步中构造投影矩阵，将这些缺乏约束的弱方向在更新量中置零，仅沿特征值足够大的子空间更新 $\delta x$，并将退化方向的自由度留给 IMU、轮速计或视觉光流等其他模态补足。

---

## 四、把大矩阵捏小：变量消元与舒尔补的物理直觉

理解了刚度矩阵 $H$ 的结构后，本节最后介绍多变量 SLAM（如同时估计位姿与路标点，或滑窗边缘化）中常用的变量消元工具——**舒尔补（Schur Complement）消元**。

假设弹簧网中既包含核心状态 $u \in \mathbb{R}^{n_u}$（例如当前机器人的 6 维位姿），也包含一批暂时不希望留在方程中占据维度的辅助变量 $v \in \mathbb{R}^{n_v}$（例如仅在本帧观测到的局部平面参数，或已移出滑窗的历史帧）。将全部变量记为 $\delta x = [\delta u^\top, \delta v^\top]^\top$，高斯-牛顿法方程按分块形式可写为：

$$
\begin{bmatrix} H_{uu} & H_{uv} \\ H_{vu} & H_{vv} \end{bmatrix}
\begin{bmatrix} \delta u \\ \delta v \end{bmatrix}
=
-\begin{bmatrix} g_u \\ g_v \end{bmatrix},
\qquad (H_{vu} = H_{uv}^\top).
\tag{3.12}
$$

为了在不损失信息的前提下消去 $\delta v$、只保留核心变量 $\delta u$，可以先从第二行将 $\delta v$ 用 $\delta u$ 表示（前提是辅助变量自身受约束，即 $H_{vv} \succ 0$ 可逆）：

$$
H_{vu}\,\delta u + H_{vv}\,\delta v = -g_v \quad \Longrightarrow \quad \delta v = -H_{vv}^{-1}\bigl(g_v + H_{vu}\,\delta u\bigr).
$$

再把它代回第一行方程 $H_{uu}\,\delta u + H_{uv}\,\delta v = -g_u$：

$$
H_{uu}\,\delta u - H_{uv} H_{vv}^{-1}\bigl(g_v + H_{vu}\,\delta u\bigr) = -g_u.
$$

把含 $\delta u$ 的项归到左边，常数项移到右边，便得到了只剩核心变量 $\delta u$ 的低维等效法方程：

$$
\underbrace{\bigl(H_{uu} - H_{uv} H_{vv}^{-1} H_{vu}\bigr)}_{H_{\mathrm{eff}} \in \mathbb{R}^{n_u \times n_u}}\,\delta u = -\underbrace{\bigl(g_u - H_{uv} H_{vv}^{-1} g_v\bigr)}_{g_{\mathrm{eff}} \in \mathbb{R}^{n_u}}.
\tag{3.13}
$$

式 (3.13) 中的 $H_{\mathrm{eff}} = H_{uu} - H_{uv} H_{vv}^{-1} H_{vu}$ 称为**舒尔补矩阵**，具有明确的弹簧物理意义：
- $H_{uu}$ 表示“假设辅助变量 $v$ 固定不动时，核心变量 $u$ 感受到的总刚度”。
- 实际系统中 $v$ 并非固定不动。当推动 $u$ 时，通过交叉弹簧 $H_{vu}$ 相连的 $v$ 也会随之产生位移以分担部分受力。因此，系统展现给 $u$ 的有效刚度比固定 $v$ 时更小——**减去的对称半正定项 $H_{uv} H_{vv}^{-1} H_{vu}$ 正是释放 $v$ 的自由度所减少的刚度。**
- 求解出 $\delta u$ 后，将其代回 $\delta v = -H_{vv}^{-1}(g_v + H_{vu}\delta u)$ 即可恢复辅助变量的增量，所得解与消元前完全等价。

经过舒尔补消元后，得到的 $H_{\mathrm{eff}}$ 仍然是对称半正定的低维信息矩阵，同样适用前文的特征值、柔度与退化诊断方法。后续第 4 章的滑窗边缘化、第 5 章因子图与第 9 章激光平面 BA 均会用到式 (3.13) 的消元形式。

至此，我们通过特征分解与舒尔补掌握了信息矩阵 $H$ 的刚度结构、零空间退化诊断与变量消元方法。但上述推导均假设所有观测服从高斯分布；当室外场景出现横穿视野的车辆或晃动的树枝时，错误关联会产生极大的残差并主导二次目标函数，下一节将介绍如何通过鲁棒核函数与迭代重加权最小二乘抑制外点（Outlier）的影响。

> 导航： [上一节：3.1 弹簧网络与高斯-牛顿](./01_spring_network_and_gauss_newton.md) | [全书目录](../../README.md) | [下一节：3.3 面对外点：鲁棒核与 IRLS](./03_robust_kernels_and_irls.md)
