> 导航： [上一节：8.3 分布到分布（GICP）与球坐标不确定度传播](../ch08_geometry_and_matching/03_gicp_and_voxelmap_uncertainty.md) | [全书目录](../../README.md) | [下一节：9.2 不是点越多越准：信息矩阵贡献选点与早停](./02_information_point_selection.md)

# 9.1 大平面的隐性陷阱：共享面误差过自信与 10 标量消元

机器人驶入地下车库或长走廊时，眼前往往是一整面宽阔的混凝土墙，或者脚下延展着平坦的水泥地面。一帧 64 线激光雷达扫描过去，单单这一面墙就可能落下 $m = 500$ 个有效点，而走廊另一侧真正用来约束航向和纵向位置的柱角、门框上，总共也许只有二三十个点。

按照上一章推导的点到面残差框架，很自然的做法是把这 $m$ 个点与地图 $\mathcal{M}$ 中的同一面墙关联起来，写出每个点的残差 $r_{ik}(\mathcal{X},\mathcal{M})$，设定单点测距标准差 $\sigma$，然后把 $m$ 个平方项直接相加送入优化器。实际运行中常会观察到这样的现象：机器人经过大面积白墙时，位姿协方差报告“法向精度已达到亚毫米级”，而系统随后把微小的墙面翘曲、标定残差或地图截距偏移当作精确观测，反过来把 IMU 原本可靠的俯仰角和横滚角拉偏。

问题不在于求导写错，而在于一个常见的统计建模错误：**把共享同一个地图平面的 $m$ 个点，当成了 $m$ 次互相独立的证据。** 本节先用一维模型量化这种过自信，再给出既保留计算效率、又消去共享误差的处理方法。

---

## 一、为什么 500 个点不能提供 500 倍信息量

先看最简单的一维模型。设状态只有一个标量——机器人沿墙面法向 $n \in \mathbb{S}^2$ 的平移增量 $\delta x_\perp$。当前帧在墙面 $\pi$ 上采到了 $m$ 个点 ${}^L p_{ik} \in \mathbb{R}^3$（$k=1,\dots,m$），每个点自身的激光测距噪声互相独立，记为 $\epsilon_k \sim \mathcal{N}(0, \sigma^2)$。

但地图 $\mathcal{M}$ 中存放的这面墙本身并不是真值，它是由历史帧拟合出来的。即使先不考虑法向误差，这面墙沿法向的截距位置也带有一个系统偏移误差 $b \sim \mathcal{N}(0, \tau^2)$。只要这 $m$ 个点匹配到同一片墙体，第 $k$ 个点的点到面残差就包含两部分误差：

$$
r_{ik}(\mathcal{X}, \mathcal{M}) = n^\top \bigl(R_i\,{}^L p_{ik} + p_i - q\bigr) = \delta x_\perp + \epsilon_k + b, \qquad k=1,\dots,m.
$$

关键在于：$\epsilon_1, \dots, \epsilon_m$ 是各点独立抽取的，而 $b$ 是所有 $m$ 个点共用的同一个误差。把 $m$ 个残差堆成向量 $r \in \mathbb{R}^m$，任意两点 $k \ne l$ 之间的协方差都不再是零，而是 $\mathbb{E}[(\epsilon_k + b)(\epsilon_l + b)] = \tau^2$。于是联合残差协方差矩阵 $C_r \in \mathbb{R}^{m\times m}$ 呈现“对角线加秩一全 1 矩阵”的结构：

$$
C_r = \sigma^2 I_m + \tau^2 \mathbf{1}\mathbf{1}^\top \in \mathbb{R}^{m\times m},
$$

其中 $\mathbf{1} = [1, \dots, 1]^\top \in \mathbb{R}^m$。此时该模型的雅可比就是列向量 $J = \mathbf{1} \in \mathbb{R}^{m\times 1}$，因此正规方程 $H = J^\top C_r^{-1} J$ 给出的法向总信息量（Fisher 信息）为 $\mathcal{I}_m = \mathbf{1}^\top C_r^{-1} \mathbf{1}$。

利用 Sherman–Morrison 求逆公式展开 $C_r^{-1}$：

$$
C_r^{-1} = \frac{1}{\sigma^2} I_m - \frac{\tau^2 / \sigma^4}{1 + m \tau^2 / \sigma^2} \mathbf{1}\mathbf{1}^\top.
$$

左右同时乘以 $\mathbf{1}^\top$ 和 $\mathbf{1}$，注意到 $\mathbf{1}^\top \mathbf{1} = m$，得到：

$$
\mathcal{I}_m = \frac{m}{\sigma^2} - \frac{m^2 \tau^2}{\sigma^2(\sigma^2 + m\tau^2)} = \frac{m}{\sigma^2 + m\tau^2}.
$$

从特征谱的角度看，这个结果有直接的几何解释。矩阵 $C_r = \sigma^2 I_m + \tau^2 \mathbf{1}\mathbf{1}^\top$ 有两个特征空间：沿全 1 方向 $\frac{1}{\sqrt{m}}\mathbf{1}$（对应所有点共同起伏的“整体墙面平移模态”），特征值被放大到 $\sigma^2 + m\tau^2$；在与 $\mathbf{1}$ 正交的其余 $m-1$ 个方向（对应点与点之间的局部凹凸差异），特征值保持为 $\sigma^2$。机器人整帧法向平移的雅可比正好与 $\mathbf{1}$ 平行，因此它只能利用那一条被共用误差 $\tau^2$ 削弱的模态，得不到其余 $m-1$ 个正交方向上的信息。

也可以从样本均值直观验证：把 $m$ 个点求平均，独立噪声的方差降为 $\sigma^2 / m$，但共用截距偏差 $b$ 不会因为求平均而抵消，它的方差 $\tau^2$ 保持不变。总均值方差就是 $\sigma^2/m + \tau^2$，其倒数正是上式。

代入一组典型激光雷达数值，取单点测距标准差 $\sigma = 20\text{ mm}$，地图墙面偏移标准差 $\tau = 10\text{ mm}$：
- 若按联合协方差如实计算，$m=100$ 个点给出的等效标准差为 $\sqrt{0.02^2/100 + 0.01^2} \approx 10.20\text{ mm}$；即使把点数增加到 $m = \infty$，信息量也存在上限 $\lim_{m\to\infty}\mathcal{I}_m = 1/\tau^2$，等效标准差不可能低于 $10.00\text{ mm}$。
- 若把边际方差 $\sigma^2 + \tau^2$ 当作“每点独立方差”，写成 $H = \sum_{k=1}^m \frac{1}{\sigma^2+\tau^2} J_k^\top J_k$，那么 $m=100$ 时系统报告的后验标准差会变成 $\sqrt{(20^2+10^2)/100} \approx 2.24\text{ mm}$，信息量被夸大了约 $20.8$ 倍；到了 $m=500$ 个点时，信息量虚高超过 $100$ 倍。

这种虚高在多传感器融合中会直接造成姿态偏差。正常情况下，IMU 预积分对短时俯仰角和横滚角的预测相当稳健；但只要墙面有轻微的曲面起伏，或者外参存在 $0.2^\circ$ 的微弱误差，虚假的 $500\times$ 法向刚度就会在正规方程 $H = J^\top W J$ 中压倒 IMU 先验，把姿态拉向有偏差的墙面。

> **一个容易走偏的“修法”：只保留质心**
>
> 既然 $500$ 个点在法向平移上等价信息量有上限，能不能干脆把墙上 $500$ 个点平均成一个质心 $\bar{p}$，再赋予它 $1/(\sigma^2/m + \tau^2)$ 的权重？
>
> 不行。取一个只有两点的极简水平地面：$p_1 = [-L, 0, 0]^\top$、$p_2 = [L, 0, 0]^\top$，法向 $n = [0, 0, 1]^\top$，当前姿态 $R_i = I_3$。只看绕 $y$ 轴俯仰 $\delta\phi_y$ 与垂向平移 $\delta p_z$，两点各自的雅可比行是 $[-L, 1]$ 和 $[L, 1]$，信息矩阵为 $\operatorname{diag}(2L^2, 2)$。若先把两点缩成质心 $\bar{p}=[0,0,0]^\top$ 再赋双倍权重，雅可比变成 $[0, 1]$，信息矩阵退化为 $\operatorname{diag}(0, 2)$，俯仰角方向的信息变为零。
>
> **点数受共享误差封顶，不等于面内空间跨度可以丢弃；采样冗余与旋转杠杆臂必须分开处理。**

本节得到两点结论：共享误差使同一平面能提供的法向信息存在上限；而面内空间跨度提供的旋转约束不能丢弃。下一节先处理计算量问题：在保留面内跨度的前提下，能否避免逐点遍历。

---

## 二、固定平面下的 10 标量充分统计量压缩

上一节说明面片不能压缩成一个质心。本节回答：对同一面墙上的 $m$ 个点，是否每一轮高斯–牛顿迭代都必须遍历全部 $m$ 个点、计算 $m$ 次雅可比再累加。

答案是不需要。先看地图平面 $\pi = (n, q)$ 暂时固定、各点权重 $w_k > 0$ 且点面关联在当前线性化迭代内不变的情形。令源点在激光系 $L$（或已配准外参后的局部系）的齐次坐标为：

$$
z_k = \begin{bmatrix} {}^L p_{ik} \\ 1 \end{bmatrix} \in \mathbb{R}^4.
$$

在全书统一的右扰动约定 $X_i \boxplus \delta\xi_i = \bigl(R_i \exp([\delta\phi_i]_\times),\, p_i + \delta p_i\bigr)$ 下，设增量向量为 $\delta\xi_i = [\delta\phi_i^\top,\, \delta p_i^\top]^\top \in \mathbb{R}^6$（前三行旋转、后三行平移）。将 $\exp([\delta\phi_i]_\times) \approx I_3 + [\delta\phi_i]_\times$ 代入点到面残差：

$$
\begin{aligned}
r_{ik}(\mathcal{X}\boxplus\delta\xi_i, \mathcal{M})
&= n^\top \Bigl( R_i (I_3 + [\delta\phi_i]_\times)\,{}^L p_{ik} + p_i + \delta p_i - q \Bigr) \\
&\approx n^\top(R_i\,{}^L p_{ik} + p_i - q) + \bigl(p_{ik} \times R_i^\top n\bigr)^\top \delta\phi_i + n^\top \delta p_i.
\end{aligned}
$$

注意向量叉乘的代数恒等式：$({}^L p_{ik} \times R_i^\top n) = -[R_i^\top n]_\times \,{}^L p_{ik}$。利用齐次坐标 $z_k$，零阶残差 $r_{ik}$ 和 $6\times 1$ 的雅可比转置 $J_{ik}^\top$ 都可以与具体的点坐标 ${}^L p_{ik}$ 分离，写成只依赖当前位姿 $X_i$ 与平面 $(n, q)$ 的双线性形式：

$$
r_{ik} = a^\top z_k, \qquad J_{ik}^\top = B z_k,
$$

其中：

$$
a = \begin{bmatrix} R_i^\top n \\ n^\top (p_i - q) \end{bmatrix} \in \mathbb{R}^4,
\qquad
B = \begin{bmatrix} -[R_i^\top n]_\times & 0_{3\times 1} \\ 0_{3\times 3} & n \end{bmatrix} \in \mathbb{R}^{6\times 4}.
$$

核对维度和符号：$B \in \mathbb{R}^{6\times 4}$ 乘以 $z_k \in \mathbb{R}^4$，前 3 行为 $-[R_i^\top n]_\times \,{}^L p_{ik} = {}^L p_{ik} \times (R_i^\top n)$，后 3 行为 $n$，与上面的逐点雅可比转置一致。

现在把这 $m$ 个点对正规方程的贡献全部加起来：

$$
H_g = \sum_{k=1}^m w_k J_{ik}^\top J_{ik} = B \left(\sum_{k=1}^m w_k z_k z_k^\top\right) B^\top = B M B^\top \in \mathbb{R}^{6\times 6},
$$

$$
b_g = -\sum_{k=1}^m w_k J_{ik}^\top r_{ik} = -B M a \in \mathbb{R}^6,
\qquad
E_g = \sum_{k=1}^m w_k r_{ik}^2 = a^\top M a \in \mathbb{R}.
$$

这里出现的 $M = \sum_{k=1}^m w_k z_k z_k^\top \in \mathbb{R}^{4\times 4}$ 是一个仅依赖局部点坐标和权重、**完全不依赖当前位姿 $X_i$** 的 $4\times 4$ 实对称矩阵：

$$
M = \begin{bmatrix}
\sum w_k\,{}^L p_{ik}\,{}^L p_{ik}^\top & \sum w_k\,{}^L p_{ik} \\
\sum w_k\,{}^L p_{ik}^\top & \sum w_k
\end{bmatrix} \in \mathbb{R}^{4\times 4}.
$$

由于对称性，$4\times 4$ 矩阵只有 $4\times 5 / 2 = 10$ 个独立标量：1 个总权重、3 个一阶矩、6 个独立二阶矩。与只存质心不同，这 6 个二阶矩完整保留了点云在墙面内部张开的协方差椭圆，因而对给定的点簇、权重和共享平面，能精确重建该点簇的旋转信息块。

只要点面关联与权重固定，后续无论高斯–牛顿迭代多少轮，计算该面片的 $6\times 6$ 海森阵、梯度和代价都只需要操作这个 $4\times 4$ 矩阵 $M$，复杂度从 $O(m)$ 降到 $O(1)$。这正是后来 BALM2 将多帧点簇压缩为二阶充分统计量的单帧固定地图特化版。

本节用 10 个标量消除了逐点迭代的计算冗余，但权重仍按独立点设定。下一节在保持这一 $4\times 4$ 结构的前提下，消去共享面误差。

---

## 三、用 Woodbury / Schur 补在 $3\times 3$ 空间消去共享面误差

10 标量矩阵 $M$ 解决了计算冗余，但如果仍把 $w_k$ 简单设为独立权重，第一节指出的 500 个点的过自信依然存在。本节回答：怎样在不破坏 10 标量压缩结构的前提下，把整块平面共享的法向误差和截距误差一起消元。

做法是把平面 $\pi = (n, q)$ 本身的不确定度显式参数化。记 $E \in \mathbb{R}^{3\times 2}$ 为单位法向 $n$ 的正交切基（满足 $E^\top n = 0,\; E^\top E = I_2$）。在 $\mathbb{S}^2 \times \mathbb{R}$ 上给该平面施加一个三维局部扰动向量 $\eta = [\delta\nu_1,\, \delta\nu_2,\, \delta h]^\top \in \mathbb{R}^3$，对应法向微扰 $\delta n = E \delta\nu$ 以及参考点沿法向的截距偏移 $\delta q = n\,\delta h$。

对第 $k$ 个点，世界系落点为 $x_{ik} = R_i\,{}^L p_{ik} + p_i$。将平面扰动 $\eta$ 代入点到面残差的一阶展开：

$$
\delta_\eta r_{ik} = \delta n^\top (x_{ik} - q) - n^\top \delta q = (x_{ik} - q)^\top E\,\delta\nu - \delta h.
$$

把 $x_{ik} - q = R_i\,{}^L p_{ik} + (p_i - q)$ 拆开写进齐次坐标 $z_k = [{}^L p_{ik}^\top,\, 1]^\top$ 里，可以看到所有 $m$ 个点关于共享面参数 $\eta$ 的雅可比矩阵 $U \in \mathbb{R}^{m\times 3}$ 同样能和 $z_k$ 分离：

$$
\delta_\eta r_{ik} = z_k^\top F \eta, \qquad
F = \begin{bmatrix} R_i^\top E & 0_{3\times 1} \\ (p_i - q)^\top E & -1 \end{bmatrix} \in \mathbb{R}^{4\times 3}, \qquad
U = Z F \in \mathbb{R}^{m\times 3},
$$

其中 $Z \in \mathbb{R}^{m\times 4}$ 是把 $z_k^\top$ 按行堆叠的矩阵。

现在，令每个点自身的独立测距与外参白噪声方差组成对角阵 $D_r = \operatorname{diag}(\sigma_1^2, \dots, \sigma_m^2) \in \mathbb{R}^{m\times m}$。$D_r$ 中不应再混入平面参数 $\pi$ 的边际方差，否则同一误差会被计算两次。共享平面参数 $\eta$ 的先验协方差记为正定矩阵 $\Sigma_\pi \in \mathbb{R}^{3\times 3}$，包含法向两维不确定度与截距一维不确定度。于是这 $m$ 个点的联合残差协方差矩阵为：

$$
C_r = D_r + U \Sigma_\pi U^\top = D_r + Z F \Sigma_\pi F^\top Z^\top \in \mathbb{R}^{m\times m}.
$$

需要计算的是加权后的有效二阶矩矩阵 $M_{\text{eff}} = Z^\top C_r^{-1} Z \in \mathbb{R}^{4\times 4}$。这里不需要直接求 $m\times m$ 稠密矩阵 $C_r$ 的逆，而是利用 Woodbury 矩阵求逆引理展开 $C_r^{-1}$：

$$
C_r^{-1} = D_r^{-1} - D_r^{-1} U \bigl( \Sigma_\pi^{-1} + U^\top D_r^{-1} U \bigr)^{-1} U^\top D_r^{-1}.
$$

左右分别乘以 $Z^\top$ 和 $Z$，记独立噪声加权后的原始 10 标量矩为 $M = Z^\top D_r^{-1} Z \in \mathbb{R}^{4\times 4}$，注意到 $Z^\top D_r^{-1} U = Z^\top D_r^{-1} Z F = M F$ 且 $U^\top D_r^{-1} U = F^\top M F$，得到消元闭式：

$$
M_{\text{eff}} = M - M F \bigl( \Sigma_\pi^{-1} + F^\top M F \bigr)^{-1} F^\top M \in \mathbb{R}^{4\times 4}.
$$

随后只需用 $M_{\text{eff}}$ 替换掉上一节公式里的 $M$，即得到无过自信的位姿正规矩阵 $H_g = B M_{\text{eff}} B^\top$、右端项 $b_g = -B M_{\text{eff}} a$ 以及马氏残差平方和 $E_g = a^\top M_{\text{eff}} a$。

从因子图的角度看，这一步 Woodbury 消元可以还原成一个显式的局部增广求解。在当前帧的最小二乘里把共享平面扰动 $\eta \in \mathbb{R}^3$ 当作临时辅助变量，加上它的先验信息 $\Sigma_\pi^{-1}$，与位姿增量 $\delta\xi_i \in \mathbb{R}^6$ 联立组成 $(6+3)\times(6+3)$ 的增广正规方程：

$$
\begin{bmatrix} H_{\xi\xi} & H_{\xi\eta} \\ H_{\eta\xi} & H_{\eta\eta} + \Sigma_\pi^{-1} \end{bmatrix}
\begin{bmatrix} \delta\xi_i \\ \eta \end{bmatrix}
=
\begin{bmatrix} b_\xi \\ b_\eta \end{bmatrix},
$$

其中 $H_{\xi\xi} = B M B^\top$、$H_{\xi\eta} = B M F$、$H_{\eta\eta} = F^\top M F$，右端项为 $b_\xi = -B M a$ 与 $b_\eta = -F^\top M a$。利用块矩阵高斯消元（Schur 补）把辅助变量 $\eta$ 消去，留下的位姿边际方程左侧系数矩阵正好是：

$$
H_{\text{eff}} = H_{\xi\xi} - H_{\xi\eta}\bigl(H_{\eta\eta} + \Sigma_\pi^{-1}\bigr)^{-1} H_{\eta\xi}
= B \Bigl[ M - M F \bigl(\Sigma_\pi^{-1} + F^\top M F\bigr)^{-1} F^\top M \Bigr] B^\top = B M_{\text{eff}} B^\top,
$$

右端项也严格化简为 $-B M_{\text{eff}} a$。两种写法代数上相等，含义也相互对应：先用局部面误差模型按联合协方差 $C_r^{-1}$ 求加权，等价于在线性化点处同时微调地图平面的法向与截距来适应当前点云，再把调整后的有效刚度返还给位姿。

无论这面墙上有 $500$ 个点还是 $50{,}000$ 个点，只要先累加出 10 标量矩 $M$，后续消除共享面相关性只需求解一个 $3\times 3$ 线性系统 $\Sigma_\pi^{-1} + F^\top M F$。这样在不增加逐点计算的前提下处理了过自信问题。

实际实现时还需注意两条边界：

第一，如果同一面物理墙体横跨了多个地图体素格，必须让这些体素指向同一个逻辑平面标识（共同的 $\pi$ 与 $\Sigma_\pi$），否则按网格切块后又会把它变成多个“伪独立平面”。

第二，该消元复现的是固定关联、固定鲁棒权重下的单帧正规方程，一旦在迭代过程中更换了点面归属或重算了鲁棒核权重，就必须按新权重重新累加 $M$。

此外，若多面墙本身源于同一段存在漂移的历史轨迹，本节公式只消去了同一平面的内部相关性，跨平面的长期轨迹相关性仍需留待后端全局因子图或平面光束平差处理。

至此，单个平面内的过自信与计算冗余都得到了处理。下一节转向另一个问题：最近邻查找和关联本身开销很大时，应该挑选哪些点进入优化。

> 导航： [上一节：8.3 分布到分布（GICP）与球坐标不确定度传播](../ch08_geometry_and_matching/03_gicp_and_voxelmap_uncertainty.md) | [全书目录](../../README.md) | [下一节：9.2 不是点越多越准：信息矩阵贡献选点与早停](./02_information_point_selection.md)
