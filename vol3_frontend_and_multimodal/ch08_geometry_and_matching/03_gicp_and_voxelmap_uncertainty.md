> 导航： [上一节：8.2 点到面、PCA 谱间隔与 LOAM 边面特征](./02_point_to_plane_loam_and_pca.md) | [全书目录](../../README.md) | [下一节：9.1 大平面的隐性陷阱：共享面误差过自信](../ch09_planes_selection_and_degeneracy/01_shared_plane_overconfidence.md)

# 8.3 分布到分布（GICP）与带球坐标不确定度传播的 Scan-to-Map（VoxelMap）

在 8.2 节中，我们分析了点到面残差在法向投影降维上的效果与代价。回顾该方法，工程上仍存在两处假设过于简化的不足：

第一，点到面是一套“非黑即白”且单边不对称的几何假设：要么通过阈值把一块点判定为“平面”并算出一个单向法向量 $n_k$，要么直接丢弃；而且模型默认只有地图侧有表面形状，当前帧的源点 $p_k$ 只是一个没有体积、没有误差方向、与测量距离（2 米或 50 米）无关的理想质点。

第二，现实中的激光雷达点并非等精度采样。打在 $2\text{ m}$ 远正对墙面上的点，和打在 $35\text{ m}$ 远斜掠路边墙面上的点，在真实物理测量上的方差相差数十倍。把它们全都赋以相同权重 $w_k = 1$ 代入 $H = J^\top W J$，远处的大噪声点就会与近处的高精度点具有相同的权重。

本节分两步将前端几何配准推广到概率视角：先讨论如何用局部协方差椭球统一几何配准模型，再分析如何从传感器底层的球坐标物理噪声出发，将测量误差方差传播到每一条 Scan-to-Map 残差中。

---

## 一、分布到分布的代数统一：广义 ICP（GICP, RSS 2009）

早期的 **NDT（Normal Distributions Transform, Biber & Straßer, IEEE/RSJ IROS 2003）** 最先尝试摆脱单纯的几何点对：它把目标空间划成体素格，在每个格子里拟合出一个局部三维高斯分布 $(\mu, \Sigma)$，让当前帧的点去最大化自己落入目标高斯密度里的概率。这相当于迈出了“点到分布”的第一步，但它依然受限于固定网格的边界离散不连续，且单侧依然把源点看作无噪声质点。

2009 年，Segal、Haehnel 与 Thrun（RSS 2009）提出了**广义 ICP（Generalized-ICP, GICP）**，将双侧表面局部几何统一进了同一个概率框架。

GICP 的生成模型假设很自然：我们实际扫到的源点 $p_k \in \mathbb{R}^3$ 和目标点 $q_k \in \mathbb{R}^3$，并非刚性表面上的无噪真值，而是各自从一块真实局部表面周围的高斯分布中独立抽出的带噪观测：

$$
p_k \sim \mathcal{N}(\hat{p}_k,\; C_k^P), \qquad q_k \sim \mathcal{N}(\hat{q}_k,\; C_k^Q),
$$

其中 $\hat{p}_k, \hat{q}_k$ 为理想的无噪表面点，而 $C_k^P, C_k^Q \in \mathbb{R}^{3\times 3}$ 是两侧点各自利用邻域 $K$ 近邻算出的局部协方差矩阵（直观上就是两只贴合在各自表面上的三维扁平椭球）。

在当前待估刚体变换 $X_i = (R_i, p_i) \in \mathrm{SE}(3)$ 下，考察三维点对向量差：

$$
d_k = R_i p_k + p_i - q_k \in \mathbb{R}^3.
$$

当位姿完全正确对齐时，理想无噪点对恰好重合（$R_i \hat{p}_k + p_i - \hat{q}_k = 0$）。因为源点协方差 $C_k^P$ 经旋转 $R_i$ 转入目标系后变为 $R_i C_k^P R_i^\top$，且两侧采样相互独立，观测残差向量 $d_k$ 便服从零均值、联合协方差为 $\Sigma_{d_k}(R_i)$ 的高斯分布：

$$
d_k \sim \mathcal{N}\Bigl(0,\; C_k^Q + R_i C_k^P R_i^\top\Bigr).
$$

GICP 选取马氏距离平方和作为配准代价

$$
\min_{R_i, p_i} \sum_{k=1}^K d_k^\top \Bigl( C_k^Q + R_i C_k^P R_i^\top \Bigr)^{-1} d_k.
$$

若严格按上述高斯模型写负对数似然，每项还含 $\tfrac12\log\det\Sigma_{d_k}(R_i)$，二次项也要乘 $\tfrac12$。联合协方差的行列式一般随旋转变化。若在单步更新中冻结它，这个对数项才可以作为常数略去。

只需看两个极限情况，就能明白为什么它叫“广义 ICP”：

1. **令 $C_k^P = 0,\; C_k^Q = \sigma^2 I_3$**：联合协方差矩阵退化为标量倍单位阵，马氏距离退化为 $\frac{1}{\sigma^2}\|R_i p_k + p_i - q_k\|_2^2$ ——点到点 ICP；
2. **令目标点呈薄盘、源点无形状**：设目标局部正交坐标架为 $B_k^Q = [n_k, e_{1k}, e_{2k}] \in \mathrm{SO}(3)$，把表面法向 $n_k$ 方向的方差压扁为一个极小正数 $\epsilon \ll 1$，沿着切面允许自由滑动的方差保留为 $1$：
   $$
   C_k^Q = B_k^Q \begin{bmatrix} \epsilon & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & 1 \end{bmatrix} (B_k^Q)^\top, \qquad C_k^P = 0.
   $$
   求逆后主特征项是 $\frac{1}{\epsilon} n_k n_k^\top$，于是目标函数在 $\epsilon \to 0$ 时以 $\frac{1}{\epsilon}(n_k^\top d_k)^2$ 主导——这正是点到面 ICP。

而 GICP 最具优势的形态，是当两边都贴成扁平椭球时的**面到面（Plane-to-Plane）**模式。若旋转后两面法向一致，联合矩阵 $C_k^Q + R_i C_k^P R_i^\top$ 在共同法向上方差很小，沿法向的偏差受到高权重惩罚，切向滑动则代价较小。若法向不一致，需重新考察协方差之和的主方向。

> **正则化与退化掩盖的界限**：工程实现 GICP 时，不能直接拿原始秩亏或奇异的近邻协方差去求逆，常规做法是把最小特征值人为替换或钳位为 $\epsilon$（例如 $\epsilon = 10^{-3}$）。给联合协方差加上 $\epsilon I_3$，正特征值方向的权重由 $1/\lambda$ 降为 $1/(\lambda+\epsilon)$，法向相对切向的权重优势减弱。固定对应下，有限的切向权重也能使平移块满秩，掩盖长走廊中的几何退化。“求解器防除零的数值稳定项”与“场景真实几何支持度”必须分开记账。

GICP 通过局部邻域点云构造了双侧表面协方差椭球；下一节将进一步追本溯源，从激光雷达底层的球坐标测量模型出发，定量刻画单个测量点自身的物理误差分布。

---

## 二、追本溯源到传感器物理层：VoxelMap 的球坐标不确定度传播

虽然 GICP 用局部邻域点算出了几何形状椭球 $C_k^P$，但它依然没有回答一个物理问题：传感器测量得到的单个点，其自身的位置测量不确定度有多大、具有怎样的方向性？

回到激光雷达发射激光脉冲的真实物理过程。激光雷达原生测量的并不是直角坐标 $(x,y,z)$，而是一个极坐标/球坐标测量三元组：沿发射射线方向测得的**距离 $\rho \in \mathbb{R}_{>0}$**（伴随测距高斯噪声 $\delta\rho \sim \mathcal{N}(0, \sigma_\rho^2)$），以及光电编码器/微振镜提供的**方位角与俯仰角**，等效于单位发射方向向量 $\omega \in \mathbb{S}^2$ 上的二维切空间角抖动 $\delta\theta_\omega \sim \mathcal{N}(0, \Sigma_\omega)$（典型可写为双向角方差 $\Sigma_\omega = \operatorname{diag}(\sigma_\alpha^2, \sigma_\beta^2)$，例如角度标准差 $\sigma_{\mathrm{ang}} = 0.05^\circ$）。

在雷达局部坐标系 $L$ 下，测量点的坐标为：

$$
p_k^L = \rho\,\omega \in \mathbb{R}^3.
$$

沿着这一物理映射关系，把球坐标噪声精确地一阶传播到三维直角坐标空间。设 $N_\omega = [e_{\omega 1}, e_{\omega 2}] \in \mathbb{R}^{3\times 2}$ 是垂直于射线 $\omega$ 的二维标准正交切基（满足 $\omega^\top N_\omega = 0$、$N_\omega^\top N_\omega = I_2$）。当发生微小的测距抖动 $\delta\rho$ 和切向角抖动 $\delta\theta_\omega \in \mathbb{R}^2$ 时，单位方向的一阶扰动为 $\delta\omega \approx N_\omega \delta\theta_\omega$，代入 $p_k^L = \rho\,\omega$ 做一阶全微分（略去高阶交叉小量 $\delta\rho\,\delta\omega$）：

$$
\delta p_k^L \approx \omega\,\delta\rho + \rho\,N_\omega\,\delta\theta_\omega
= \underbrace{\begin{bmatrix} \omega, & \rho N_\omega \end{bmatrix}}_{A_k \in \mathbb{R}^{3\times 3}} \begin{bmatrix} \delta\rho \\ \delta\theta_\omega \end{bmatrix}.
$$

假定测距噪声与测角噪声相互独立，利用协方差线性传播律 $\Sigma_y = A \Sigma_x A^\top$，得出 **VoxelMap**（Yuan et al., IEEE RA-L 2022）中采用的激光点局部测量协方差阵：

$$
\Sigma_{p_k^L} = A_k \begin{bmatrix} \sigma_\rho^2 & 0 \\ 0 & \Sigma_\omega \end{bmatrix} A_k^\top = \sigma_\rho^2\,\omega\omega^\top + \rho^2\,N_\omega \Sigma_\omega N_\omega^\top \in \mathbb{R}^{3\times 3}.
$$

代入一组真实物理参数，观察距离 $\rho$ 在该公式中的放大效应：取典型多线机械雷达 $\sigma_\rho = 20\text{ mm}$、$\sigma_{\mathrm{ang}} = 0.05^\circ \approx 8.727\times 10^{-4}\text{ rad}$。
- 当物体在 $\rho = 5\text{ m}$ 处时：切向位置标准差为 $\rho\sigma_{\mathrm{ang}} \approx 4.36\text{ mm}$，此时横向不确定度方差仅占测距方差的 $(\rho\sigma_{\mathrm{ang}})^2 / \sigma_\rho^2 \approx 0.0476$，点误差主要由沿激光束的测距噪声主导（沿射线拉长的细长分布）；
- 当激光打到 $\rho = 30\text{ m}$ 处的远处建筑时：$\rho^2$ 的放大效应使切向位置标准差增至 $\rho\sigma_{\mathrm{ang}} \approx 26.18\text{ mm}$，横向方差已经达到测距方差的 $1.71$ 倍。原本沿射线拉长的误差椭球，在远距离转变为垂直于射线方向展开的扁平分布。

此外，当这束激光以大掠射角斜擦过地面时，射线本身接近水平，即使垂直光束方向的测角误差 $\rho\sigma_{\mathrm{ang}}$ 只有两厘米，斜投到几乎水平的地面法向 $e_z$ 上也会直接表现为高度噪声。下一节的联合方差公式将把这一投影效应自动纳入权重计算。

---

## 三、Scan-to-Map 残差的完整总方差合成

把 7.2 节在地图体素里维护好的概率平面参数，和本节刚才推导出的点测量物理协方差，在当前位姿 $X_i = (R_i, p_i)$ 下合二为一，就构成了现代概率 Scan-to-Map 配准（如 `VoxelMap`）的信息矩阵加权核心。

回忆第 $k$ 个雷达点落入某体素匹配到的历史地图平面参数 $\pi = (n, q_0)$（平面单位法向 $n \in \mathbb{S}^2$，平面质心锚点 $q_0 \in \mathbb{R}^3$）。在 7.2 节建图阶段，通过历史点世界协方差的微扰传递，地图已经随身记下了这组平面参数的联合估计协方差 $\Sigma_{\pi} = \Sigma_{n,q_0} \in \mathbb{R}^{6\times 6}$（或局部切基三维协方差）。

在当前估计位姿 $X_i = (R_i, p_i)$ 下，先算出转换后的世界系点坐标 ${}^W p_k = R_i p_k^L + p_i$，标量点到面残差为：

$$
r_{ik} = n^\top ({}^W p_k - q_0) = n^\top (R_i p_k^L + p_i - q_0) \in \mathbb{R}^1.
$$

现在固定待求位姿 $X_i$，来看观测侧所有的误差来源（包括当前帧点局部测量误差 $\delta p_k^L$、历史地图法向不确定度 $\delta n$ 与平面中心不确定度 $\delta q_0$）如何一阶线性地传播到标量残差 $r_{ik}$ 中。对上式取一阶全微分：

$$
\delta r_{ik}^{\mathrm{noise}}
= ({}^W p_k - q_0)^\top \delta n - n^\top \delta q_0 + n^\top R_i\,\delta p_k^L
= \underbrace{\begin{bmatrix} ({}^W p_k - q_0)^\top, & -n^\top \end{bmatrix}}_{J_{\mathrm{plane}} \in \mathbb{R}^{1\times 6}} \begin{bmatrix} \delta n \\ \delta q_0 \end{bmatrix} + n^\top R_i\,\delta p_k^L.
$$

假定当前这一帧激光点的物理测距/测角误差与历史建立该地图面元时的误差近似独立，两侧误差方差直接相加，得到该标量残差的**物理期望总方差** $\Sigma_{r_{ik}} \in \mathbb{R}_{>0}$：

$$
\Sigma_{r_{ik}} = J_{\mathrm{plane}}\,\Sigma_{\pi}\,J_{\mathrm{plane}}^\top + n^\top R_i\,\Sigma_{p_k^L}\,R_i^\top n + \sigma_{\mathrm{model}}^2,
$$

其中 $\sigma_{\mathrm{model}}^2$ 可选地留作表面微观粗糙度或未建模曲率底噪。

如果在前端迭代前，我们手里已经有一个来自惯导预测或上一帧外推的先验位姿及其 $6\times 6$ 边缘协方差 $P^- \in \mathbb{R}^{6\times 6}$，还可以利用 8.2 节推导的位姿雅可比 $J_{ik} \in \mathbb{R}^{1\times 6}$，在预测误差与观测误差独立时，进一步写出用于异常门控的**一阶预测创新方差**：

$$
S_{ik} = \Sigma_{r_{ik}} + J_{ik} P^- J_{ik}^\top.
$$

在正式进入高斯-牛顿 / IEKF 求解器构建正规方程 $H = J^\top W J$ 时，注意**不能**把含有先验协方差 $P^-$ 的 $S_{ik}$ 再当作测量方差去加权（否则会将预测的不确定度又算进观测噪声，低估观测的权重），真正进入加权矩阵 $W = \operatorname{diag}(w_1, \dots, w_K)$ 的，是纯观测与地图误差方差的倒数（乘以可选鲁棒核权重 $w_{\rho,k}$）：

$$
w_k = \frac{w_{\rho, k}}{\Sigma_{r_{ik}}}.
$$

$\Sigma_{r_{ik}}$ 方程带来了三方面自适应效果：
1. **边缘外推自动减速**：第一项里 $J_{\mathrm{plane}}$ 的前三维正是点到面元中心的矢量 ${}^W p_k - q_0$。若将一个远离体素中心的新点匹配到尚未完全收敛（$\Sigma_{nn}$ 较大）的小平面上，面内杠杆臂会放大法向误差，使分母 $\Sigma_{r_{ik}}$ 增大，从而自动降低该点的权重，避免外推偏差影响位姿估计；
2. **远距大斜角自动降权**：第二项 $n^\top R_i \Sigma_{p_k^L} R_i^\top n$ 把传感器 30 米处的横向测角误差投影到墙面法向，在这个距离上，切向方差超过测距方差，越接近掠射，投影方差越大、权重越低。若距离仅为 5 米，两种方差的大小关系和这一角度趋势都会反转；
3. **残差无量纲化**：白化后的残差 $r_{ik} / \sqrt{\Sigma_{r_{ik}}}$ 量纲统一为标准差倍数（无量纲），使不同距离、不同体素成熟度乃至多传感器联合观测得以在同一概率尺度下加权。

至此，单条 Scan-to-Map 残差的物理权重已建立完毕；但下一节将指出，将这些权重直接填入对角矩阵时仍隐含着一个容易被忽略的独立性假设。

---

## 四、独立性假设的局限：多点共享同一地图平面

至此，前端单点匹配的建模已从几何走向概率：从 8.1 节的 SVD 闭式解与跨线假拉力，到 8.2 节的点到面投影、PCA 谱间隔特征筛选与退化路标①，再到本节 GICP 与从物理球坐标一步步传播出来的单点残差方差 $\Sigma_{r_{ik}}$。

然而，上述全局加权矩阵 $W = \operatorname{diag}(w_1, \dots, w_K)$ 隐含了一个前提：所有 $K$ 条观测残差之间彼此独立。

假设面前有一张大墙，当前帧有 $m = 100$ 个激光点落在了同一块地图平面 $(n, q_0)$ 上。即便每个点的单点测量标准差 $\sigma_\rho = 20\text{ mm}$ 之间互相独立，这 100 个点所匹配的那块地图平面本身（比如平面中心有 $\tau = 10\text{ mm}$ 的共同建立偏移 $\delta q_0$），是这 100 个点共同分享的同一个误差源。

如果忽视这种共享相关性，直接用对角阵 $W$ 把 100 个点的信息相加，系统报告的墙面法向位置估计标准差会缩小到 $\approx 2.24\text{ mm}$——而实际受限于 $\tau = 10\text{ mm}$ 的共同地图偏移，100 个点（乃至一百万个点）所能提供的信息上限也无法突破 $10\text{ mm}$ 的精度下界。

这种忽略共享误差相关性导致的过自信现象，以及它在退化方向、信息预算选点与动态平面干扰下引发的问题，将是下一章（第 9 章）讨论的重点（**退化路标②**）。

---

## 本章延伸查阅与变种路标

1. **[已发表]** K. S. Arun, T. S. Huang & S. D. Blostein, *Least-squares fitting of two 3-D point sets* (IEEE TPAMI 1987) —— 已知对应 3D 刚体变换的去质心、迹最大化、SVD 与 $\det(VU^\top)$ 反射修正奠基之作。
2. **[已发表]** P. J. Besl & N. D. McKay, *A method for registration of 3-D shapes* (IEEE TPAMI 1992); Y. Chen & G. Medioni, *Object modelling by registration of multiple range images* (Image & Vision Computing 1992) —— 分别奠定经典点到点 ICP 与点到面 ICP 两条基础几何路线。
3. [Bonnabel、Barczyk 与 Goulette（ACC 2016）](https://doi.org/10.1109/ACC.2016.7526532)，[预印本始于 2014 年](https://arxiv.org/abs/1410.7632)。论文分析重新匹配对 ICP 协方差估计的影响，§8.1 的周期线束计算是本书推演。
4. **[已发表]** J. Zhang & S. Singh, *LOAM* (RSS 2014 / Auton. Robots 2017); Y. Pan et al., *MULLS: Versatile LiDAR SLAM via multi-metric linear least squares* (IEEE ICRA 2021) —— 分别代表单线束曲率特征筛选与基于多类三维几何（面/线/柱）联合最小二乘的工程范式。
5. **[已发表]** P. Biber & W. Straßer, *NDT* (IEEE/RSJ IROS 2003); A. Segal, D. Haehnel & S. Thrun, *Generalized-ICP* (`GICP`, RSS 2009) —— 推动匹配从几何点对迈向局部高斯椭球与双侧协方差分布统一框架。
6. **[已发表]** C. Yuan et al., *Efficient and probabilistic adaptive voxel mapping for accurate online LiDAR odometry* (`VoxelMap`, IEEE RA-L 2022) —— 将激光雷达原生球坐标测距/测角误差与平面协方差统一传播进 Scan-to-Map 残差权重的代表作。
7. **[已发表 · 工程反例]** I. Vizzo et al., *KISS-ICP: In defense of point-to-point ICP* (IEEE RA-L 2023) —— 一个具有启发性的“纯点到点工程反例”：作者放弃边面特征提取与平面拟合，仅凭“恒速运动补偿去畸变 + 双重体素网格降采样 + 随帧间运动残差自适应收敛的关联门限 + Geman-McClure 鲁棒核”，在密集高线束车载基准上跑出媲美甚至超过不少复杂特征系统的精度。读懂这篇反例的关键在于分清适用边界：64/128 线高密度与城市丰富三维拐角稀释了单线跨线错位的影响，但它在 16 线垂直稀疏平墙、高精度结构化建图以及长距离低漂移回环上，依然不能替代点到面、概率体素与物理不确定度建模的理论根基。
8. **[预印本 / 前沿警示]** *LF-GICP* (arXiv:2608.19522, 2026 预印本) —— 针对体素 GICP 指出：为数值稳定而向局部协方差硬加的正则项 $\epsilon I_3$ 会把平坦面撑胖从而掩盖真实平移退化，主张将未正则化的真实几何法向统计与求解稳定项分离（注：预印本细节以公开论文核实范围为准）。

> 导航： [上一节：8.2 点到面、PCA 谱间隔与 LOAM 边面特征](./02_point_to_plane_loam_and_pca.md) | [全书目录](../../README.md) | [下一节：9.1 大平面的隐性陷阱：共享面误差过自信](../ch09_planes_selection_and_degeneracy/01_shared_plane_overconfidence.md)
