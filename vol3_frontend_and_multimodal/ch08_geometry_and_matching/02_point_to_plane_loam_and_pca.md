> 导航： [上一节：8.1 SVD、点到点 ICP 与跨线假拉力](./01_svd_icp_and_sparse_ring_pull.md) | [全书目录](../../README.md) | [下一节：8.3 分布到分布（GICP）与球坐标不确定度传播（VoxelMap）](./03_gicp_and_voxelmap_uncertainty.md)

# 8.2 点到面（Chen 1992）、PCA 谱间隔与 LOAM 边面特征（退化路标①）

上一节对点到点 ICP 在垂直平墙前的行为做了测试，指出由于激光雷达纵向线束间距较大，当当前帧扫描线落在上一帧两根扫描线之间时，三维点到点距离会抓着最近的那根旧线产生切向的“跨线假拉力”，使原本光滑的墙面沿切向产生周期性的局部极小值。

这一现象的根源在于：点到点残差要求当前点 $R_i p_k + p_i$ 匹配地图点 $q_k$ 的全部三个坐标分量；而在物理上，只要当前点落在 $q_k$ 所在的同一平面上，沿平面切向的偏移并非配准错误，只是传感器两次采样未落在同一个物理微粒上。

---

## 一、点到面残差与右扰动雅可比推导（Chen & Medioni, 1992）

沿此物理思路进一步推导，直接的改进方法是：在目标点 $q_k \in \mathbb{R}^3$ 所在的表面处，取它的单位法向量 $n_k \in \mathbb{S}^2$。我们不再惩罚三维向量 $R_i p_k + p_i - q_k$ 的全长，而是只提取它沿着法向 $n_k$ 投影的分量，得到 Chen 与 Medioni（Image & Vision Computing 1992）确立的**点到面（Point-to-Plane）残差**：

$$
r_{ik}^{\mathrm{pl}}(\mathcal{X}, \mathcal{M}) = n_k^\top \bigl( R_i p_k + p_i - q_k \bigr) \in \mathbb{R}^1.
$$

（注：此处 $X_i = (R_i, p_i) \in \mathrm{SE}(3)$ 为第 $i$ 帧传感器在世界系 $W$ 的位姿，$p_k \in \mathbb{R}^3$ 为雷达局部系 $L$ 下的测量点，$q_k \in \mathbb{R}^3$ 为世界系地图目标点，也可统一写为 $n_k^\top(X_i p_k - q_k)$。）

回到 8.1 节的跨线算例：假设两帧的墙面法向已经对齐，只是这一帧的激光线沿墙面切向滑开了 $\Delta u_\parallel$（满足 $n_k^\top \Delta u_\parallel = 0$）。代入点到面残差，得到 $r_{ik}^{\mathrm{pl}} = n_k^\top \Delta u_\parallel = 0$。此前沿墙切向作用的周期性假拉力由此消除。

不过，这一投影也使问题失去了闭式 SVD 解——点到面残差里旋转 $R_i$ 和平移 $p_i$ 耦合在法向内积里，没法再去质心闭式拆开。我们必须回到卷一学过的李群微积分工具，在 $\mathrm{SE}(3)$ 切空间做迭代高斯-牛顿优化。采用全书统一的右扰动约定：

$$
X_i \boxplus \delta\xi = \bigl(R_i \exp([\delta\phi]_\times),\; p_i + \delta p\bigr), \qquad \delta\xi = \begin{bmatrix} \delta\phi \\ \delta p \end{bmatrix} \in \mathbb{R}^6,
$$

其中 $\delta\phi \in \mathbb{R}^3$ 为旋转向量微扰（前三列）、$\delta p \in \mathbb{R}^3$ 为平移微扰（后三列）。在纯激光残差的局部求导中，因为 $\exp([\delta\phi]_\times) \approx I_3 + [\delta\phi]_\times$，微扰直接落在单位阵附近，所以雅可比里没有出现右雅可比 $J_r(\phi)$；但一旦把这组点到面残差放进融合 IMU 预积分或先验约束的统一优化器里，求取当前估计与先验位姿之间的流形误差 $X_i \boxminus X_i^{\mathrm{prior}}$ 时，$J_r^{-1}(\phi)$ 就会出现以校正切空间投影。

把右扰动代入点到面残差，利用一阶近似 $R_i \exp([\delta\phi]_\times) p_k \approx R_i p_k + R_i [\delta\phi]_\times p_k = R_i p_k - R_i [p_k]_\times \delta\phi$：

$$
\begin{aligned}
r_{ik}^{\mathrm{pl}}(X_i \boxplus \delta\xi)
&\approx n_k^\top \bigl( R_i p_k - R_i [p_k]_\times \delta\phi + p_i + \delta p - q_k \bigr) \\
&= r_{ik}^{\mathrm{pl}}(X_i) + \begin{bmatrix} -n_k^\top R_i [p_k]_\times, & n_k^\top \end{bmatrix} \begin{bmatrix} \delta\phi \\ \delta p \end{bmatrix}.
\end{aligned}
$$

利用标量三重积的交换律 $a^\top (b \times c) = (c \times a)^\top b$，有 $-n_k^\top R_i [p_k]_\times = -(R_i^\top n_k)^\top (p_k \times \cdot) = (p_k \times R_i^\top n_k)^\top$。于是，第 $k$ 个点到面观测的 $1\times 6$ 雅可比行向量为：

$$
J_{ik} = \begin{bmatrix} (p_k \times R_i^\top n_k)^\top, & n_k^\top \end{bmatrix} \in \mathbb{R}^{1\times 6}.
$$

逐列观察该雅可比行向量，每一维均具有明确的物理含义：后三列 $n_k^\top$ 是平推力方向——一个墙面只给垂直于墙的平移提供约束；前三列 $(p_k \times R_i^\top n_k)^\top$ 是力臂叉乘力方向产生的**力矩杠杆臂**——离传感器原点越远、贴着边缘扫到的平墙点，在抵抗姿态转动时杠杆臂越长、约束力矩越强。

把当前帧全部 $K$ 个观测的雅可比按行堆叠为 $J \in \mathbb{R}^{K\times 6}$，残差堆叠为 $r \in \mathbb{R}^{K}$，配以权重对角阵 $W \in \mathbb{R}^{K\times K}$，单轮高斯-牛顿法就归结为求解 $6\times 6$ 正规方程：

$$
H\,\delta\xi = -J^\top W r, \qquad H = J^\top W J = \sum_{k=1}^K w_k J_{ik}^\top J_{ik} \in \mathbb{R}^{6\times 6}.
$$

上述推导假设每个目标点的单位法向 $n_k$ 已知；下一节将讨论如何从原始点云中提取可信的法向并筛选几何特征。

---

## 二、法向 $n_k$ 从哪来？从 LOAM 线束曲率到 PCA 谱间隔

点到面公式形式简洁，但它隐含了一个关键前提：必须先从原始点云里准确算出可信的法向量 $n_k \in \mathbb{S}^2$，并且剔除并非平面的树冠、栏杆与草丛。如果对一团树叶强行拟合出方向不稳定的法向并代入 $J_{ik}$，优化器就会被该错误法向引入明显偏差。

在激光 SLAM 发展史上，挑特征、算方向先后走过了两代典型方法：

### 1. 第一代单线曲率筛选：LOAM 边缘点与平面点（RSS 2014）

在多线机械雷达上，点云按激光通道（Ring）与发射方位角有序排列。LOAM（Zhang & Singh, RSS 2014）利用同一条水平扫描线上左右邻点的坐标平滑度，为每个点 $p_k$ 定义了一个局部曲率指标（Smoothness）：

$$
c_k = \frac{1}{|S| \, \|p_k\|_2} \left\| \sum_{j \in S,\, j \ne k} (p_k - p_j) \right\|_2,
$$

其中 $S$ 是同一条扫描线上紧挨在 $p_k$ 左右两侧的连续点集（典型各取 5 个点）。当 $p_k$ 躺在光滑平墙上时，左右邻居的偏移向量对称相抵，曲率 $c_k$ 很小，被选作**平面点（Planar Feature）**；当 $p_k$ 位于屋角或电线杆边缘时，邻点向一侧剧烈折转，曲率 $c_k$ 较大，被选作**边缘点（Edge Feature）**——对应的残差变为“点到空间直线”的二维正交投影（即取线方向向量 $d_\ell$ 的二维正交补 $Q_\ell \in \mathbb{R}^{3\times 2}$，约束垂直于棱线的两个自由度）。

LOAM 曲率特征计算高效，但它的局限也与硬件形态紧密绑定：只看单条水平扫描线上的前后邻居，未考虑线与线之间的三维空间跨度；面对非重复扫描固态雷达，或者把多帧已经拼起来的通用三维地图点云，一维扫描线序不再存在，必须改用三维局部几何分析。

### 2. 通用三维判据：局部 PCA 与特征值谱间隔（Eigenvalue Spectral Gap）

给定地图或当前帧邻域内的 $N$ 个三维点 $\{q_j\}_{j=1}^N$，计算质心 $\mu = \frac{1}{N}\sum_{j=1}^N q_j$ 与归一化散布（协方差）矩阵：

$$
C = \frac{1}{N}\sum_{j=1}^N (q_j - \mu)(q_j - \mu)^\top \in \mathbb{R}^{3\times 3}.
$$

注意此处需除以 $N$ 做归一化，避免局部扫描点数多寡直接改变厚度和特征值的量纲。对实对称半正定矩阵 $C$ 做特征分解，设特征值按降序排列为 $\lambda_1 \ge \lambda_2 \ge \lambda_3 \ge 0$，对应的正交单位特征向量分别为 $v_1, v_2, v_3$（分别指示点云主延展方向、次延展方向和最薄法向）。

直觉上看，一张光滑的平墙应当有 $\lambda_1 \approx \lambda_2 \gg \lambda_3 \approx 0$。但工程中如果仅检查最小最大特征值比值 $\lambda_3/\lambda_1$（或只看 $\lambda_3$ 是否足够小），就会出现混淆。对比下面两组特征值谱：

| 归一化特征值谱 $(\lambda_1, \lambda_2, \lambda_3)$ | 比值 $\lambda_3/\lambda_1$ | 直观物理形状 | 法向 $v_3$ 是否稳定 |
| --- | ---: | --- | --- |
| $(1,\; 0.8,\; 0.001)$ | $0.001$ | 宽阔薄片（墙面、地板） | 稳定，$v_3$ 与 $v_2$ 清晰分离 |
| $(1,\; 0.001,\; 0.001)$ | $0.001$ | 细长线状（电线杆、单条扫描轨迹） | 不稳定，绕主轴任意垂直方向均满足小方差 |

两者的最小最大比值同为 $0.001$。可是在细线上，$\lambda_2 \approx \lambda_3$，垂直于线的方向形成了一个**圆对称的简并子空间**。我们在 7.2 节推过的一阶特征向量摄动公式已经说明了原因：

$$
\delta n \simeq \sum_{k=1}^2 v_k \frac{v_k^\top \delta C\, v_3}{\lambda_3 - \lambda_k}, \qquad n = v_3.
$$

决定法向 $v_3$ 稳定性的关键并非 $\lambda_3/\lambda_1$，而是分母上的**谱间隔** $\lambda_2 - \lambda_3$。当 $\lambda_2 - \lambda_3$ 小到和点云测量噪声引入的散布矩阵微扰 $\delta C$ 同量级时，即使存在 1 毫米的随机扰动，最小特征向量 $v_3$ 也可能发生高达 $90^\circ$ 的偏转。

因此，基于局部 PCA 的三维特征分类必须同时考察三个尺度（常以平方根转化为直观的米制标准差，如平面度 $a_{2\mathrm{D}} = \frac{\sqrt{\lambda_2} - \sqrt{\lambda_3}}{\sqrt{\lambda_1}}$、线状度 $a_{1\mathrm{D}} = \frac{\sqrt{\lambda_1} - \sqrt{\lambda_2}}{\sqrt{\lambda_1}}$、散乱度 $a_{3\mathrm{D}} = \frac{\sqrt{\lambda_3}}{\sqrt{\lambda_1}}$）：
1. **薄片平墙（点到面）**：厚度 $\sqrt{\lambda_3}$ 低于阈值（如 $< 0.05\text{ m}$）、次轴跨度 $\sqrt{\lambda_2}$ 足够宽、且谱间隔 $(\lambda_2 - \lambda_3)$ 显著高于噪声地板；
2. **物理棱线（点到线）**：$\lambda_1 \gg \lambda_2 \approx \lambda_3$（线状度高）；但工程上必须区分“伪线特征”——单条激光线远距离打在光滑平墙上时，如果邻域半径取小了，也只会圈到这一条弧线上的几个点，谱形同样表现为 $(1, 0.001, 0.001)$。可靠的棱线需要跨越多条扫描线或由两张稳定非平行平面相交验证（如 `MULLS`, Pan et al., ICRA 2021 对柱/梁/墙/地面的分类体系；而 `FAST-LIO2` 则借由局部 5 近邻点直接做平面校验并跳过人工边缘点提取）。
3. **散乱团块**：$\lambda_1 \approx \lambda_2 \approx \lambda_3$（灌木、树冠或混面体素），不应提取单平面法向，可选择丢弃或留待后续一般分布模型处理。

在完成法向提取与特征筛选之后，点到面配准在结构化环境中能够消除跨线假拉力；下一节将分析，放开切向约束在特定几何场景下会带来怎样的退化问题。

---

## 三、退化路标①：法向投影带来的零空间退化

回顾前两节的推导过程：为了解决 8.1 节中离散激光线束造成的“跨线假拉力”，我们将三维欧氏残差投影到了单位法向 $n_k^\top$ 上。这一操作消除了切向假弹簧，使光滑墙面不再因为两条激光线错位而产生切向抖动。

然而，放开切向自由度之后，如果环境中缺少正对传感器运动方向的约束面，求解器将面临退化问题。

考虑机器人进入一条长直走廊（沿世界系 $x$ 轴无限延伸）的场景：左边墙的法向是 $-e_y$，右边墙的法向是 $+e_y$，平坦地面的法向是 $+e_z$，前方大门在两百米外超出了雷达量程。

把所有墙面点与地面点的雅可比行向量 $J_{ik} = [(p_k \times R_i^\top n_k)^\top,\; n_k^\top]$ 拼成整帧雅可比矩阵 $J \in \mathbb{R}^{K\times 6}$。在增量空间里取一个代表“沿走廊向前平移 $1\text{ m}$”的试探向量：

$$
v_x = \begin{bmatrix} 0,\; 0,\; 0,\; 1,\; 0,\; 0 \end{bmatrix}^\top \in \mathbb{R}^6.
$$

计算 $J v_x$：对于走廊里每一个点，它的法向量 $n_k$ 要么是 $\pm e_y$，要么是 $+e_z$，全部与 $e_x = (1, 0, 0)^\top$ 正交。于是每一行都有：

$$
J_{ik} v_x = n_k^\top e_x = 0 \implies J v_x = 0 \implies v_x^\top H v_x = v_x^\top (J^\top W J) v_x = 0!
$$

正规矩阵 $H \in \mathbb{R}^{6\times 6}$ 存在非平凡的**零空间（Null Space）**——它的最小特征值 $\lambda_{\min}(H) = 0$，方程 $H \delta\xi = -J^\top W r$ 不再具有唯一解。在直走廊里（秩为 $5$），系统失去沿走廊轴向平移的约束；在只有平坦地面的开阔广场上（法向全为 $+e_z$，秩跌至 $3$），不仅面内两个水平平移自由度失去约束，连绕竖直方向的航向角（Yaw）也跟着进入零空间；在只看见一条光滑圆管的管道里（秩为 $4$），连绕管道中心轴的滚动角也失去约束。

由此得到本卷的**退化路标①**：

> 点到面残差通过向法向 $n_k$ 投影，放开了切向滑动自由度，从而消除了稀疏线束采样带来的跨线假拉力；但与此同时，它也消除了原本由离散采样偶然引入的切向伪约束，使得法向集合张不满 $\mathbb{R}^3$ 的几何环境（平地、长直走廊、恒坡管道）在对应方向上信息为零，系统变为不可解或数值病态——更隐蔽的是，真实测量中的微小法向噪声还会把本应为零的特征值抬成虚假正数，诱使求解器将毫米级噪声放大为数十厘米的位姿漂移。

退化路标①指出了两条需要同时推进的道路：在几何建模内部，能否不再用非黑即白的阈值硬切“是平面/非平面”，而是把传感器物理测量误差与几何分布统一起来，给出每条残差合理的信息权重？以及在更广泛的层面，当纯几何缺少某一维约束时，又如何借助多模态物理量来补全？下一节（8.3 节）将先讨论前端几何建模的概率化方法，随后的第 9、10、11 章则会沿着退化路标继续展开分析与求解。

> 导航： [上一节：8.1 SVD、点到点 ICP 与跨线假拉力](./01_svd_icp_and_sparse_ring_pull.md) | [全书目录](../../README.md) | [下一节：8.3 分布到分布（GICP）与球坐标不确定度传播（VoxelMap）](./03_gicp_and_voxelmap_uncertainty.md)
