> 导航： [上一节：14.1 特征与先验如何主导 Map 优化](./01_how_features_and_priors_shape_map_opt.md) | [全书目录](../../README.md) | [下一节：14.3 系统闭环：从 T_map_odom 补丁到 Voxel-SLAM 可逆地图重投影](./03_reversible_map_reprojection.md)

# 14.2 全局多帧平面 BA：BALM2 10 标量解析消元与薄墙双面法向定向

上一节说明了特征与先验如何把局部点群压缩为 10 个充分统计标量，以及如何利用有向法向防止薄墙误合并。本节聚焦 `BALM2`（Liu et al., IEEE TRO 2023），推导其将数十万个点与上百帧激光扫描纳入全局平面光束平差（Bundle Adjustment, BA）的代数过程，并对比薄墙在未定向与定向两种分桶策略下的不同结果。

---

## 一、从显式平面参数冗余到解析消元 $\lambda_{\min}(A)$

设想一段包含 $M = 100$ 个关键帧的建筑建图任务，自适应八叉树在全图切出 $K = 5{,}000$ 个平面体素，每个体素汇聚了来自不同帧的约 $100$ 个点，总计 $500{,}000$ 个实测点。

如果照搬视觉 Bundle Adjustment 的“路标-相机联合优化”思路，把全部位姿 $\mathcal{X} = \{X_0, \dots, X_{M-1}\} \in \mathrm{SE}(3)^M$（共 $600$ 维）和全部平面参数 $\{(n_c, d_c)\}_{c=1}^K$（每个平面 $3$ 自由度，共 $15{,}000$ 维）全部纳入同一个非线性最小二乘向量里，或者每次 Levenberg-Marquardt（LM）迭代都重新遍历这 $500{,}000$ 个点重算残差与雅可比，系统会在两方面出现瓶颈：状态维数随地图规模线性增长，且迭代内循环的访存开销过高，难以实时运行。

`BALM`（Liu & Zhang, IEEE RA-L 2021）与 `BALM2`（2023）的突破口在于：**平面参数 $(n_c, d_c)$ 对位姿而言是纯粹的局部辅助变量，在给定任意一组位姿 $\mathcal{X}$ 时，任意体素 $c$ 内部最紧贴这批点的最佳平面 $(n_c^*, d_c^*)$ 存在封闭的解析解。**

来看这步关键的解析消元。对单一平面体素 $c$，设其收集了来自不同关键帧的共 $N$ 个点，在当前位姿 $\mathcal{X}$ 下映射为世界系点集 $\{{}^W q_j\}_{j=1}^N \subset \mathbb{R}^3$。平面方程写为 $n^\top q + d = 0$（$n \in \mathbb{S}^2,\; d \in \mathbb{R}$），则该体素内所有点到平面的平均平方距离为：

$$
f_c(\mathcal{X}, n, d) = \frac{1}{N} \sum_{j=1}^{N} \bigl( n^\top {}^W q_j + d \bigr)^2.
\tag{14.7}
$$

先固定法向 $n$ 与位姿 $\mathcal{X}$，对平移截距 $d$ 求偏导并令其为零：

$$
\frac{\partial f_c}{\partial d} = \frac{2}{N} \sum_{j=1}^{N} \bigl( n^\top {}^W q_j + d \bigr) = 0
\quad\Longrightarrow\quad
d^* = -n^\top \bar{q},
\qquad
\bar{q} = \frac{1}{N} \sum_{j=1}^{N} {}^W q_j.
\tag{14.8}
$$

几何直觉很明确：最佳平面必然穿过这簇点的质心 $\bar{q}$。把 $d^*$ 代回式（14.7），截距 $d$ 消去：

$$
f_c(\mathcal{X}, n, d^*)
= \frac{1}{N} \sum_{j=1}^{N} \Bigl( n^\top \bigl( {}^W q_j - \bar{q} \bigr) \Bigr)^2
= n^\top A_c(\mathcal{X})\, n,
\tag{14.9}
$$

其中 $A_c(\mathcal{X}) \in \mathbb{R}^{3\times 3}$ 是这簇世界系点云的**样本协方差矩阵**：

$$
A_c(\mathcal{X}) = \frac{1}{N} \sum_{j=1}^{N} \bigl( {}^W q_j - \bar{q} \bigr)\bigl( {}^W q_j - \bar{q} \bigr)^\top.
\tag{14.10}
$$

现在再对单位法向 $n \in \mathbb{S}^2$ 求极小值 $\min_{\|n\|_2 = 1} n^\top A_c(\mathcal{X}) n$。根据实对称半正定矩阵的瑞利商（Rayleigh Quotient）定理，二次型在单位球面上的最小值精确等于 $A_c(\mathcal{X})$ 的**最小特征值** $\lambda_{\min}(A_c)$（默认升序 $\lambda_0 \le \lambda_1 \le \lambda_2$，记 $\lambda_0 = \lambda_{\min}$），取极小值时的最佳法向 $n_c^*$ 就是对应的单位特征向量 $u_0$：

$$
\min_{n \in \mathbb{S}^2,\, d \in \mathbb{R}} \frac{1}{N} \sum_{j=1}^{N} \bigl( n^\top {}^W q_j + d \bigr)^2
= \lambda_{\min}\!\bigl(A_c(\mathcal{X})\bigr).
\tag{14.11}
$$

至此，全部 $K$ 个平面共 $3K = 15{,}000$ 维平面参数被全部消去。全局多帧平面 BA 缩减为仅以位姿 $\mathcal{X}$ 为未知量的无冗余优化问题：

$$
\min_{\mathcal{X} \in \mathrm{SE}(3)^M} \; \sum_{c=1}^{K} w_c N_c \, \lambda_{\min}\!\bigl(A_c(\mathcal{X})\bigr),
\tag{14.12}
$$

其中 $w_c$ 为第 14.1 节引入的测距置信度与成熟度权重（若为抑制大平面过自信也可对点总数 $N_c$ 取饱和或按均方误差归一化）。

---

## 二、10 标量点簇：如何不用重新遍历原始点就算出 $A_c$、梯度与海森矩阵？

式（14.12）消掉了平面参数，但还没解决“每次迭代重新遍历 $500{,}000$ 个点重算 $A_c(\mathcal{X})$ 与导数”的算力瓶颈。这时 14.1 节推导出的**10 标量点簇（Point Cluster）**就发挥了关键作用。

假定在进入 BA 优化前（即这一轮体素分桶关联固定期间），第 $i$ 帧在局部坐标系 $L$ 下落入体素 $c$ 的点集为 $\{{}^L p_{ij}\}_{j=1}^{N_i}$。我们对每一帧、每一个体素，**只预先计算一次并缓存以下 $10$ 个标量**：

$$
N_i \in \mathbb{N}\; (1\text{ 个}), \qquad
v_i = \sum_{j=1}^{N_i} {}^L p_{ij} \in \mathbb{R}^3\; (3\text{ 个}), \qquad
S_i = \sum_{j=1}^{N_i} {}^L p_{ij} {}^L p_{ij}^\top \in \mathbb{R}^{3\times 3}\; (\text{对称上三角 }6\text{ 个}).
\tag{14.13}
$$

### 1. 从 10 标量重构 $A_c(\mathcal{X})$

当优化器把第 $i$ 帧位姿更新到最新猜测 $X_i = (R_i, p_i)$ 时，这 $N_i$ 个点在世界系下的累加和与非中心二阶矩根本无需逐点代入 ${}^W q_{ij} = R_i\,{}^L p_{ij} + p_i$，直接用线性代数展开即可：

$$
\begin{aligned}
N &= \sum_{i \in \mathcal{I}_c} N_i, \\
v_W &= \sum_{i \in \mathcal{I}_c} \bigl( R_i v_i + N_i p_i \bigr) \in \mathbb{R}^3, \qquad \bar{q} = \frac{v_W}{N}, \\
M_W &= \sum_{i \in \mathcal{I}_c} \Bigl( R_i S_i R_i^\top + (R_i v_i) p_i^\top + p_i (R_i v_i)^\top + N_i p_i p_i^\top \Bigr) \in \mathbb{R}^{3\times 3}, \\
A_c(\mathcal{X}) &= \frac{1}{N} M_W - \bar{q}\,\bar{q}^\top.
\end{aligned}
\tag{14.14}
$$

无论第 $i$ 帧在这个墙面体素里贡献了 $50$ 个点还是 $5{,}000$ 个点，重算一次 $A_c$ 只需要对观测到该体素的少数几帧做若干次 $3\times 3$ 矩阵乘法。如果借用第 14.1 节式（14.3）的 $4\times 4$ 齐次充分统计矩阵 $C_i \in \mathbb{R}^{4\times 4}$，整个过程还可以写成一个更加对称的合同变换求和：

$$
\begin{bmatrix} M_W & v_W \\ v_W^\top & N \end{bmatrix}
= \sum_{i \in \mathcal{I}_c} X_i C_i X_i^\top,
\qquad
X_i = \begin{bmatrix} R_i & p_i \\ 0_{1\times 3} & 1 \end{bmatrix} \in \mathrm{SE}(3).
\tag{14.15}
$$

在编程实现中，因为 $C_i$ 和输出都是对称矩阵，直接展开成式（14.14）的三段式，只需把对称上三角 $6$ 个实数与 $v_i \in \mathbb{R}^3, N_i$ 放进一个紧凑结构体，连 $4\times 4$ 矩阵里的零行乘法都省掉了。

### 2. 梯度与海森矩阵的解析封闭表达

此外，损失函数的一阶梯度和二阶海森矩阵也可以**全部绕开原始点**，直接由 $(N_i, v_i, S_i)$ 解析写出。下面显式核对每一步的矩阵维度，说明大量原始点是如何归约为 $6\times 6$ 小块的。

对体素 $c$ 的协方差阵 $A_c \in \mathbb{R}^{3\times 3}$ 做特征分解，记升序特征值与单位特征向量为 $(\lambda_0, u_0),\, (\lambda_1, u_1),\, (\lambda_2, u_2)$，当前最优平面法向即为 $n_c = u_0 \in \mathbb{S}^2$。采用流形右扰动 $\boxplus$：

$$
X_i \boxplus \delta\xi_i = \bigl(R_i \exp([\delta\phi_i]_\times),\; p_i + \delta p_i\bigr),
\qquad
\delta\xi_i = \begin{bmatrix} \delta\phi_i \\ \delta p_i \end{bmatrix} \in \mathbb{R}^6,
$$

单个局部点 ${}^L p_{ij} \in \mathbb{R}^3$ 在世界系下的位置一阶微分为：

$$
\delta ({}^W q_{ij}) = -R_i [{}^L p_{ij}]_\times \delta\phi_i + \delta p_i \in \mathbb{R}^3.
$$

将其投影到法向 $n_c$ 上，令中间记号 $a_i = R_i^\top n_c \in \mathbb{R}^3$（把世界法向旋回第 $i$ 帧局部系）、$c_i = n_c^\top (p_i - \bar{q}) \in \mathbb{R}$。注意旋转杠杆项满足 $-n_c^\top R_i [{}^L p_{ij}]_\times \delta\phi_i = -a_i^\top ({}^L p_{ij} \times \delta\phi_i) = (-[a_i]_\times {}^L p_{ij})^\top \delta\phi_i$。再把每个点到最优平面的有向距离写为标量残差：

$$
e_{ij}(\mathcal{X}) = n_c^\top \bigl( {}^W q_{ij} - \bar{q} \bigr) = a_i^\top {}^L p_{ij} + c_i \in \mathbb{R}.
$$

于是该点在全局代价 $\frac{1}{2} w_c \sum_{i,j} e_{ij}^2$（注意此时 $\sum_{i,j} e_{ij}^2 = N \lambda_0$）中对第 $i$ 帧的梯度贡献 $e_{ij} J_{ij}^\top$ 求和后，所有关于 $j = 1,\dots,N_i$ 的求和符号全部归约为 $v_i$ 和 $S_i$：

$$
g_{c,i} = w_c \sum_{j=1}^{N_i} \begin{bmatrix} -[a_i]_\times {}^L p_{ij} \\ n_c \end{bmatrix} \bigl( a_i^\top {}^L p_{ij} + c_i \bigr)
= w_c \begin{bmatrix} -[a_i]_\times \bigl( S_i a_i + c_i v_i \bigr) \\ \bigl( a_i^\top v_i + N_i c_i \bigr)\, n_c \end{bmatrix} \in \mathbb{R}^6!
\tag{14.16}
$$

同理，如果在局部冻结 $(n_c, \bar{q})$ 的高斯-牛顿近似下，汇总该帧内所有点的信息块 $H_{c,ii}^{\mathrm{GN}} = w_c \sum_{j=1}^{N_i} J_{ij}^\top J_{ij} \in \mathbb{R}^{6\times 6}$：

$$
H_{c,ii}^{\mathrm{GN}} = w_c
\begin{bmatrix}
-[a_i]_\times\, S_i\, [a_i]_\times^\top & -[a_i]_\times v_i n_c^\top \\
n_c v_i^\top [a_i]_\times & N_i\, n_c n_c^\top
\end{bmatrix} \in \mathbb{R}^{6\times 6},
\tag{14.17}
$$

其中利用了 $(-[a_i]_\times)^\top = [a_i]_\times$。

这里需要澄清一个关键问题：如果只计算每帧各自的对角块 $H_{c,ii}^{\mathrm{GN}}$，不同帧 $i$ 和 $k$ 之间就没有交叉耦合项 $H_{c,ik}$，多帧之间也就无法通过该平面产生联合约束。

式（14.17）之所以没有交叉块 $H_{c,ik}$，是因为上述推导暂时把 $\bar{q}$ 和 $n_c$ 当成了固定常数。而在真实的 $\lambda_{\min}(A_c(\mathcal{X}))$ 目标函数里，一旦第 $i$ 帧位姿发生变化，$\bar{q}$ 会随之偏移，最佳平面法向 $n_c = u_0$ 也会随之偏转。对特征值方程 $A_c u_0 = \lambda_0 u_0$ 做二阶特征微扰展开（Rayleigh-Schrödinger 微扰公式），可以严格求出 $\lambda_0$ 对任意两帧参数 $\theta_a, \theta_b$ 的精确二阶导数：

$$
\frac{\partial^2 \lambda_0}{\partial \theta_a \partial \theta_b}
= u_0^\top \frac{\partial^2 A_c}{\partial \theta_a \partial \theta_b} u_0
+ 2 \sum_{k=1}^{2} \frac{\left( u_k^\top \frac{\partial A_c}{\partial \theta_a} u_0 \right)\left( u_k^\top \frac{\partial A_c}{\partial \theta_b} u_0 \right)}{\lambda_0 - \lambda_k}.
\tag{14.18}
$$

观察第二项：因为 $\lambda_0 < \lambda_1 \le \lambda_2$，分母 $\lambda_0 - \lambda_k < 0$。当 $a$ 属于帧 $i$、$b$ 属于帧 $k$（$i \ne k$）时，第一项确实为零，但**第二项在所有共同观测到体素 $c$ 的帧 $i$ 与帧 $k$ 之间架起了非零耦合交叉块 $H_{c,ik} \in \mathbb{R}^{6\times 6}$**（同时扣除由于 $\bar{q}$ 移动带来的质心耦合项 $-\frac{1}{N} w_c J_{\text{frame }i}^\top J_{\text{frame }k}$）。这正是附录 A.2 所指出的统一结构：用 $\lambda_{\min}$ 解析消去平面 $(n_c, d_c)$ 所生成的交叉耦合项，在数学上等价于先把平面参数纳入状态向量再做 $3\times 3$ 舒尔补消元。

### 3. 算力对比：为什么能快出两个数量级？

把刚才 $M = 100$ 帧、$K = 5{,}000$ 个平面体素、$500{,}000$ 个点的算力账重新算一遍：

| 方案 | 待求状态维数 $d$ | 每次 LM 迭代访存规模 | 海森矩阵 $H = J^\top W J$ 装配耗时等级 |
| --- | --- | --- | --- |
| **原始显式平面 + 逐点 BA** | $6M + 3K = 15{,}600$ | 遍历 $500{,}000$ 个三维点坐标 | 数百毫秒至秒级 |
| **BALM2（10 标量消元 BA）** | $6M = 600$ | 仅访问每簇内几帧共约 $20{,}000$ 份 10 标量结构 | 毫秒级（提速 $20\times\text{--}100\times$） |

更进一步，由于一个大型建筑里每个平面体素通常只被相近的少数几帧共同看到，总海森矩阵 $H \in \mathbb{R}^{6M \times 6M}$ 呈现高度稀疏的块状结构；`BALM2` 配合共轭梯度预处理（PCG）或显式块状舒尔补求解 $(H + \lambda I)\delta\xi = -g$，单次全局百帧级多平面迭代仅需几十毫秒即可完成。

---

## 三、薄墙双面反例：为什么不定向的 $\lambda_{\min}$ 会把墙压扁？

若数据违背假设，优化结果同样会偏离物理实际。下面用一组具体的数值反例，说明如果不采用 14.1 节介绍的“视线有向法向分桶”，`BALM2` 的最小特征值优化在薄墙上会产生什么后果。

假设走廊与办公区之间是一堵厚度 $d_{\mathrm{wall}} = 0.12\,\mathrm{m}$ 的薄石膏隔断墙：
- **正面墙皮**：位于 $x = 2.00\,\mathrm{m}$，有 $200$ 个点，由机器人处于左侧走廊 $p_A = [0, 0, 1]^\top$ 时扫描；
- **背面墙皮**：位于 $x = 2.12\,\mathrm{m}$，有 $200$ 个点，由机器人绕到右侧房间 $p_B = [4, 0, 1]^\top$ 时扫描。

体素边长为 $L_{\mathrm{vox}} = 0.50\,\mathrm{m}$，恰好把 $x \in [2.00, 2.50)$ 的空间划成同一个三维网格桶。于是两面墙总共 $400$ 个点全被塞进了同一份 10 标量统计量里。

### 1. 无定向合并的固有方差地板与“挤扁效应”

哪怕左侧帧与右侧帧的位姿已经达到了真值（$0.00\,\mathrm{mm}$ 误差），我们来算一下混合点云在 $x$ 方向上的样本协方差：一半点在 $x = 2.00$，一半点在 $x = 2.12$，质心落在 $\bar{x} = 2.06\,\mathrm{m}$，每个点偏离质心恰好 $\pm 0.06\,\mathrm{m}$。所以混合协方差的最小特征值存在一个无法消除的**物理厚度地板**：

$$
\lambda_{\min}(A_{\mathrm{mixed}}) = \frac{1}{2}(0.06)^2 + \frac{1}{2}(-0.06)^2 = 0.0036\,\mathrm{m}^2 \quad \bigl(\sqrt{\lambda_{\min}} = 6.0\,\mathrm{cm}\bigr).
$$

在 $\lambda_{\min}$ 优化器眼里，这 $0.0036$ 并不是墙体厚度，而是 $6\,\mathrm{cm}$ 的配准误差。只要两侧轨迹仍有自由度可移动，式（14.12）产生的梯度 $g_{c,i}$ 就会将左侧关键帧向 $+x$ 方向推 $6\,\mathrm{cm}$、将右侧关键帧向 $-x$ 方向拉 $6\,\mathrm{cm}$，把一堵 $12\,\mathrm{cm}$ 厚的实心墙压缩成零厚度的单层平面，从而破坏左右两个房间的几何宽度。如果房间内同时还存在垂直方向的端墙拉住不让平动，优化器甚至会拧转这 $400$ 个点的局部倾角来凑出一个歪斜的小特征值。

### 2. 误判为高曲率非平面而遭丢弃

即便设置了严格的平面度检测门槛 $\sqrt{\lambda_{\min}} < 0.02\,\mathrm{m}$，混合后的 $\sqrt{\lambda_{\min}} = 0.06\,\mathrm{m}$ 会让八叉树误以为这里长着一丛乱草或粗糙表面，不断尝试细分直至点数不足而将该体素整体丢弃——结果本该成为室内最关键纵向约束的承重隔墙，在 BA 眼里直接变成了“空气”。

### 3. 有向法向分桶法则与收敛效果

严格执行 14.1 节的视线定向与分桶规则，结果截然不同：
1. 在第 $k$ 帧点云进入哈希体素前，先在帧内或局部窗口估算小块法向 $n_{k,0}$，立即拿传感器光心 $p_k$ 做符号校正：若 $n_{k,0}^\top (p_k - \bar{q}_k) < 0$，则令 $n_k \leftarrow -n_{k,0}$；
2. 对正面点集（光心 $p_A = [0,0,1]^\top$），得出有向法向 $n_A = [-1, 0, 0]^\top$；对背面点集（光心 $p_B = [4,0,1]^\top$），得出有向法向 $n_B = [+1, 0, 0]^\top$；
3. 体素内部维护以**（三维体素坐标，法向象限/聚类）**为双层索引的平面槽位。由于 $n_A^\top n_B = -1.0 < \cos 20^\circ$，正面与背面被隔离进两个互不干扰的独立 10 标量点簇里。

隔离之后再看代价函数：正面点簇内部只有 $x = 2.00$ 的点，真值处 $\lambda_{\min}(A_{\mathrm{front}}) = 0$；背面点簇内部只有 $x = 2.12$ 的点，真值处 $\lambda_{\min}(A_{\mathrm{back}}) = 0$。不妨对照一组典型 $4$ 帧合围走廊验证场景：房间布有三堵正交墙面与上述 $0.12\,\mathrm{m}$ 薄隔墙，对第 $1\text{--}3$ 帧人为注入逐渐增大的初始误差（最高约 $2.6^\circ$ 偏航角、$12\,\mathrm{cm}$ 平移与数厘米侧偏），分别观察两种机制的表现：

| 策略对照 | 正反面法向点积 | 隔墙最小特征值下限 $\sqrt{\lambda_{\min}}$ | 优化后全轨迹表现与地图保真度 |
| --- | --- | --- | --- |
| **无向合并分桶** | 无符号区分（同簇混算） | 卡死在 $6.0\,\mathrm{cm}$ 厚度地板 | 墙体被人为压扁或作为高曲率废点丢弃，两端房间几何尺度失真 |
| **视线有向分桶 + BALM2** | $n_A^\top n_B = -1.0$ | 正面、背面各自独立收敛至 $\to 0$ | 经数轮 LM 迭代代价下降超四个数量级，最大位置误差降至亚毫米级且完整保留 $12\,\mathrm{cm}$ 墙厚 |

上述对照表明：10 标量点簇保证了全局平面 BA 的计算效率，而第 14.1 节的视线定向分桶先验则保证了薄墙几何模型的正确性。在前端与后端分别具备了高效配准与全局消重影能力之后，下一节将讨论如何把后端优化得到的全局一致位姿 $\mathcal{X}^*$ 写回前端地图，实现系统级闭环。

---

> 导航： [上一节：14.1 特征与先验如何主导 Map 优化](./01_how_features_and_priors_shape_map_opt.md) | [全书目录](../../README.md) | [下一节：14.3 系统闭环：从 T_map_odom 补丁到 Voxel-SLAM 可逆地图重投影](./03_reversible_map_reprojection.md)
