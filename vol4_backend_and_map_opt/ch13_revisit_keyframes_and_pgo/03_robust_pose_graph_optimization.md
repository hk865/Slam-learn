> 导航： [上一节：13.2 性能导向的粗到细检索](./02_coarse_to_fine_retrieval.md) | [全书目录](../../README.md) | [下一节：14.1 核心展开：特征与先验如何主导 Map 优化](../ch14_prior_driven_map_optimization/01_how_features_and_priors_shape_map_opt.md)

# 13.3 鲁棒位姿图优化（Cartographer、LIO-SAM）：误差分摊与抗误回环

经过上一节的粗搜细配与几何安检，当机器人绕楼一圈回到大厅门口的第 $100$ 个关键帧时，后端同时握有两份相互冲突的观测：
- **沿轨迹链条一路累加的陈述**：相邻关键帧的里程计或 IMU 预积分边 $(0\to 1\to \dots \to 100)$ 拼出来，机器人此刻应该在 $[1.0, 0, 0]^\top$，偏离起点整整一米；
- **非连续重访的直接陈述**：大厅子图细配准刚刚量出相对变换 $Z_{0,100}$，明确指出第 $100$ 帧就在第 $0$ 帧原地附近。

如果只修正最后一帧 $X_{100}$，大厅门口的定位虽然拉回来了，但第 $99$ 帧仍留在 $1\,\mathrm{m}$ 外，轨迹会在门前出现跳变。本节要回答的问题是：如何通过经典位姿图优化（Pose Graph Optimization, PGO）将累计误差平顺地分摊回整条回路，并在存在误回环时保持全局轨迹的稳健性。

---

## 一、位姿图残差、右扰动雅可比与规范自由度锁定

把所有待估关键帧位姿记为集合 $\mathcal{X} = \{X_0, X_1, \dots, X_N\}$，其中每一节点为 $X_i = (R_i, p_i) \in \mathrm{SE}(3)$。每一条相邻里程计边或跨时间回环边 $(i, j) \in \mathcal{E}$，都携带一条通过配准或预积分测得的相对变换观测 $Z_{ij} = (\tilde{R}_{ij}, \tilde{p}_{ij}) \in \mathrm{SE}(3)$（文献中亦常记作 $T_{ij}$）以及该测量在切空间上的 $6\times 6$ 信息矩阵 $\Omega_{ij} = \Sigma_{ij}^{-1} \succ 0$。

根据当前位姿估计预测的相对变换为 $\hat{Z}_{ij} = X_i^{-1} X_j$。将其与实测值 $Z_{ij}$ 在李群上作差，就得到标准的 $\mathrm{SE}(3)$ 位姿图残差：

$$
r_{ij}(\mathcal{X}) = \operatorname{Log}\!\left( Z_{ij}^{-1} X_i^{-1} X_j \right)^\vee \in \mathbb{R}^6,
\tag{13.11}
$$

当观测完全吻合预测时，$Z_{ij}^{-1} X_i^{-1} X_j = I_4$，其对数映射 $r_{ij} = \mathbf{0}$。

为了看清每条边如何在高斯-牛顿法里把误差拆成 $3\times 3$ 的旋转块与平移块，工程上也常采用与第 2 章一致的 $\mathrm{SO}(3)\times\mathbb{R}^3$ 流形右扰动 $\boxplus$：

$$
X_k \boxplus \delta\xi_k = \bigl(R_k \exp([\delta\phi_k]_\times),\; p_k + \delta p_k\bigr),
\qquad
\delta\xi_k = \begin{bmatrix} \delta\phi_k \\ \delta p_k \end{bmatrix} \in \mathbb{R}^6,
\tag{13.12}
$$

对应的解耦六维残差写作 $r_{ij}(\mathcal{X}) = [r_{ij,\phi}^\top,\; r_{ij,p}^\top]^\top \in \mathbb{R}^6$：

$$
r_{ij,\phi} = \operatorname{Log}\!\left(\tilde{R}_{ij}^\top R_i^\top R_j\right) \in \mathbb{R}^3,
\qquad
r_{ij,p} = R_i^\top (p_j - p_i) - \tilde{p}_{ij} \in \mathbb{R}^3.
\tag{13.13}
$$

把式（13.12）的右扰动 $\delta\xi_i, \delta\xi_j$ 代入式（13.13）做一阶泰勒展开。对旋转块利用伴随恒等式 $\exp(-[\delta\phi_i]_\times) M = M \exp(-[M^\top \delta\phi_i]_\times)$ 及 $\mathrm{SO}(3)$ 右雅可比逆 $J_r^{-1}(r_{ij,\phi}) \in \mathbb{R}^{3\times 3}$：

$$
\tilde{R}_{ij}^\top \exp(-[\delta\phi_i]_\times) R_i^\top R_j \exp([\delta\phi_j]_\times)
\approx \bigl(\tilde{R}_{ij}^\top R_i^\top R_j\bigr) \exp\!\Bigl(\bigl[\delta\phi_j - R_j^\top R_i \delta\phi_i\bigr]_\times\Bigr),
$$

对平移块利用 $\exp(-[\delta\phi_i]_\times) \approx I_3 - [\delta\phi_i]_\times$ 与 $-[\delta\phi_i]_\times v = [v]_\times \delta\phi_i$：

$$
\exp(-[\delta\phi_i]_\times) R_i^\top (p_j + \delta p_j - p_i - \delta p_i) - \tilde{p}_{ij}
\approx r_{ij,p} + \bigl[R_i^\top(p_j - p_i)\bigr]_\times \delta\phi_i - R_i^\top \delta p_i + R_i^\top \delta p_j.
$$

由此读出这条边对节点 $i$ 与节点 $j$ 的两个 $6 \times 6$ 解析雅可比块：

$$
J_{ij,i} = \frac{\partial r_{ij}}{\partial \delta\xi_i} =
\begin{bmatrix}
-J_r^{-1}(r_{ij,\phi})\, R_j^\top R_i & 0_{3\times 3} \\
\bigl[R_i^\top(p_j - p_i)\bigr]_\times & -R_i^\top
\end{bmatrix} \in \mathbb{R}^{6\times 6},
\qquad
J_{ij,j} = \frac{\partial r_{ij}}{\partial \delta\xi_j} =
\begin{bmatrix}
J_r^{-1}(r_{ij,\phi}) & 0_{3\times 3} \\
0_{3\times 3} & R_i^\top
\end{bmatrix} \in \mathbb{R}^{6\times 6}.
\tag{13.14}
$$

（注：若直接采用 $\mathrm{SE}(3)$ 指数更新 $X_k \boxplus \delta\xi_k = X_k \operatorname{Exp}(\delta\xi_k)$ 对式（13.11）求导，则直接得到对称紧凑的李群形式 $J_{ij,j} = \mathcal{J}_r^{-1}(r_{ij})$ 与 $J_{ij,i} = -\mathcal{J}_r^{-1}(r_{ij})\operatorname{Ad}_{X_j^{-1} X_i}$，其中 $\mathcal{J}_r$ 与 $\operatorname{Ad}$ 为 $\mathrm{SE}(3)$ 上的 $6\times 6$ 右雅可比与伴随矩阵。）

将所有边 $(i, j) \in \mathcal{E}$ 的雅可比与权重信息矩阵 $W = \operatorname{blkdiag}(\Omega_{ij})$ 装配进全图线性方程：

$$
H\,\delta\xi = -b, \qquad H = J^\top W J = \sum_{(i,j)\in\mathcal{E}} J_{ij}^\top \Omega_{ij} J_{ij} \in \mathbb{R}^{6(N+1)\times 6(N+1)},
\tag{13.15}
$$

注意一个关键的线性代数性质：无论多少条相对边连接在一起，如果把整条轨迹作为一块刚体整体平移或旋转，每一对 $X_i^{-1} X_j$ 都不变，所以 $H$ 必然存在一个 $6$ 维全局规范零空间（Gauge Nullspace，$H v = \mathbf{0}$）。因此求解式（13.15）前，必须先对起始帧 $X_0$（或任选锚点帧）施加极高权重的先验因子或将其直接从优化变量中冻结锁定，使得系统剩下 $6N$ 个可控自由度且 $H \succ 0$。

---

## 二、弹簧网络与误差分摊：一个手算可验的闭环模型

为何加入一条回环边 $Z_{0,100}$ 就能将终点处的漂移平滑地分摊回整段历史轨迹？可以将 PGO 类比为一根首尾相连的弹性弹簧链。

先考察最干净的一维闭环算例。固定起点 $x_0 = 0$。假设机器人去程走了 $5\,\mathrm{m}$，里程计实测去程 $+5\,\mathrm{m}$（方差 $\sigma_{\mathrm{out}}^2$）；返程实际也走回原地，但里程计由于打滑少测了 $1\,\mathrm{m}$，只报了 $-4\,\mathrm{m}$（方差 $\sigma_{\mathrm{back}}^2$）。于是在线累加给出转折点 $\hat{x}_1 = 5\,\mathrm{m}$，终点 $\hat{x}_2 = 1\,\mathrm{m}$。此时重访检测到起点，给出回环观测 $x_2 - x_0 = 0$（方差 $\sigma_{\mathrm{loop}}^2$）。最小二乘目标是三条弹簧的总弹性势能：

$$
\min_{x_1,\, x_2} \; \frac{(x_1 - 5)^2}{\sigma_{\mathrm{out}}^2} + \frac{(x_2 - x_1 + 4)^2}{\sigma_{\mathrm{back}}^2} + \frac{x_2^2}{\sigma_{\mathrm{loop}}^2}.
\tag{13.16}
$$

1. **等权重情形**（$\sigma_{\mathrm{out}} = \sigma_{\mathrm{back}} = \sigma_{\mathrm{loop}}$）：三根弹簧劲度系数完全一样。求导置零立得线性方程 $2x_1 - x_2 = 9,\; -x_1 + 2x_2 = -4$，解出：
   $$
   x_1^* = \frac{14}{3} \approx 4.67\,\mathrm{m}, \qquad x_2^* = \frac{1}{3} \approx 0.33\,\mathrm{m}.
   $$
   这一结果说明：原本堆积在终点的 $1\,\mathrm{m}$ 闭合差，被三根等刚度弹簧均等地各分担了 $1/3\,\mathrm{m}$——去程拉回 $1/3\,\mathrm{m}$（转折点从 $5$ 调至 $4.67$），返程拉回 $1/3\,\mathrm{m}$，回环边自身也承担了 $1/3\,\mathrm{m}$ 的残差（因此 $x_2^*$ 停在 $0.33$ 而非严格等于 $0$）。
2. **加权信息驱动情形**：若后端通过协方差评估得知，去程与回环都极准，而返程路过打滑斜坡导致不确定度是去程的 $3$ 倍（例如把去返程各拆成 $49$ 步构成 $99$ 帧闭环，每步 $\sigma_{\mathrm{out}} = 0.02\,\mathrm{m},\, \sigma_{\mathrm{back}} = 0.06\,\mathrm{m},\, \sigma_{\mathrm{loop}} \approx 0.14\,\mathrm{m}$ 使整段累计方差 $\sigma_{\mathrm{back,tot}}^2 = 9\,\sigma_{\mathrm{out,tot}}^2 = 9\,\sigma_{\mathrm{loop}}^2$），把 $\sigma_{\mathrm{back}}^2$ 的弹簧劲度系数降为原来的 $1/9$，代入式（13.16）解得：
   $$
   x_{\mathrm{turn}}^* = \frac{54}{11} \approx 4.91\,\mathrm{m}, \qquad x_{\mathrm{end}}^* = \frac{1}{11} \approx 0.09\,\mathrm{m}.
   $$
   弹簧自动选择让最软的那一段（不确定度最大的返程斜坡）独自承担 $9/11$ 的拉伸变形，使高置信度的去程轨迹和回环端点几乎保持不变。这就是 $H = J^\top W J$ 中**信息矩阵权重 $W$ 决定误差该往哪一段历史分配**的物理实质。

在工程落地中，PGO 围绕求解器组织出两条典型路线：
- **`Cartographer`**（Hess et al., IEEE ICRA 2016）：以若干连续帧构成局部刚性 `Submap` 作为图节点，用分支定界（Branch-and-Bound）对当前扫描与历史封存子图做全局匹配产生约束边，再用稀疏非线性优化批量平差所有子图位姿；
- **`LIO-SAM`**（Shan et al., IEEE/RSJ IROS 2020）：把关键帧位姿放进 `GTSAM` 的贝叶斯树（`iSAM2`）框架里。平时只局部增量更新少量受新边波及的变量分支；一旦检测到远距回环边，贝叶斯树沿着环路把相关变量重新消元更新，既统一接纳 IMU 预积分边、GPS 绝对位置边与激光回环边，又避免每次都从零重解整张矩阵。

---

## 三、误回环问题与三道防线：Huber/Cauchy 核、开关约束与 PCM

将不同时刻的节点连接成弹簧网络虽然能有效消除累计漂移，但也引入了一个主要风险：**误回环（False Loop Closure / Perceptual Aliasing）**。

想象办公楼的三楼与四楼结构完全对称：一模一样的玻璃电梯厅、一模一样宽度和防火门的走廊。当机器人在四楼走过第 $100$ 帧时，粗检索和细配准完全有理由在三楼第 $15$ 帧的走廊子图上取得高达 $90\%$ 的内点重合与极低的局部 ICP 残差，随后产出一条带高权重 $\Omega_{15,100}$ 的错误回环边，错误地约束四楼与三楼位置重合。

如果直接将错误边放入二次型最小二乘（$L_2$ 损失）的式（13.15）中优化，二次惩罚 $\frac{1}{2} \|r_{15,100}\|_{\Omega}^2$ 的梯度会随误差线性增长：一条偏离真实高度 $+4\,\mathrm{m}$ 的错误约束会将三、四层的轨迹强行拉扯到一起，使全局绝对轨迹误差（ATE）大幅上升，并连带破坏原本准确的里程计轨迹段。

为了在入图前过滤误回环，或在图优化内部削弱异常约束的影响，现代系统通常采用三道防线协同工作：

1. **图优化前的拓扑一致性检验——`PCM`（Pairwise Consistency Maximization）**
   单看一条回环边 $Z_{ij}$，局部几何再像也可能骗过 ICP；但如果机器人真正重访了一段走廊，往往会接连触发一串连续回环边 $Z_{i_1 j_1}, Z_{i_2 j_2}, \dots$。任意挑出两条候选回环边 $Z_{ij}$ 和 $Z_{kl}$，它们与两段里程计链条 $\hat{Z}_{ik}^{\mathrm{odom}}, \hat{Z}_{jl}^{\mathrm{odom}}$ 应当围成一个封闭的 $\mathrm{SE}(3)$ 小四边形：
   $$
   \Delta_{\mathrm{pcm}} = \Bigl\| \operatorname{Log}\!\Bigl( Z_{ij}\, \hat{Z}_{jl}^{\mathrm{odom}}\, Z_{kl}^{-1}\, (\hat{Z}_{ik}^{\mathrm{odom}})^{-1} \Bigr)^\vee \Bigr\|_{\Sigma_{\mathrm{pcm}}^{-1}}.
   \tag{13.17}
   $$
   真实回环彼此之间 $\Delta_{\mathrm{pcm}}$ 极小，而跨楼层的随机误回环或对称走廊误配很难与相邻真回环在 6-DoF 上同时自洽。将满足 $\Delta_{\mathrm{pcm}} < \tau_{\mathrm{pcm}}$ 的边连成无向一致性图，求解其中的**最大团（Maximum Clique）**，就能在入图前成批剔除孤立或互搏的误回环。

2. **鲁棒核函数与迭代重加权最小二乘（IRLS）**
   针对漏网进入位姿图的单条残余误回环，不能继续用平方代价 $\rho(s) = s$，必须替换成随残差增大而梯度饱和甚至趋零的鲁棒核函数 $\rho(s)$（这里 $s = r_{ij}^\top \Omega_{ij} r_{ij}$ 为白化马氏距离平方）。求解时通过迭代重加权最小二乘（IRLS），把核函数导数化作信息矩阵里的动态缩放标量 $w_{ij}^{(t)}$：
   - **Huber 核**：残差超阈后梯度封顶为常数，拉扯力不再无限膨胀，但仍有残余偏置拉力；
   - **Cauchy（柯西）核**：$\rho(s) = c^2 \ln(1 + s/c^2)$，对应权重 $w_{ij} = \frac{1}{1 + s/c^2}$。当误回环抛出 $+4\,\mathrm{m}$ 的离群残差时，$s/c^2$ 骤增，权重 $w_{ij} \to 0$，等于求解器在优化迭代中自动降低该错误边的权重，使整条轨迹稳稳贴回真实环路。

3. **开关约束与渐进非凸（Switchable Constraints / GNC）**
   `GNC`（Graduated Non-Convexity）更进一步：先把所有回环边放在接近凸的二次优化里寻找大方向，随后逐步收紧截断核阈值（等价于给每条回环边配一个隐式连续开关因子 $s_{ij} \in [0, 1]$），让违反多数里程计和一致回环共识的边在收敛时将权重降至 $0$，从而在拓扑上消除错误边的影响。

> **工程原则：同一批点不可重复计权**
> 哪怕回环边全部是真的，也不能为了“提高精度”就把同一批走廊点云反复拆成十条重叠的 $(i, j)$ 相对位姿边以独立观测身份喂给式（13.15）。对同源数据进行重复计权（Double Counting）会令 $H = J^\top W J$ 虚高数倍，制造出虚幻的极小后验协方差，导致后续遇到真实强观测时“过自信”拒听修正。

---

## 四、PGO 的结构性局限：为什么优化完位姿后墙面仍有重影？

至此，PGO 后端已经能够在百万点级地图上实现毫秒检索、抑制误回环并消除数米级累计漂移。然而，PGO 本身并不能解决所有建图精度问题。

如果将经过 PGO 优化后的所有关键帧点云按最新位姿 $X_i^*$ 重新投影到三维空间，局部放大查看被机器人来回扫描过十几次的混凝土墙，通常会发现：**原本分开 $2\,\mathrm{m}$ 的两堵墙虽然已经合拢，但墙面厚度仍达 $2\text{--}4\,\mathrm{cm}$，甚至存在两三层错开的薄重影**。

为什么会这样？根源就在于 PGO 自身无法克服的信息压缩代价：
1. **PGO 扔掉了原始几何共享结构**：一旦细配准算完两条帧之间的相对位姿边 $Z_{ij}$，成千上万个本来共同打在同一面物理平墙上的激光点，就被压缩成了仅仅 $6$ 个数字的相对位姿弹簧。进入式（13.15）之后，优化器再也看不见“第 $1$ 帧、第 $2$ 帧、第 $50$ 帧和第 $100$ 帧其实看的是同一块平整大理石墙面”。
2. **两两成对约束无法对齐多帧局部形变**：`Cartographer` 式的刚性子图内部原本就积累了 $1\text{--}2\,\mathrm{cm}$ 的微小弯曲，PGO 只能整体平移旋转子图砖块，却掰不直砖块内部的微微弯曲；而稀疏关键帧之间的 pairwise 回环边只约束了被抽中配对的那几对帧，中间夹着的其他帧依然只受软弱的里程计链条牵引，各自带着一两厘米的随机误差晃动。

要使多次经过同一面墙的点云收敛为厚度仅受传感器测距噪声限制的薄面，后端需要突破“先压缩成 6-DoF 相对位姿边、再优化位姿”的间接路线，**直接将地图自身的几何特征与物理先验纳入全局优化**——这就是下一章（第 14 章）将要展开的主题。

---

## 本章延伸查阅与变种路标

1. **ORB-SLAM3（Campos et al., IEEE TRO 2021，已发表）**：视觉-惯性与多地图系统的集大成者，确立了“共视图关键帧抽稀 + 词袋粗搜 + 局部共视精优化 + 多子图切换”的跨模态后端参考范式。
2. **Scan Context（Kim & Kim, IEEE/RSJ IROS 2018，已发表）**：利用极坐标环-扇面最大高度编码实现 1-DoF 偏航不变激光地点识别，衍生出 `Intensity Scan Context`（融入反射率）、`LiDAR Iris`（二值傅里叶-梅林变换）等高频变种。
3. **STD / BTC（Yuan et al., IEEE ICRA 2023 / IEEE TRO 2024，已发表）**：通过体素平面交线提取 $\mathrm{SE}(3)$ 刚体不变三维三角形描述符，实现大俯仰/横滚变化与全 6-DoF 重定位。
4. **Cartographer（Hess et al., IEEE ICRA 2016，已发表）**：将扫描聚合为刚性 `Submap` 并结合分支定界全局匹配与稀疏位姿图优化的经典工程里程碑。
5. **LIO-SAM（Shan et al., IEEE/RSJ IROS 2020，已发表）**：以 `GTSAM` `iSAM2` 贝叶斯树为骨架，将 IMU 预积分、帧间里程计、GPS 与回环统一建模为因子图的代表实现。
6. **PCM 与 GNC（Mangelson et al., ICRA 2018 / Yang et al., IEEE RA-L 2020，已发表）**：分别从后端最大一致集筛选与渐进非凸重加权两条路线抑制 Perceptual Aliasing 引起的误回环问题。
7. **Loop Evaluation Protocol（Gupta et al., arXiv:2501.07399，2025 预印本）**：指出仅看全图 ATE 会掩盖回环漏检与局部配准失败，倡导将回环召回/精度、单边配准误差与全图一致性解耦评测。

---

> 导航： [上一节：13.2 性能导向的粗到细检索](./02_coarse_to_fine_retrieval.md) | [全书目录](../../README.md) | [下一节：14.1 核心展开：特征与先验如何主导 Map 优化](../ch14_prior_driven_map_optimization/01_how_features_and_priors_shape_map_opt.md)
