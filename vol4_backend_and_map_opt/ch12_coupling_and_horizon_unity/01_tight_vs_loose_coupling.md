> 导航： [上一节：11.3 激光平面与视觉纹素协同](../../vol3_frontend_and_multimodal/ch11_vio_to_livo_completion/03_unified_voxel_livo_and_bandwidth.md) | [全书目录](../../README.md) | [下一节：12.2 单步 ESIKF、滑窗与关键帧因子图对比](./02_single_step_sliding_and_full_history.md)

# 12.1 松耦合与紧耦合的数学分水岭：同源信息重复计权问题

卷四讨论后端与地图优化。进入具体方法之前，需要先澄清多传感器 SLAM 中一个流传很广、也不易察觉的工程误区。

一种常见的搭建方式是“搭积木”：开源社区已有激光惯性里程计（LIO）和视觉惯性里程计（VIO），于是让两个节点各自独立输出一条 6-DoF 位姿轨迹 $Z_L \in \mathrm{SE}(3)$ 和 $Z_V \in \mathrm{SE}(3)$，再用一个下游卡尔曼滤波器或位姿图，把 $Z_L$ 和 $Z_V$ 当作两路测量值融合。这样看起来已经完成了多传感器耦合。

这种“上游模块先把原始传感观测消化成位姿结果，再把位姿结果交给下游”的串接方式称为**松耦合（Loose Coupling）**。它的问题不只是多绕了一层接口，在概率分布与线性代数层面还有两个缺陷：同源信息被重复计权（Double Counting），以及退化时各模态无法在残差层面互相补充。本节先用代数说明这两个缺陷，再给出紧耦合的判别标准。

---

## 一、同源信息重复计权如何使协方差过度收缩

先撇开三维旋转，用最简单的代数说明“重复计权”的机制。

### 1. 标量示例：同一份测量计入两次

假设在某时刻，状态先验的不确定度标准差为 $\sigma_0 = 0.10\,\mathrm{m}$（对应信息量 $\Lambda_0 = 1/\sigma_0^2 = 100\,\mathrm{m}^{-2}$），上游传感器提供了一次标准差为 $\sigma_{\mathrm{obs}} = 0.05\,\mathrm{m}$（对应信息量 $\Lambda_{\mathrm{obs}} = 400\,\mathrm{m}^{-2}$）的独立距离观测。按照严格贝叶斯更新，后验信息量与后验标准差应当是：

$$
\Lambda_{\mathrm{true}} = \Lambda_0 + \Lambda_{\mathrm{obs}} = 100 + 400 = 500\,\mathrm{m}^{-2}
\;\Longrightarrow\;
\sigma_{\mathrm{true}} = \frac{1}{\sqrt{500}} \approx 44.72\,\mathrm{mm}.
$$

现在设想一个存在回环反馈或分支重复的松耦合管线：这份 $\sigma_{\mathrm{obs}} = 0.05\,\mathrm{m}$ 的观测信息在模块 A 里被融合进了一个位姿输出，接着模块 B 又把同一份物理观测（或者模块 A 融合后的输出连同原始观测）再送给融合滤波器一次，而滤波器错误地假定两次输入彼此独立。此时信息量被加了两次：

$$
\Lambda_{\mathrm{double}} = \Lambda_0 + 2\Lambda_{\mathrm{obs}} = 100 + 800 = 900\,\mathrm{m}^{-2}
\;\Longrightarrow\;
\sigma_{\mathrm{double}} = \frac{1}{\sqrt{900}} = 33.33\,\mathrm{mm} < 0.75\,\sigma_{\mathrm{true}}.
$$

物理上只多了一把精度 $5\,\mathrm{cm}$ 的尺子，算法却报告了更高的置信度。如果这样的重复循环持续几秒钟，后验协方差会迅速收缩到毫米级以下。

滤波器由此变得过度自信：卡方/马氏距离门控会把本来正确的新雷达或视觉测量当成外点拒绝，估计最终停留在错误轨迹上。

### 2. 两路子系统共享 IMU 时的重复计权

在真实的 LIO + VIO 松耦合系统里，这种重复计权几乎必然发生，因为两套子系统使用的是同一颗 IMU 的陀螺仪和加速度计数据（或者各自接收了同一个先验子图的边界约束）。

下面把这一过程写成高斯线性估计模型。设真实状态增量（例如当前帧位移）为 $x \in \mathbb{R}^d$。系统拥有三组物理上彼此独立的原始测量：
- 共享的 IMU 预积分预测 $\hat{x}_0$，信息矩阵为 $\Lambda_0 \in \mathbb{R}^{d\times d}$；
- 激光原始点云配准给出的独立约束 $\hat{x}_L$，信息矩阵为 $\Lambda_L \in \mathbb{R}^{d\times d}$；
- 相机原始像素给出的独立约束 $\hat{x}_C$，信息矩阵为 $\Lambda_C \in \mathbb{R}^{d\times d}$。

若每条原始物理测量只使用一次，最大后验信息矩阵与估计值为：

$$
\Lambda_{\mathrm{true}} = \Lambda_0 + \Lambda_L + \Lambda_C,
\qquad
\hat{x}_{\mathrm{true}} = \Lambda_{\mathrm{true}}^{-1}\bigl(\Lambda_0 \hat{x}_0 + \Lambda_L \hat{x}_L + \Lambda_C \hat{x}_C\bigr).
$$

但在松耦合架构里，LIO 与 VIO 各自独立算出局部最优点 $\hat{x}_A$ 与 $\hat{x}_B$：

$$
\hat{x}_A = (\Lambda_0 + \Lambda_L)^{-1}(\Lambda_0 \hat{x}_0 + \Lambda_L \hat{x}_L), \qquad
\hat{x}_B = (\Lambda_0 + \Lambda_C)^{-1}(\Lambda_0 \hat{x}_0 + \Lambda_C \hat{x}_C).
$$

下游融合节点拿到 $\hat{x}_A$（带自汇报协方差 $P_{AA} = (\Lambda_0 + \Lambda_L)^{-1}$）与 $\hat{x}_B$（带自汇报协方差 $P_{BB} = (\Lambda_0 + \Lambda_C)^{-1}$）。若把 $\hat{x}_A$ 与 $\hat{x}_B$ 当作独立观测，直接将信息相加：

$$
\Lambda_{\mathrm{naive}} = P_{AA}^{-1} + P_{BB}^{-1} = \mathbf{2}\Lambda_0 + \Lambda_L + \Lambda_C \succ \Lambda_{\mathrm{true}},
$$

$$
\hat{x}_{\mathrm{naive}} = \Lambda_{\mathrm{naive}}^{-1}\bigl(\mathbf{2}\Lambda_0 \hat{x}_0 + \Lambda_L \hat{x}_L + \Lambda_C \hat{x}_C\bigr).
$$

系数 $\mathbf{2}\Lambda_0$ 表明，同一组 IMU 测量被计权了两次。当 IMU 因剧烈振动或零偏尚未收敛而出现 $10\,\mathrm{cm}$ 预测偏差 $\hat{x}_0$ 时，松耦合系统会产生两个后果：一是报告过小的协方差，使归一化估计误差平方（NEES）超标；二是以双倍权重把结果拉向错误的 IMU 预测，稀释原本正确的激光与视觉约束。

如果要保留松耦合接口又不高估置信度，就必须把两个估计量之间的非零互协方差 $P_{AB} = \mathbb{E}[(\hat{x}_A - x)(\hat{x}_B - x)^\top] \neq 0$ 纳入广义最小二乘模型。把堆叠向量 $z = [\hat{x}_A^\top, \hat{x}_B^\top]^\top = [I_d, I_d]^\top x + e$ 与联合协方差 $\Sigma_{\mathrm{joint}} = \begin{bmatrix} P_{AA} & P_{AB} \\ P_{BA} & P_{BB} \end{bmatrix} \in \mathbb{R}^{2d\times 2d}$ 联立，融合信息矩阵应为：

$$
\Lambda_{\mathrm{GLS}} = \begin{bmatrix} I_d & I_d \end{bmatrix} \begin{bmatrix} P_{AA} & P_{AB} \\ P_{BA} & P_{BB} \end{bmatrix}^{-1} \begin{bmatrix} I_d \\ I_d \end{bmatrix} \in \mathbb{R}^{d\times d}.
$$

然而在实际工程中，两个黑盒里程计通常无法实时输出准确的互协方差块 $P_{AB}$。为了保证一致性，有时只能退而采用**协方差交叉（Covariance Intersection, CI）**：

$$
\Lambda_{\mathrm{CI}} = \omega\, P_{AA}^{-1} + (1 - \omega)\, P_{BB}^{-1}, \qquad \omega \in [0, 1].
$$

CI 依靠凸组合保证融合结果不发散、不过度自信（$\Lambda_{\mathrm{CI}} \preceq \Lambda_{\mathrm{true}}$），代价是把各自独立、互不重叠的信息也按比例丢掉了。例如 LIO 只约束 $y$ 轴、VIO 只约束 $x$ 轴时，取 $\omega=0.5$ 会让两个正交轴各自损失一半有效信息。

由此可见，重复计权来自下游把相关的估计量当作独立测量；用 GLS 或 CI 修补，要么依赖拿不到的互协方差，要么损失信息。下一节讨论松耦合的第二个缺陷。

---

## 二、退化发生后松耦合为何无法在残差层面互补

即使在工程上用先验消除机制避免了重复计权，松耦合在传感器退化时仍然缺少补救手段。本节说明原因。

回忆第 11 章里的光滑长廊场景：沿着前进轴 $e_x$，激光点到面海森矩阵近乎为零；而在垂直墙面轴 $e_y$ 与高度轴 $e_z$ 上，激光观测依然达到毫米级精度。

在松耦合架构下，LIO 子系统必须先在内部求一次逆 $(H_L + \Lambda_0)\,\delta\xi = -g_L$ 才能输出位姿 $Z_L$。当 $e_x$ 方向退化时，LIO 内部为了防止矩阵奇异，要么加入阻尼或锁定退化方向，要么让 $\hat{x}_A$ 带着已被错误数据关联拉偏的 $x$ 坐标输出。如果此时相机画面也因转弯处一半空白、一半纹理而出现局部弱约束，VIO 子系统同样先自行求解一次，再输出 $Z_V$。

**各子系统一旦把成百上千条原始残差压缩成两个 6-DoF 位姿向量 $Z_L$ 和 $Z_V$，单个方向上的精确几何结构就已被抹平或污染。** 事后即使把 $Z_L$ 与 $Z_V$ 合并，系统也无法回到残差层面，让激光的平面约束去纠正视觉尺度，同时让视觉的局部像素梯度去约束激光在走廊里的纵向滑动。

两个缺陷都源于信息在进入融合之前已被压缩成位姿。下一节的紧耦合正是在压缩之前完成融合。

---

## 三、紧耦合的判别标准：原始残差装配进同一目标函数

前两节说明，松耦合的缺陷都出在信息被提前压缩。本节给出紧耦合的定义，并说明它如何同时避开这两个缺陷。

**紧耦合（Tight Coupling）**的判别标准与“是否使用同一个滤波器或因子图”无关，只有一条：

**各个传感器是否把未经预先求解压缩的原始物理残差，按各自的物理噪声尺度直接装配进同一个目标函数。**

把同一时刻（或同一滑窗）下 IMU 预积分残差 $r_{\mathrm{IMU}}$、激光原始点到面残差 $r_{L,i}$、相机原始光度或重投影残差 $r_{C,m}$ 以及先验残差 $r_0$ 写入统一的 MAP 目标函数：

$$
\min_{\delta x \in \mathbb{R}^d} \; \|r_0 + J_0 \delta x\|_{W_0}^2
+ \sum_{k \in \mathcal{I}} \|r_{\mathrm{IMU},k}(\delta x)\|_{\Sigma_{\mathrm{IMU}}^{-1}}^2
+ \sum_{i \in \mathcal{L}} \rho_L\!\left(\|r_{L,i}(\delta x)\|_{\sigma_L^{-2}}^2\right)
+ \sum_{m \in \mathcal{C}} \rho_C\!\left(\|r_{C,m}(\delta x)\|_{\sigma_C^{-2}}^2\right).
$$

对它线性化并装配法方程 $(H + \lambda D)\,\delta x = -g$，海森矩阵 $H = J^\top W J \in \mathbb{R}^{d\times d}$ 直接分解为各模态原始信息矩阵之和：

$$
H = H_0 + H_{\mathrm{IMU}} + H_L + H_C.
$$

这条加法公式同时解决了松耦合的两个问题，并带来一项额外收益：

1. **不存在同源重复计权**：整套系统只有一颗 IMU、一组点云、一帧图像，每条物理读数在求和号 $\sum$ 里只出现一次。不存在“模块 A 用过一遍 IMU、又交给模块 B 再用一遍”的结构。
2. **自由度级别的实时互补（Rank Completion）**：在光滑走廊里，激光的原始贡献 $H_L = \sum_i \sigma_L^{-2} J_{L,i}^\top J_{L,i}$ 在走廊纵轴 $e_x$ 上接近零特征值（$e_x^\top H_L e_x \approx 0$），但在墙面法向 $e_y$ 上信息充分；视觉块直接法的原始贡献 $H_C = \sum_m \sigma_C^{-2} \frac{K}{1+K} J_{C,m}^\top J_{C,m}$ 恰好在 $e_x$ 上有较强的梯度信息（$e_x^\top H_C e_x \gg 0$）。两者在 $H = H_L + H_C$ 中直接相加，不需要人为的状态切换或启发式阈值。联合求解器用激光约束横向与高度，用相机约束走廊前进方向，6 个自由度同时保持良态。
3. **跨模态交叉协方差校准隐藏的惯性零偏**：这一点在实际工程中常被低估。考虑 18 维标准惯性状态增量 $\delta x = [\delta\phi^\top, \delta p^\top, \delta v^\top, \delta b_g^\top, \delta b_a^\top, \delta g_W^\top]^\top \in \mathbb{R}^{18}$。在 IMU 传播步骤中，加速度计零偏误差 $\delta b_a$ 会通过二次积分进入位置预测误差 $\delta p$，从而在先验预测协方差矩阵 $P \in \mathbb{R}^{18\times 18}$ 的非对角线上产生非零的交叉协方差项 $P_{p_x, b_{ax}} = \mathrm{Cov}(p_x, b_{ax}) \neq 0$。当视觉残差（或激光残差）仅在观测矩阵 $H_{\mathrm{obs}} \in \mathbb{R}^{m\times 18}$ 的前 6 列（旋转与位置）产生非零新息 $z_{\mathrm{innov}}$ 时，联合卡尔曼增益：
   $$
   K_{\mathrm{gain}} = (P^{-1} + H_{\mathrm{obs}}^\top R^{-1} H_{\mathrm{obs}})^{-1} H_{\mathrm{obs}}^\top R^{-1} \in \mathbb{R}^{18\times m}
   $$
   会沿着非零的交叉协方差，把前 6 维的观测残差传导到第 13–15 维的加速度计零偏 $\delta b_a$ 和陀螺零偏 $\delta b_g$ 上，直接修正 IMU 漂移的来源。把位姿当作独立外部输入的松耦合得不到这种跨模态修正。

因此，判断是否紧耦合，只需检查每条原始测量是否以自身噪声尺度、在同一目标函数中恰好出现一次。下一节用这一标准检查一个常见的边界情形。

---

## 四、相对里程计因子何时不构成重复计权

按上一节的标准，自然会产生一个疑问：`LIO-SAM` 在关键帧因子图里同时挂了“IMU 预积分因子”和“激光帧到局部子图相对位姿因子”，这是否也是把上游算出的位姿送进后端，从而构成重复计权？

判断一种图结构是否存在同源重复计权，只看一条：**送入下游的相对因子里，是否包含了上游已经单独连边的那份测量信息。**
- 在 `LIO-SAM` 的规范实现中，相邻关键帧 $i$ 和 $j$ 之间的激光扫描匹配因子，只是利用 IMU 预积分预测出初始猜测并做点云去畸变，然后由纯激光几何点面残差独立求出相对位姿与激光协方差（并未把 IMU 先验信息矩阵加进激光因子的信息矩阵）。当这个纯激光相对约束和一条独立的 IMU 预积分因子同时接在节点 $X_i, X_j$ 上时，两条边分别代表独立的激光观测与独立的 IMU 观测。只要去畸变引入的微弱相关性可以忽略，就不构成同源重复计权。
- 反之，如果把上一轮运行得到的“含 IMU+GPS+激光”的完整后端输出轨迹原样打包成一条里程计边，再与同一时段的原始 GPS 和原始 IMU 一起送进同一个二次优化器，就构成了典型的重复计权。

本节回答了“如何把不同模态装进同一个目标函数”。接下来要决定的是时间跨度：同一份紧耦合目标函数，是只看当前这 $100\,\mathrm{ms}$ 的单步（`FAST-LIO2`），还是维护最近 $1\sim 2\,\mathrm{s}$ 的滑动窗口，或者保留跨越数小时的关键帧全历史图（`LIO-SAM`）？下一节对这三种时间窗口逐一比较。

> 导航： [上一节：11.3 激光平面与视觉纹素协同](../../vol3_frontend_and_multimodal/ch11_vio_to_livo_completion/03_unified_voxel_livo_and_bandwidth.md) | [全书目录](../../README.md) | [下一节：12.2 单步 ESIKF、滑窗与关键帧因子图对比](./02_single_step_sliding_and_full_history.md)
