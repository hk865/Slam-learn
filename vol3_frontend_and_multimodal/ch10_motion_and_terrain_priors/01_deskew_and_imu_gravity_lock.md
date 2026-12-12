> 导航： [上一节：9.3 退化诊断与两大陷阱](../ch09_planes_selection_and_degeneracy/03_generalized_degeneracy_and_traps.md) | [全书目录](../../README.md) | [下一节：10.2 地面平面优化与低度长坡道陷阱](./02_ground_prior_and_long_ramp_trap.md)

# 10.1 100 ms 扫描撕裂：IMU 反向传播去畸变与重力对俯仰/横滚的锁定

第 9 章走到了纯激光几何的边界：只要环境本身缺少某条自由度的约束，纯几何前端便无法独立恢复位姿。从本章开始，系统不再仅依赖激光点云，而是引入机载惯性测量单元（IMU）、地形结构以及机器人的轮速/足式运动学，按传感器物理特性和自由度分工，逐步补齐缺失的约束。

本节首先处理激光雷达成像机制带来的运动畸变问题：**一帧点云并非在同一瞬间采集**。

全局快门相机的几百万个像素在微秒级窗口内同时曝光，画面定格在一个明确时刻。而机械旋转式或摆镜扫描式激光雷达不同：激光发射器一边绕轴扫掠、一边逐点测距，完成一圈完整扫描（例如 $10\text{ Hz}$）需要 $\Delta\tau_{\text{scan}} = 100\text{ ms}$。在这 $100\text{ ms}$ 里，只要机器人处于运动状态，激光雷达自身就在不断平移和转动。

设想一辆小车以 $v = 3.0\text{ m/s}$ 的速度前冲，同时以 $\omega_z = 120^\circ/\text{s}$（约 $2.094\text{ rad/s}$）转弯，扫向正前方 $3.6\text{ m}$ 处的一面平坦直墙。在扫描开始时刻 $\tau_0$ 到扫描结束时刻 $\tau_{\text{end}} = \tau_0 + 0.100\text{ s}$ 之间，车体前进了 $0.30\text{ m}$、转过了 $12^\circ$。在雷达局部坐标系 $L$ 下，同一堵直墙的头尾点对应的相对角度和距离已经错开了 $0.75\text{ m}$ 的圆弧位移。对于非重复扫描的固态雷达（例如双棱镜花瓣扫描），帧内不同时间点的分布更是交错散布在视场各个角落，同一堵墙面在空间里会错位成重叠的双层。如果不作补偿而将这一帧当作瞬时快照拼接，直墙在点云里会畸变为一条弯弓，均值几何残差可达三四十厘米，后续的 10 标量平面拟合或 GICP 匹配都将失去几何前提。

此外，**点云时间戳必须与 IMU 时钟对齐**。如果雷达内部时钟相对 IMU 存在 $\tau_d = 20\text{ ms}$ 的固定硬件传输延迟，在 $\omega_z = 120^\circ/\text{s}$ 旋转时，补偿后的点云会整体带上一个 $2.4^\circ$ 的系统性偏航畸变，且转弯越快墙面偏移越明显。这种现象常被误判为点云自身噪声，实际上是时间同步外参未校准所致（参见 LI-Init 等时空联合初始化）。

围绕上述问题，本节将依次回答两个具体问题：如何利用 IMU 消除帧内扫描运动畸变，以及 IMU 重力观测如何锁定俯仰与横滚自由度。

---

## 一、IMU 前向积分与帧内状态轨迹

要修复这 $100\text{ ms}$ 的扫描畸变，通常引入 $200\sim 1000\text{ Hz}$ 的机载 IMU。设世界坐标系为 $W$，IMU 本体坐标系为 $I$，激光坐标系为 $L$，两者已标定的刚体安装外参为 $T_{IL} = (R_{IL}, p_{IL}) \in \mathrm{SE}(3)$。

在世界系重力加速度 $g_W \in \mathbb{R}^3$（$\|g_W\| \approx 9.81\text{ m/s}^2$）下，记时刻 $\tau$ 处的惯性状态为 $X_I(\tau) = (R(\tau), p(\tau)) \in \mathrm{SE}(3)$ 与线速度 $v(\tau) \in \mathbb{R}^3$，陀螺仪和加速度计原始读数 $\omega_m, f_m$ 满足标准测量模型：

$$
\omega_m = \omega + b_g + \eta_g, \qquad f_m = R^\top(a_W - g_W) + b_a + \eta_a,
$$

其中 $b_g, b_a \in \mathbb{R}^3$ 为缓变零偏，$\eta_g, \eta_a$ 为高频白噪声。

在当前帧扫描区间 $[\tau_{\text{start}}, \tau_{\text{end}}]$ 内，IMU 连续发来一系列高频采样数据包，时间戳为 $\tau_0 \le \tau_1 \le \dots \le \tau_N = \tau_{\text{end}}$。从上一帧更新完毕的起始状态 $\bigl(R(\tau_0), p(\tau_0), v(\tau_0), \hat{b}_g, \hat{b}_a\bigr)$ 出发，在每个小步长 $\Delta\tau_j = \tau_j - \tau_{j-1}$ 上采用中值积分（Midpoint Integration）向前推进：

$$
\bar{\omega}_j = \frac{\omega_{m,j-1} + \omega_{m,j}}{2} - \hat{b}_g,
\qquad
R_j = R_{j-1} \exp\!\bigl([\bar{\omega}_j \Delta\tau_j]_\times\bigr),
$$

$$
\bar{a}_j = \frac{1}{2}\Bigl( R_{j-1}(f_{m,j-1} - \hat{b}_a) + R_j(f_{m,j} - \hat{b}_a) \Bigr) + g_W,
$$

$$
v_j = v_{j-1} + \bar{a}_j \Delta\tau_j,
\qquad
p_j = p_{j-1} + v_{j-1}\Delta\tau_j + \frac{1}{2}\bar{a}_j \Delta\tau_j^2.
$$

前向积分完成后，系统既得到了帧尾 $\tau_{\text{end}}$ 的预测状态 $X_{\text{end}} = (R_{\text{end}}, p_{\text{end}})$（供后续滤波器或因子图充当测量线性化初值），也将每个 IMU 子区间 $\tau_j$ 处的位姿 $(R_j, p_j)$、速度 $v_j$ 以及平均角速度/世界系加速度 $(\bar{\omega}_j, \bar{a}_j)$ 存入长度为 $100\text{ ms}$ 的帧内轨迹缓冲区。有了这条帧内轨迹，下面推导如何将不同时刻采样的激光点统一投影到同一基准时刻。

---

## 二、FAST-LIO 反向传播去畸变推导

拿到帧内状态轨迹后，本节解决如何把所有在不同时刻 $\tau_k \in [\tau_{\text{start}}, \tau_{\text{end}}]$ 采到的激光点 ${}^L p_k \in \mathbb{R}^3$ 统一折算到同一个基准时刻。

通常选择折算到扫描结束时刻 $\tau_{\text{end}}$。因为在实时紧耦合滤波（如 FAST-LIO）或滑窗优化里，待估计的当前帧位姿节点正是 $X(\tau_{\text{end}})$。把历史时刻点都补偿到 $\tau_{\text{end}}$ 对应的激光坐标系 $L(\tau_{\text{end}})$ 里，整帧点云就能直接乘上同一个 $X(\tau_{\text{end}})$ 与局部地图对齐，残差矩阵不再随时间下标分散。

这就是经典的**反向传播（Backward Propagation）**去畸变算法。把整帧激光点按采样时间戳 $\tau_k$ 从大到小（倒序）排列，从 $\tau_{\text{end}}$ 倒着往回走，在每一个 IMU 区间 $[\tau_{j-1}, \tau_j]$ 内保持匀速角速度 $\bar{\omega}_j$ 和恒定世界加速度 $\bar{a}_j$。

设一个从 $\tau_k$ 到帧尾 $\tau_{\text{end}}$ 的局部相对变换，或者按 FAST-LIO 原文直接递推“$\tau_k$ 时刻 IMU 系相对于 $\tau_{\text{end}}$ 时刻 IMU 系”的相对位姿 $\bigl(\Delta R_{k,\text{end}},\, \Delta p_{k,\text{end}}\bigr)$：
- 在点 $\tau_k \in [\tau_{j-1}, \tau_j]$ 与当前区间右端点 $\tau_j$ 之间，时间差 $\Delta\tau = \tau_j - \tau_k \ge 0$。既然前向运动在 $[\tau_k, \tau_j]$ 上以 $\bar{\omega}_j$ 旋转、以 $\bar{a}_j$ 加速，那么已知右端点状态 $(R_j, p_j, v_j)$ 往回推 $\tau_k$ 时刻，数学上正是把时间倒放 $-\Delta\tau$：
  $$
  R(\tau_k) = R_j \exp\!\bigl(-[\bar{\omega}_j \Delta\tau]_\times\bigr),
  $$
  $$
  p(\tau_k) = p_j - v_j \Delta\tau + \frac{1}{2}\bar{a}_j \Delta\tau^2.
  $$
  注意位置表达式中 $+\frac{1}{2}\bar{a}_j\Delta\tau^2$ 的正号：因为 $p_j = p(\tau_k) + v(\tau_k)\Delta\tau + \frac{1}{2}\bar{a}_j\Delta\tau^2$，而 $v(\tau_k) = v_j - \bar{a}_j\Delta\tau$，代入展开得到 $p(\tau_k) = p_j - (v_j - \bar{a}_j\Delta\tau)\Delta\tau - \frac{1}{2}\bar{a}_j\Delta\tau^2 = p_j - v_j\Delta\tau + \frac{1}{2}\bar{a}_j\Delta\tau^2$。

- 接着把处于 $\tau_k$ 时刻世界系里的真实物理三维点 $p_k^W$ 写出，分别从 $\tau_k$ 视角和 $\tau_{\text{end}}$ 视角表达同一个静止世界点：
  $$
  p_k^W = R(\tau_k)\bigl(R_{IL}\,{}^L p_k + p_{IL}\bigr) + p(\tau_k)
  = R_{\text{end}}\bigl(R_{IL}\,{}^{L_{\text{end}}} p_k + p_{IL}\bigr) + p_{\text{end}}.
  $$
- 整理等式解出补偿到帧尾激光系 $L(\tau_{\text{end}})$ 的新坐标 ${}^{L_{\text{end}}} p_k$。定义相对变换：
  $$
  \Delta R_{k,\text{end}} = R_{\text{end}}^\top R(\tau_k) \in \mathrm{SO}(3),
  \qquad
  \Delta p_{k,\text{end}} = R_{\text{end}}^\top \bigl(p(\tau_k) - p_{\text{end}}\bigr) \in \mathbb{R}^3,
  $$
  由此得到去畸变闭式：
  $$
  {}^{L_{\text{end}}} p_k = R_{IL}^\top \Bigl( \Delta R_{k,\text{end}}\bigl(R_{IL}\,{}^L p_k + p_{IL}\bigr) + \Delta p_{k,\text{end}} - p_{IL} \Bigr).
  $$

完成这一步投影后，整帧点云共享同一个参考位姿 $X_{\text{end}} = (R_{\text{end}}, p_{\text{end}})$。此时，每一条激光观测的点到面残差可以写成：

$$
r_{ik}(\mathcal{X}, \mathcal{M}) = n_k^\top \Bigl( R_{\text{end}} \bigl(R_{IL}\,{}^{L_{\text{end}}} p_k + p_{IL}\bigr) + p_{\text{end}} - q_k \Bigr),
$$

与由前向积分递推得到的 $18$ 维预测协方差 $P^-$ 一起进入统一的正规方程 $H = J^\top W J$。若系统后续还要接入相机（坐标系 $C$，外参 $T_{IC}$），只需将时间同步到同一基准钟并按照各自曝光或扫描时刻插值对齐即可。

回到引言中的数值实例：当机器人以 $3.0\text{ m/s}$ 线速度和 $120^\circ/\text{s}$ 角速度扫过 $3.6\text{ m}$ 处的直墙时，未去畸变的点云相对于真实平墙存在约 $0.40\text{ m}$ 的弯曲均方根误差；经过上述 IMU 反向传播投影后，在已知运动轨迹下，整幅点云的几何变形残差归零，弯弓重新拉直成一面平整的平面。

相较于简单取帧首和帧尾欧拉角做线性插值，在 $\mathrm{SO}(3)$ 上做增量倒推的必要性在于：真实机器人在凹凸地面行进时，三维旋转不可交换，欧拉角在大俯仰角下还存在万向节死锁，且加速度计测得的运动加速度呈现二次抛物线轨迹而非匀速直线。借助 IMU 高频中值积分与李群指数映射做区间倒推，既保留了加减速与转弯下的二阶运动学细节，又绕开了欧拉角奇异性。在紧耦合迭代滤波（如 IEKF）中，每一轮迭代更新完更准确的帧尾速度、位姿与 IMU 零偏后，还可以用新状态重新跑一遍轻量的反向传播，进一步收紧高动态场景下的残差线性化误差。

这里补充两条替代思路的物理边界：当系统没有 IMU 时，CT-ICP（Dellenbach et al., 2022）通过把每一帧拆成帧首和帧尾两个独立位姿节点、对中间点做 $\mathrm{SE}(3)$ 弹性插值来去畸变，但在无惯性辅助下遇到高频剧烈抖动仍受限于分段线性运动假定；而在极端高转速导致 MEMS 陀螺仪削顶饱和的平台（例如高速撞击或旋翼穿障）上，Point-LIO（He et al., 2023）则把角速度和线加速度也放进状态向量里，用高达 $4\sim 8\text{ kHz}$ 的逐点滤波来处理畸变与饱和问题。

去畸变消除了帧内运动带来的几何变形，使整帧点云能够对齐到统一位姿。接下来分析 IMU 在帧间优化中提供的另一项关键约束——重力对俯仰角与横滚角的限制。

---

## 三、比力观测与重力对俯仰/横滚的约束

去畸变修好了帧内的几何形状，IMU 在帧间优化里还提供了另一项关键约束：**它直接限制了 6 个自由度中的俯仰角（Pitch）和横滚角（Roll）**。

由于加速度计测出的比力 $f_m = R^\top(a_W - g_W) + b_a + \eta_a$ 中混杂着机器人自身的运动加速度 $a_W$，一个常见的问题是：比力观测为何仍然能够稳定约束姿态？

原因在于物理量的级联放大效应，即**重力泄流（Gravity Leakage）**。假设由于走廊缺少横墙或点云匹配短暂抖动，估计出来的机器人横滚角或俯仰角偏离了 $\delta\theta = 1^\circ$（约 $0.01745\text{ rad}$）。因为真实世界系重力指向正下方 $g_W \approx [0, 0, -9.81]^\top\text{ m/s}^2$，在错误倾斜了 $1^\circ$ 的机体系下做重力抵消时，垂直方向的重力会在水平方向产生一个虚假的横向加速度分量：

$$
\delta a_{\text{leak}} = R \delta\phi \times (-g_W) \quad\Longrightarrow\quad \|\delta a_{\text{leak}}\| \approx \|g_W\| \sin(1^\circ) \approx 0.171\text{ m/s}^2.
$$

这一数值看似不大，但通过运动学对时间积分 $\Delta\tau = 1\text{ s}$ 后：
- 水平速度就会凭空漂出 $0.171\text{ m/s}$；
- 水平位置就会凭空飘出 $\frac{1}{2} \times 0.171 \times 1^2 \approx 0.086\text{ m}$（约 $9\text{ cm}$）。

在一个紧耦合的 LIO（无论是 IEKF 还是预积分因子图）里，只要走廊里存在两侧墙壁或地面，激光就能观测到 $0.086\text{ m}$ 的位置冲突或纵向速度矛盾。当激光发现机器人的横向位置并未移动时，惯性导航的协方差交叉项即可反推出水平加速度漏出了 $0.171\text{ m/s}^2$，说明俯仰或横滚偏了 $1^\circ$，从而将倾斜角修正回重力方向。

记世界系向上的单位方向为 $k_W = -g_W / \|g_W\| \in \mathbb{S}^2$。用李群微扰语言写得更严谨：绕某轴施加微小姿态扰动 $\delta\phi \in \mathbb{R}^3$，机体系重力投影 $R^\top k_W$ 的一阶变化为：

$$
\delta(R^\top k_W) = (R \exp([\delta\phi]_\times))^\top k_W - R^\top k_W \approx -[\delta\phi]_\times R^\top k_W = [R^\top k_W]_\times \delta\phi.
$$

由于反对称矩阵 $[R^\top k_W]_\times \in \mathbb{R}^{3\times 3}$ 的秩严格等于 $2$，它的核空间（零空间）恰好是一维的，由 $R^\top k_W$ 自身张成。这意味着：
1. 重力矢量将垂直于重力的 2 个倾斜自由度（俯仰与横滚）约束住；由此，第 9 章讨论的 6-DoF 几何退化被降维为水平面内的 $(x, y, \psi)$ 与高度 $z$。
2. 反过来，绕着重力方向 $k_W$ 旋转整条轨迹（即偏航角 Yaw, $\psi$），完全不改变 $R^\top g_W$ 的读数；同时，重力观测不提供任何绝对海拔 $z$ 或平面位移 $(x, y)$ 信息。
3. 另外，不应在静止状态下企图“仅凭一帧加速度计读数同时解出绝对倾角和加速度计零偏 $b_a$”：从 $f_m = -R^\top g_W + b_a$ 可以看出，任意一个微小的零偏 $\delta b_a$ 都可以与微小的倾角误差互相抵消（Nemiroff et al., 2023 预印本），两者在缺乏多轴旋转激励的静态下不可观。
4. 同理，也不应在车辆起步加速或急刹车时直接把 $\operatorname{normalize}(f_m - \hat{b}_a)$ 当作机体系的“向上方向”。当一辆无人车以 $3\text{ m/s}^2$ 向前急加速时，比力读数测到的是“真实向前加速”与“向上抵抗重力”的合矢量，表观竖直方向会向后仰偏 $\arctan(3/9.81) \approx 17^\circ$。真正把重力从比力里剥离出来的，并非单次瞬时矢量归一化，而是连续时间里 **IMU 速度积分与激光/轮速位移约束的交叉对账**：只有把真实的本体线加速度 $a_W$ 扣除，重力方向约束才能准确发挥作用。

综上，IMU 通过帧内反向传播消除了扫描畸变，并通过重力观测约束了俯仰与横滚两个自由度；但水平位置 $(x, y)$、偏航角 $\psi$ 以及高度 $z$ 仍需要外部几何或运动学先验来补足。下一节（10.2 节）将讨论如何利用地面平面先验约束高度与姿态，以及长坡道场景下可能出现的误约束陷阱。

> 导航： [上一节：9.3 退化诊断与两大陷阱](../ch09_planes_selection_and_degeneracy/03_generalized_degeneracy_and_traps.md) | [全书目录](../../README.md) | [下一节：10.2 地面平面优化与低度长坡道陷阱](./02_ground_prior_and_long_ramp_trap.md)
