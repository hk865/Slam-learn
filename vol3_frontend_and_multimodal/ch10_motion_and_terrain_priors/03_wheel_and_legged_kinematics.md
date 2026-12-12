> 导航： [上一节：10.2 地面平面优化与低度长坡道陷阱](./02_ground_prior_and_long_ramp_trap.md) | [全书目录](../../README.md) | [下一节：11.1 纯视觉骨架：VINS-Mono 与 ORB-SLAM3](../ch11_vio_to_livo_completion/01_vio_backbone_vins_and_orbslam3.md)

# 10.3 退化长廊里的主动本体先验：轮速与四足接触运动学约束

走过 10.1 节的去畸变与重力锁定、10.2 节的地形自由度拆解，现在考虑一个纯被动感知系统最为困难的场景：一条长 $200\text{ m}$、没有任何门框、管道卡箍或凸起装饰的平滑白墙长廊，或者是一片毫无纹理和高低起伏的大雪原、浓雾隧道。

在这种环境里，激光几何沿着轴向一阶导数恒为零（退化路标②），相机拍出去也全是白墙或雪雾。即使把 IMU 接进来，重力也只能锁住俯仰和横滚，加上陀螺积分短暂护住航向，沿走廊前进的速度和位置依然缺少绝对观测——IMU 加速度计的微弱零偏误差经过几十秒二次积分，位置很快就会漂出几米甚至几十米。

因为无论是激光还是相机，本质上都是被动观测外部环境的传感器；当外部环境缺乏几何与纹理变化时，系统需要引入由机器人自身主动运动产生的**本体感受（Proprioception）**信息——例如车轮编码器测得的转速，或足式机器人支撑足的接触状态。本节将分别推导轮式里程计与足式接触运动学的约束方程，并讨论其失效边界与融合门控条件。

---

## 一、轮式里程计速度残差与非完整约束

对于差速轮式、阿克曼转向或履带底盘，车轮编码器直接以 $50\sim 200\text{ Hz}$ 的频率报告车体坐标系 $V$ 下的前进线速度 $v_x^m$ 与转向角速度 $\omega_z^m$（全向底盘还会给出横向速度 $v_y^m$）。

在理想的刚性地面、无侧滑无腾空状态下，轮式车辆还附带一条物理先验——**非完整运动学约束（Non-Holonomic Constraint, NHC）**：车轮既不能横向滑动，也不能沿垂向脱离地面。也就是说，在轮轴中心坐标系 $V$ 下，侧向速度与垂向速度的理想期望都为零：

$$
v_{\text{wheel}}^V = \begin{bmatrix} v_x^m \\ 0 \\ 0 \end{bmatrix} \in \mathbb{R}^3.
$$

如果车轮中心 $V$ 相对 IMU 中心 $I$ 存在外参偏移 $(R_{IV}, p_{IV})$，则利用刚体速度转换关系，可将编码器观测表达为 IMU 本体坐标系 $I$ 下的三维速度观测量：

$$
v_{\text{wheel},i}^I = R_{IV}\, v_{\text{wheel},i}^V - [\omega_I]_\times p_{IV} \in \mathbb{R}^3,
$$

其中 $\omega_I = \omega_m - \hat{b}_g$ 为去偏后的当前机体系角速度（若轮轴与 IMU 接近重合或已预校正杠杆臂，可简写为 $R_{IV} v_{\text{wheel},i}^V$）。

现在，将这个主动本体测得的局部速度，与后端/滤波器正在估计的世界系状态 $X_i = (R_i, p_i) \in \mathrm{SE}(3)$ 和世界系速度 $v_i \in \mathbb{R}^3$ 联系起来。把世界系速度投影回本体坐标系，即得轮速测量残差：

$$
r_{\text{wheel}}(\mathcal{X}) = R_i^\top v_i - v_{\text{wheel},i}^I \in \mathbb{R}^3.
$$

不应把这个残差写进刚性的等式约束里，而应赋予它各向异性的物理协方差矩阵：

$$
\Sigma_{\text{wheel}} = R_{IV}\, \operatorname{diag}\bigl(\sigma_{v_x}^2,\; \sigma_{\text{lat}}^2,\; \sigma_{\text{vert}}^2\bigr)\, R_{IV}^\top \in \mathbb{R}^{3\times 3}.
$$

通常在平坦硬质路面上，编码器纵向误差 $\sigma_{v_x}$ 较小，而轮胎在急转弯时会发生微小的侧偏变形、过减速带时会产生颠簸，因此 $\sigma_{\text{lat}}, \sigma_{\text{vert}}$ 应当依据离心加速度 $\|\omega_z v_x\|$ 和垂向加速度动态放宽，不应固定写死成零。

求取 $r_{\text{wheel}}$ 在统一右扰动 $R_i \leftarrow R_i \exp([\delta\phi_i]_\times)$、$v_i \leftarrow v_i + \delta v_i$ 下的解析雅可比。利用一阶展开 $\exp(-[\delta\phi_i]_\times) \approx I_3 - [\delta\phi_i]_\times$：

$$
\begin{aligned}
r_{\text{wheel}}(\mathcal{X}\boxplus\delta\xi)
&\approx \bigl(I_3 - [\delta\phi_i]_\times\bigr) R_i^\top (v_i + \delta v_i) - v_{\text{wheel},i}^I \\
&\approx r_{\text{wheel}}(\mathcal{X}) + [R_i^\top v_i]_\times \delta\phi_i + R_i^\top \delta v_i.
\end{aligned}
$$

于是得到对 $(\delta\phi_i, \delta v_i)$ 的雅可比子块：

$$
J_{\phi,\text{wheel}} = [R_i^\top v_i]_\times \in \mathbb{R}^{3\times 3},
\qquad
J_{v,\text{wheel}} = R_i^\top \in \mathbb{R}^{3\times 3}.
$$

这个雅可比把本体速度与全局姿态耦合在了一起：当机器人在无特征长廊里保持前进时，$R_i^\top v_i$ 不仅将前向速度约束回编码器读数、抑制了沿走廊轴向的加速度计积分漂移，而且侧向 $v_y \approx 0$ 也有助于抑制部分偏航与横滚交叉耦合误差。

至于**位置级增量里程计因子**（若在不含速度变量的纯位姿图后端使用），则可通过预积分轮速形成两帧之间的局部增量 $Z_{i,i+1}^{\text{wheel}} \in \mathrm{SE}(3)$，再与状态预测值作流形差 $r_{i,i+1} = \operatorname{Log}\!\bigl((Z_{i,i+1}^{\text{wheel}})^{-1} X_i^{-1} X_{i+1}\bigr) = (X_i^{-1} X_{i+1}) \boxminus Z_{i,i+1}^{\text{wheel}}$，其雅可比自然涉及 $\mathrm{SE}(3)$ 或 $\mathrm{SO}(3)$ 的右雅可比逆矩阵 $J_r^{-1}$。

打滑检测门控是轮速融合中的关键保护机制。遇到湿滑瓷砖、冰面或松软砂石，车轮原地空转但车身静止不动，编码器却仍会输出 $v_x^m = 1.5\text{ m/s}$。此时若盲目融合轮速，会导致位姿估计沿走廊方向产生虚假前进。工程上需并列两道门控：
1. **残差创新马氏检验**：用预测状态协方差计算 $d_M^2 = r_{\text{wheel}}^\top (H_{\text{wheel}} P^- H_{\text{wheel}}^\top + \Sigma_{\text{wheel}})^{-1} r_{\text{wheel}}$，超限即膨胀 $\Sigma_{\text{wheel}}$ 或触发鲁棒核降权；
2. **多源一致性交叉比对**：在非退化方向或短窗内，对比轮速差算出的偏航角速度 $\omega_z^{\text{wheel}}$ 与去偏陀螺仪读数 $\omega_z^{\text{imu}}$，以及纵向轮速差分加速度 $\dot{v}_x^{\text{wheel}}$ 与补偿重力后的 IMU 纵向比力，一旦出现系统性偏差，应在打滑窗口内挂起轮速约束。

轮式平台依靠编码器与非完整约束提供速度观测；对于没有车轮的足式机器人，则需要从支撑相足端的接触运动学中获取类似约束。

---

## 二、四足与双足机器人的支撑足接触运动学（Hartley InEKF 思路）

对于四足或双足机器人，虽然没有车轮编码器，但可以利用另一个物理锚点——**支撑相足端与地面接触瞬间的零速度条件**。

以四足机器人的单条腿 $f \in \{1,2,3,4\}$ 为例。电机编码器以 $500\sim 1000\text{ Hz}$ 测量该腿各关节角度 $\theta_f \in \mathbb{R}^{n_j}$ 与关节角速度 $\dot{\theta}_f \in \mathbb{R}^{n_j}$。通过已知且精确的连杆尺寸，正向运动学（Forward Kinematics）直接给出足端中心在机体系 $I$ 下的位置 ${}^I p_f(\theta_f) \in \mathbb{R}^3$ 以及机械腿雅可比矩阵 $J_{\text{leg}}(\theta_f) = \frac{\partial\,{}^I p_f}{\partial \theta_f} \in \mathbb{R}^{3\times n_j}$。

如果此时通过足底力传感器、关节力矩反算或相位状态机判定第 $f$ 只脚稳定踩在地面上（处于无滑移支撑相 Stance Phase，接触标志 $c_f = 1$），那么这只脚在世界坐标系 $W$ 下的空间位置 $p_f^W = p_i + R_i\,{}^I p_f(\theta_f)$ 必须是静止不动的。对时间求一次导数：

$$
\dot{p}_f^W = \dot{p}_i + \dot{R}_i\,{}^I p_f(\theta_f) + R_i \frac{\mathrm{d}}{\mathrm{d}\tau}{}^I p_f(\theta_f) = 0.
$$

把 $\dot{p}_i = v_i$、$\dot{R}_i = R_i [\omega_I]_\times$ 以及链式法则 $\frac{\mathrm{d}}{\mathrm{d}\tau}{}^I p_f = J_{\text{leg}}(\theta_f)\dot{\theta}_f$ 代入上式：

$$
v_i + R_i \Bigl( [\omega_I]_\times \,{}^I p_f(\theta_f) + J_{\text{leg}}(\theta_f)\dot{\theta}_f \Bigr) = 0.
$$

整理移项，由此得到仅依赖支撑相足端观测量与角速度的机体质心速度测量方程：

$$
v_i^{\text{leg}} = -R_i \Bigl( J_{\text{leg}}(\theta_f)\dot{\theta}_f + [\omega_I]_\times \,{}^I p_f(\theta_f) \Bigr).
$$

需要注意的是：支撑脚相对地面静止，并不意味着机器人机身速度为零。机身此刻正顺着大腿关节角速度 $\dot{\theta}_f$ 向前摆动推进，同时还带着绕机身旋转产生的牵连速度 $[\omega_I]_\times\,{}^I p_f$。把这两项从机体系转到观测残差中，第 $f$ 条支撑腿给出的本体速度残差就是：

$$
r_{\text{leg},f}(\mathcal{X}) = R_i^\top v_i + J_{\text{leg}}(\theta_f)\dot{\theta}_f + [\omega_I]_\times \,{}^I p_f(\theta_f) \in \mathbb{R}^3.
$$

当多条腿同时着地（如四足 Trot 步态有两条对角腿支撑，Walk 步态有三条腿支撑）时，多条支撑腿共同提供冗余速度约束，不仅能够抑制退化长廊里的前向位移漂移，还能借助足端间的相对距离抑制横向漂移。

在更严谨的状态估计架构中，Hartley 等人在 IJRR 2020 提出的**接触辅助不变扩展卡尔曼滤波（Contact-Aided InEKF）**更进一步：它不依赖容易受高频微分噪声污染的关节角速度 $\dot{\theta}_f$，而是直接把当前处于支撑相的足端世界坐标 $d_f \in \mathbb{R}^3$ 扩维进矩阵李群 $\mathrm{SE}_{K+2}(3)$ 的状态矩阵里，建立过程模型 $\dot{d}_f = R_i \eta_{\text{slip}}$，并用纯位置前向运动学 $d_f = p_i + R_i\,{}^I p_f(\theta_f)$ 作为观测模型。由于这一表达严格满足群仿射性（Group-Affine Property），系统的线性化误差传播独立于当前真实状态轨迹，同时在数学上严格保持了不可观子空间（全局位置与绕重力偏航角）的维度不被虚假破坏。

尽管轮速与足式接触运动学能够补足外部几何退化方向上的观测，但它们同样存在各自的物理失效边界。

---

## 三、本体运动学先验的失效边界与融合门控

既然轮速与足式运动学能够提供连续的本体速度观测，为什么不能脱离激光雷达而仅靠本体传感器与 IMU 完成定位？

原因在于本体先验虽然不依赖外部几何特征，却受限于以下两类物理失效机制：

1. **软地面下陷与微滑移带来的有色漂移**：在草坪、泥地、厚地毯或者光滑大理石面上，机械足踩下去时地面会发生弹性压缩或微米级连续滑动，$\dot{p}_f^W$ 并不是严格为零的白噪声，而是一个沿着运动相反方向的持续有偏漂移。如果同时在传感器丰富的开阔地带把接触噪声方差 $\Sigma_{\text{contact}}$ 设得过于自信，足端滑移就会反过来污染激光与视觉建立起来的精准局部图。
2. **落足冲击（Foot-Strike Impact）对 IMU 与接触判定的干扰**：四足和双足机器人每迈出一步，脚掌触及混凝土地面的瞬间，机体会承受高达 $4\sim 8g$ 的高频瞬态冲击震动。这股冲击会同时引发三个连锁问题：第一，廉价 MEMS 加速度计可能在数毫秒内发生饱和或非线性谐振；第二，触地瞬间的接触标志位 $c_f$ 往往存在 $5\sim 15\text{ ms}$ 的抖动（脚刚蹭地但还没吃上力，此时已经发生滑动）；第三，如果系统正在使用第 10.1 节里的“静止加速度计垂直重力对齐”，落足瞬间较大的冲击加速度会使俯仰/横滚角估计产生偏差。

因此，可靠的多模态系统必须把本体先验放进严格的防护边界里运行：
- **步态相位安全窗**：在检测到足端触地（Touchdown）后的前 $10\sim 20\text{ ms}$ 冲击期以及离地（Liftoff）前的卸力期，主动屏蔽接触约束或将接触协方差扩大十倍，只采信稳定支撑中段的运动学约束；
- **接触力与几何交叉检验**：利用足底接触力估计值加权，并与激光/视觉的短期局部位移作一致性门控——环境几何充足时让几何主导全局一致，一旦步入特征匮乏的长廊、浓雾或纯白房间，且接触门控通过时，让轮速和足式运动学平稳接管退化方向；
- **不代替外部闭环**：即使接触运动学精度达到 $1\%$ 里程比，行走一公里依然会累积十米级绝对误差。本体先验的价值在于在激光和视觉退化的几十秒或几百米区间内维持状态连续性，把状态平稳过渡到下一处特征丰富的转角或回环点。

到了下一章，我们将引入最后一位被动但信息丰富的搭档——相机，看直接法光度约束如何在无几何特征的平坦走廊墙面上，凭着墙面微弱的纹理亮度梯度，从另一条路径补全缺失的自由度。

---

## 本章延伸查阅与变种路标

1. **FAST-LIO（反向传播去畸变与紧耦合 IEKF）** — Xu & Zhang，*FAST-LIO: A Fast, Robust LiDAR-Inertial Odometry Package by Tightly-Coupled Iterated Kalman Filter*，IEEE RA-L 2021（**已发表期刊**）：系统阐述帧内前向积分与反向传播投影去畸变算法，奠定实时激光惯性紧耦合里程计范式。
2. **CT-ICP（无 IMU 连续时间弹性去畸变）** — Dellenbach 等，*CT-ICP: Real-Time Elastic LiDAR Odometry with Loop Closure*，IEEE ICRA 2022（**已发表会议**）：用帧首、帧尾双位姿插值拟合帧内连续运动，适合缺乏同步 IMU 的纯激光平台。
3. **Point-LIO（超高频逐点更新抗冲击饱和）** — He 等，*Point-LIO: Robust High-Bandwidth Light Detection and Ranging Inertial Odometry*，Advanced Intelligent Systems 2023（**已发表期刊**）：将角速度与加速度扩维入状态向量并逐点更新，有效缓解剧烈冲击下的 IMU 削顶饱和。
4. **LeGO-LOAM（地面分割与自由度两步解耦）** — Shan & Englot，*LeGO-LOAM: Lightweight and Ground-Optimized Lidar Odometry and Mapping*，IEEE/RSJ IROS 2018（**已发表会议**）：提出地面点分割与两步 LM 分治优化思想，同时也是低角度长坡道假水平先验风险的典型对照边界。
5. **Contact-Aided InEKF（足式接触不变滤波）** — Hartley 等，*Contact-Aided Invariant Extended Kalman Filtering for Robot State Estimation*，IJRR 2020（**已发表期刊**）：将足端支撑相位置嵌入 $\mathrm{SE}_K(3)$ 李群状态并结合正向运动学观测，保持了可观子空间的代数一致性。
6. **LI-Init（多轴激励与时空外参在线标定）** — Zhu 等，*Robust Real-Time LiDAR-Inertial Initialization*，IEEE/RSJ IROS 2022（**已发表会议**）：在充分旋转激励下实现激光与 IMU 时间延迟、外参、重力方向和零偏的联合初值标定。
7. **Joint Gravity & Accelerometer Estimation（球面重力与零偏不可观边界）** — Nemiroff 等，*Joint On-Manifold Gravity and Accelerometer Intrinsics Estimation*，2023（arXiv:2303.03505，**预印本**）：在 $\mathbb{S}^2$ 流形上剖析静态单姿态下重力倾角与加速度计零偏的不可分离性。
8. **FAST-LIVO2（激光–惯性–视觉统一直接法闭环前瞻）** — Zheng 等，*FAST-LIVO2: Fast, Direct LiDAR-Inertial-Visual Odometry*，IEEE TRO 2024/2025（**已发表期刊**）：展示如何利用激光点云平面法向辅助视觉光度块仿射对齐，开启下一章 LIVO 多模态完整补全。

> 导航： [上一节：10.2 地面平面优化与低度长坡道陷阱](./02_ground_prior_and_long_ramp_trap.md) | [全书目录](../../README.md) | [下一节：11.1 纯视觉骨架：VINS-Mono 与 ORB-SLAM3](../ch11_vio_to_livo_completion/01_vio_backbone_vins_and_orbslam3.md)
