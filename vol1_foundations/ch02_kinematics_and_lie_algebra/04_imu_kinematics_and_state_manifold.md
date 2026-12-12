> 导航： [上一节：2.3 流形微积分与右雅可比](./03_perturbation_and_right_jacobian.md) | [全书目录](../../README.md) | [下一节：3.1 弹簧网络直觉：高斯-牛顿法与 LM 阻尼](../ch03_nonlinear_least_squares/01_spring_network_and_gauss_newton.md)

# 2.4 刚体与 IMU 连续时间运动学：重力、零偏与复合流形状态

前三节建立了 $\mathrm{SO}(3)$ 与 $\mathrm{SE}(3)$ 的指数对数映射及流形微积分。当激光雷达每隔 $50\sim 100\text{ ms}$ 输出一帧点云时，六轴 IMU 已以 $200\sim 400\text{ Hz}$ 的频率采样了数十次；为了在两帧点云之间预测载体运动并计算微秒级时刻 $\tau_k$ 的瞬时姿态以消除运动畸变，本节将第 2 章的李群微积分接入 IMU 的物理测量方程，推导连续时间运动学、离散中值积分与复合流形状态向量。

---

## 一、六轴 IMU 物理测量模型：为什么“静止不动”却读出 9.81？

先把硬件数据手册里的物理量翻译成清晰的矢量方程。设载体/IMU 系 $I$ 在世界系 $W$ 下的瞬时旋转为 $R_{WI}(t) \in \mathrm{SO}(3)$、位置为 $p_W(t) \in \mathbb{R}^3$、速度为 $v_W(t) = \dot{p}_W(t) \in \mathbb{R}^3$、真实角速度（表达在载体系 $I$）为 $\omega(t) \in \mathbb{R}^3$、世界系下的真加速度为 $a_W(t) = \ddot{p}_W(t) \in \mathbb{R}^3$。世界系里的重力加速度矢量记作 $g_W \in \mathbb{R}^3$（例如在朝上为 $+z$ 的坐标系里，$g_W \approx [0, 0, -9.81]^\top\text{ m/s}^2$）。

1. **三轴陀螺仪测量 $\omega_m(t)$**：测量载体相对于惯性空间的瞬时角速度，叠加了慢变的零偏（Bias）$b_g(t)$ 和零均值高斯白噪声 $n_g(t)$：
   $$
   \omega_m(t) = \omega(t) + b_g(t) + n_g(t), \qquad n_g(t) \sim \mathcal{N}(0, \sigma_g^2 I_3)
   $$
2. **三轴加速度计测量 $a_m(t)$**：第 1 章打过照面，加速度计测的是作用在内部微机械质量块上的**比力（非引力加速度）**，而且是在芯片自身坐标系 $I$ 下测得的：
   $$
   a_m(t) = R_{WI}(t)^\top \big(a_W(t) - g_W\big) + b_a(t) + n_a(t), \qquad n_a(t) \sim \mathcal{N}(0, \sigma_a^2 I_3)
   $$
   再拿两个极限画面验算一遍符号的正负：
   - 芯片水平静置在实验桌上：$a_W = 0$，$R_{WI} = I_3$，$b_a = n_a = 0$。代入上式，$a_m = 0 - g_W = [0, 0, +9.81]^\top$，稳稳指向正上方（桌面支撑力的方向）；
   - 芯片在空中自由落体：$a_W = g_W$，于是 $a_W - g_W = 0$，芯片内部失重，$a_m = 0$。符号与物理直觉一致。
3. **零偏的随机游走模型（Random Walk）**：MEMS 芯片的零偏并不是出厂标定一次就永远不变的常数，每次上电或者芯片温度上升几摄氏度，零偏都会慢慢漂移。工程上用布朗运动（对白噪声积分）来刻画这种慢漂行为：
   $$
   \dot{b}_g(t) = n_{bg}(t), \qquad \dot{b}_a(t) = n_{ba}(t)
   $$

未补偿的零偏会通过重力耦合产生显著漂移。以常见消费级 IMU 为例：若陀螺仪存在 $0.01\text{ rad/s}$（约每秒 $0.57^\circ$）的未补偿零偏，单独积分 $10$ 秒后姿态角误差将达到 $5.7^\circ$。由于比力测量中包含重力向量 $g_W$，姿态角倾斜会使 $9.81\text{ m/s}^2$ 的重力在水平方向产生大小为 $9.81 \times \sin(5.7^\circ) \approx 0.97\text{ m/s}^2$ 的**虚假水平加速度**；再经二次时间积分（$\frac{1}{2} a t^2$），十秒内即可累积近五十米的水平位置漂移。

这正是现代紧耦合 SLAM 需要将 $b_g, b_a$ 作为动态在线估计状态变量纳入优化器的物理原因：仅凭 IMU 自身无法区分姿态倾斜与真实水平加速，只有借助激光雷达或相机提供的外部几何约束，才能将零偏在线校准。

---

## 二、连续时间运动学微分方程与离散中值积分

把上述物理测量方程反解出真实的运动导数 $\omega = \omega_m - b_g - n_g$ 与 $a_W = R_{WI}(a_m - b_a - n_a) + g_W$，代入第 2.1 节推出来的旋转微分方程 $\dot{R}_{WI} = R_{WI}[\omega]_\times$，整套**刚体与 IMU 连续时间运动学方程**干净利落地写成六行：

$$
\begin{aligned}
\dot{R}_{WI}(t) &= R_{WI}(t)\,[\omega_m(t) - b_g(t) - n_g(t)]_\times \\
\dot{p}_W(t) &= v_W(t) \\
\dot{v}_W(t) &= R_{WI}(t)\,\big(a_m(t) - b_a(t) - n_a(t)\big) + g_W(t) \\
\dot{b}_g(t) &= n_{bg}(t), \qquad \dot{b}_a(t) &= n_{ba}(t), \qquad \dot{g}_W(t) = 0
\end{aligned}
$$

写代码不可能对连续时间做无限细积分，IMU 硬件给出的是离散采样序列 $(\omega_{m,k}, a_{m,k})$ 和 $(\omega_{m,k+1}, a_{m,k+1})$，时间间隔 $\Delta t = t_{k+1} - t_k$（例如 $5\text{ ms}$）。

最粗糙的做法是**欧拉积分**（假定整个 $\Delta t$ 区间里一直用起始时刻 $t_k$ 的读数）。但如果机器人正在高速拐弯或急加速，只用起点读数会系统性地漏掉半个步长内的变化量，引入一阶截断误差。

工程里既简单又稳健的标准替代方案，叫做**中值积分（Midpoint Integration）**。取两帧读数的算术平均值作为区间中点的等效测量值（先去掉当前零偏估计 $b_{g,k}, b_{a,k}$）：

1. **平均角速度与流形旋转更新**：
   $$
   \bar{\omega} = \frac{1}{2}\big(\omega_{m,k} + \omega_{m,k+1}\big) - b_{g,k} \in \mathbb{R}^3
   $$
   利用 2.2 节的罗德里格斯指数映射更新姿态：
   $$
   R_{k+1} = R_k\,\exp([\bar{\omega}\,\Delta t]_\times) \in \mathrm{SO}(3)
   $$
   由于使用了群上的指数映射 $\exp$，递推过程中 $R_{k+1}$ 始终保持正交（工程上可每隔数千步做一次轻量级正交化以消除浮点末位舍入误差），不会像直接加法那样破坏正交性。
2. **用两端旋转分别把比力搬回世界系再平均**：
   这一点需要特别注意：不能先把 $a_{m,k}$ 和 $a_{m,k+1}$ 直接平均后再乘 $R_k$，因为 $t_{k+1}$ 时刻芯片已经转到了新朝向 $R_{k+1}$。必须先把两端各自的纯比力分别用当时各自的旋转搬进世界系 $W$，再取世界系加速度的均值并加上重力：
   $$
   \bar{a}_W = \frac{1}{2}\Big(R_k(a_{m,k} - b_{a,k}) + R_{k+1}(a_{m,k+1} - b_{a,k})\Big) + g_{W,k} \in \mathbb{R}^3
   $$
3. **更新速度、位置与零偏标称值**：
   $$
   v_{k+1} = v_k + \bar{a}_W\,\Delta t, \qquad p_{k+1} = p_k + v_k\,\Delta t + \frac{1}{2}\bar{a}_W\,\Delta t^2
   $$
   在没有噪声驱动的标称状态递推里，零偏和重力保持不变：$b_{g,k+1} = b_{g,k}$， $b_{a,k+1} = b_{a,k}$， $g_{W,k+1} = g_{W,k}$。

这样一来，每来一包 IMU 数据就跑一次中值积分，就能顺手完成第 1.1 节提到过的**点云运动去畸变（反向传播）**：假设一帧旋转激光雷达从扫描开始时刻 $t_i$ 扫到结束时刻 $t_{i+1}$，我们把所有打在不同微秒时刻 $\tau_k \in [t_i, t_{i+1}]$ 的激光点 $p_{L,k}$，先插值取出当时的瞬时载体位姿 $T_{WI}(\tau_k)$ 搬到世界系，再通过扫描结束时刻位姿的逆 $T_{WI}(t_{i+1})^{-1}$ 统一投影回结束时刻的载体局部系 $I(t_{i+1})$：

$$
p_{I(t_{i+1}), k} = T_{WI}(t_{i+1})^{-1}\, T_{WI}(\tau_k)\, T_{IL}\, p_{L,k}
$$

经过这一下反向补偿，原本因为边走边转而拉扯变形的一整圈扫描，就等价于在 $t_{i+1}$ 那一瞬间静止拍下的一张干净刚体快照，严格满足第 1.2 节第一性原理的同一刚体时刻假设。

从比力方程还可以直接得出一条可观性结论：IMU 能够约束俯仰与横滚角，但无法约束偏航角（Yaw）。地球重力 $g_W$ 始终沿竖直方向向下，只要载体发生俯仰或横滚倾斜，重力在加速度计三轴上的投影就会改变，因此重力使俯仰与横滚成为全局可观量；而如果将整个世界坐标系连同载体朝向和点云地图一起绕竖直重力轴旋转 $10^\circ$，陀螺仪与加速度计的读数保持不变。这正是纯惯性-里程计系统具有四个不可观全局规范自由度（$x, y, z$ 平移原点与绕重力轴的偏航角 $\psi$）的物理根源，偏航与全局位置会随时间累积漂移，需依赖后端闭环或外部锚点加以约束。

---

## 三、现代 LIO / LIVO 的复合流形状态 $\mathcal{X}$ 与局部误差空间

现在把镜头拉远一点，看一看现代紧耦合激光-惯性里程计（LIO）或激光-惯性-视觉系统（LIVO）在单帧优化里，究竟要把哪些未知数排进同一个待估状态 $\mathcal{X}$。把上面运动学里用到的所有物理量全部装进来，就构成了全书最核心的**复合流形状态空间**：

$$
\mathcal{X} = \big(R_{WI},\; p_W,\; v_W,\; b_g,\; b_a,\; g_W\big)
\in \mathrm{SO}(3) \times \mathbb{R}^3 \times \mathbb{R}^3 \times \mathbb{R}^3 \times \mathbb{R}^3 \times \mathbb{S}^2
$$

等一下——前面四个 $\mathbb{R}^3$ 都很好理解，为什么最后的重力矢量 $g_W$ 写的不是 $\mathbb{R}^3$，而是二维球面 $\mathbb{S}^2$（确切地说，是半径固定为 $G \approx 9.81\text{ m/s}^2$ 的二维球面流形 $\mathbb{S}^2_G$）？

从物理上讲，地球表面重力的大小 $G = \|g_W\|_2 \approx 9.81\text{ m/s}^2$ 是已知常数，无需从含噪传感数据中再将其估计为诸如 $12.3$ 之类的未知标量；未知的是系统开机时载体初始姿态与真实竖直方向之间的俯仰和横滚偏差。当初始世界系 $W$ 尚未完成重力对齐时，真实重力矢量在 $W$ 中的方向落在一个固定半径的二维球面上，因此仅具有 **2 个旋转自由度**（绕重力自身方向旋转不改变重力矢量）。

数一数整个复合状态 $\mathcal{X}$ 的局部真实自由度：
- 旋转 $R_{WI} \in \mathrm{SO}(3)$：$3$ 维；
- 位置 $p_W$、速度 $v_W$、陀螺零偏 $b_g$、加计零偏 $b_a$ 各在 $\mathbb{R}^3$：$4 \times 3 = 12$ 维；
- 重力方向 $g_W \in \mathbb{S}^2$：$2$ 维（如果系统在初始化阶段已经把世界系 $z$ 轴对齐到竖直重力方向，则可锁定 $g_W = [0, 0, -G]^\top$，省去这 2 维留下经典的 $15$ 维状态；若不假定开机水平且允许在线联合优化重力方向，则保留这 $17$ 维；如果再把待标定外参 $T_{IL} \in \mathrm{SE}(3)$ 也放进状态里在线微调，就会扩成 $23$ 维）。

和前面学过的一模一样：虽然 $\mathcal{X}$ 横跨了平直欧氏空间、$\mathrm{SO}(3)$ 旋转群和 $\mathbb{S}^2$ 球面，但它的**局部微小误差向量 $\delta x$ 完全住在一块平坦的线性向量空间里**：

$$
\delta x = \begin{bmatrix} \delta\phi \\ \delta p \\ \delta v \\ \delta b_g \\ \delta b_a \\ \delta\theta_g \end{bmatrix} \in \mathbb{R}^{17}
$$

借助 2.3 节建立的广义加 $\boxplus$ 算子，每当优化器解出了这 17 个纯线性实数，每个分量各回各家，在自己的流形上安全更新：
- $R_{WI} \leftarrow R_{WI}\exp([\delta\phi]_\times)$（在 $\mathrm{SO}(3)$ 上右乘）；
- $p_W \leftarrow p_W + \delta p$，$v_W \leftarrow v_W + \delta v$，$b_g \leftarrow b_g + \delta b_g$，$b_a \leftarrow b_a + \delta b_a$（在欧氏空间直接加）；
- $g_W \leftarrow \exp([B_g\,\delta\theta_g]_\times)\,g_W$（为了把 2 维步长 $\delta\theta_g \in \mathbb{R}^2$ 映射到球面切空间，只需在当前重力矢量 $g_W$ 垂直的平面上取两个相互正交的单位向量排成基底矩阵 $B_g = [b_1, b_2] \in \mathbb{R}^{3\times 2}$——满足 $b_1^\top g_W = b_2^\top g_W = 0$ 且 $b_1^\top b_2 = 0$——乘出转轴后再用罗德里格斯旋转一下 $g_W$，既无万向锁，又能保证 $\|g_W\|_2 \equiv G$ 恒定不变）。

至此，第 2 章完成了弯曲流形上的刚体运动学、求导规则与复合状态定义。下一章（第 3 章）将进入非线性最小二乘优化，结合“弹簧网络”的物理直觉推导高斯-牛顿法与 LM 阻尼，说明包含 $H = J^\top W J$ 与 $g = J^\top W r$ 的正规方程如何在流形切空间中迭代减小残差。

---

## 本章延伸查阅与变种路标

以下文献构成了现代机器人李群微积分与惯性流形融合的主线骨架（明确区分已发表文献与预印本，并标出各自改动的核心零件）：

1. **Solà, Deray & Atchuthan (2018, arXiv 预印本)** — *A micro Lie theory for state estimation in robotics*：系统统一了本文第 2 章使用的 $\mathrm{SO}(3)/\mathrm{SE}(3)$ 左右扰动、伴随矩阵 $\mathrm{Ad}_T$、左/右雅可比 $J_l, J_r$ 与 $\boxplus,\boxminus$ 记号体系，是最具代表性的入门工具骨架文献。
2. **Forster et al. (2017, IEEE T-RO, 已发表)** — *On-Manifold Preintegration for Real-Time Visual-Inertial Odometry*：针对关键帧之间的高频 IMU 数据，将离散流形积分封装为不依赖起始位姿的“预积分量”零件，并用右雅可比 $J_r$ 实现零偏变化后的一阶免重积分修正。
3. **He et al. (2022, IEEE T-ASE / IKFoM, 已发表)** — *Kalman Filters on Differentiable Manifolds*：将流形 $\boxplus,\boxminus$ 抽象推广到包含 $\mathbb{S}^2$ 重力球面的任意复合流形，自动推导出迭代误差状态卡尔曼滤波所需的切空间传播矩阵与协方差投影算子。
4. **Xu et al. (2022, IEEE T-RO / FAST-LIO2, 已发表)** — *FAST-LIO2: Fast Direct LiDAR-Inertial Odometry*：将本节所示 $(R, p, v, b_g, b_a, g_W, T_{IL})$ 复合流形直接嵌入流形迭代卡尔曼滤波框架，用反向传播实现点级去畸变并与原始点到面残差紧耦合。
5. **Shan et al. (2020, IROS / LIO-SAM, 已发表)** — *LIO-SAM: Tightly-coupled Lidar Inertial Odometry via Smoothing and Mapping*：在因子图非线性优化求解器中，把 Forster 流形 IMU 预积分残差与激光里程计/闭环因子放在同一复合状态流形上联合优化。
6. **Hartley et al. (2020, IJRR / InEKF, 已发表)** — *Contact-aided invariant extended Kalman filtering for robot state estimation*：改动了状态群的构造零件，把旋转、位置、速度与足端接触点一起塞进扩展矩阵李群 $\mathrm{SE}_k(3)$，利用不变观测误差的对数线性特性消除了传统滤波中状态依赖的雅可比偏差。

> 导航： [上一节：2.3 流形微积分与右雅可比](./03_perturbation_and_right_jacobian.md) | [全书目录](../../README.md) | [下一节：3.1 弹簧网络直觉：高斯-牛顿法与 LM 阻尼](../ch03_nonlinear_least_squares/01_spring_network_and_gauss_newton.md)
