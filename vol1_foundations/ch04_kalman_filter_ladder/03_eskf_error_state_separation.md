> 导航： [上一节：4.2 EKF 与线性化隐患](./02_ekf_and_linearization_trap.md) | [全书目录](../../README.md) | [下一节：4.4 迭代误差状态滤波 ESIKF 与 Woodbury 降维](./04_esikf_and_woodbury_reduction.md)

# 4.3 为什么三维姿态 + IMU 逼出 ESKF：名义态与误差态分离的三大红利

上一节指出，直接 EKF 在三维姿态上存在两个困难：旋转流形不能直接做向量加法，而引入冗余坐标（四元数或旋转矩阵）会导致协方差矩阵秩亏。接入高频惯性测量单元（IMU，每秒 200 到 1000 帧）后，姿态快速变化且传感器零偏缓慢漂移，在全局全状态上直接运行 EKF 容易出现数值不稳定。

为此，**误差状态卡尔曼滤波（Error-State Kalman Filter, ESKF）** 将状态拆分为两部分：把大信号放在流形上做确定性积分，把小误差留在原点附近的平直切空间里做线性滤波。本节将推导这一拆分下的误差态运动学方程与重置机制，并说明它如何克服直接 EKF 的结构性难题。

---

## 一、大信号与小误差分离：18 维惯性状态切分

考虑一套标准的三维激光-惯性导航全状态 $x$（与第二章流形定义一致，采用世界系 $W$ 与 IMU 体系 $I$，重力向量 $g_W \in \mathbb{R}^3$ 也在世界系下估计以容许倾角初始化）。我们把真实的物理状态 $x_{\text{true}}$ 拆成两个部分，通过流形广义加法 $\boxplus$ 组合在一起：

$$
x_{\text{true}} = \hat{x} \boxplus \delta x.
\tag{4.15}
$$

1. **名义态（Nominal State）$\hat{x} = (\hat{R}, \hat{p}, \hat{v}, \hat{b}_g, \hat{b}_a, \hat{g}_W)$**：
   名义态表示大信号。$\hat{R} = \hat{R}_{WI} \in \mathrm{SO}(3)$ 位于旋转流形上（工程中可用正交矩阵或单位四元数存储），$\hat{p}, \hat{v}, \hat{b}_g, \hat{b}_a, \hat{g}_W \in \mathbb{R}^3$ 分别是位置、速度、陀螺零偏、加计零偏与世界重力向量。名义态只负责利用 IMU 读数在流形上做无噪声的确定性积分，不参与协方差运算，因此可以保持 $\mathrm{SO}(3)$ 正交性。
2. **误差态（Error State）$\delta x \in \mathbb{R}^{18}$**：
   误差态表示小误差，全部位于当前名义态处的平直欧氏切空间内：
   $$
   \delta x = \begin{bmatrix} \delta\phi^\top, & \delta p^\top, & \delta v^\top, & \delta b_g^\top, & \delta b_a^\top, & \delta g_W^\top \end{bmatrix}^\top \in \mathbb{R}^{18}.
   $$
   其中每一个子块均为 $3$ 维自由向量（注：若像部分流形库把重力模长固定、仅在二维球面 $S^2$ 上参数化，则 $\delta g$ 降为 $2$ 维、总维数为 $17$ 维；本教材沿用惯例取无约束 $3$ 维重力，共 $18$ 维）。

采用全书统一的右扰动定义，名义态与误差态的具体合成规则 $\hat{x} \boxplus \delta x$ 如下：

$$
\begin{aligned}
R_{\text{true}} &= \hat{R}\exp([\delta\phi]_\times), \qquad p_{\text{true}} = \hat{p} + \delta p, \qquad v_{\text{true}} = \hat{v} + \delta v, \\
b_{g,\text{true}} &= \hat{b}_g + \delta b_g, \qquad\;\; b_{a,\text{true}} = \hat{b}_a + \delta b_a, \qquad\;\; g_{W,\text{true}} = \hat{g}_W + \delta g_W.
\end{aligned}
\tag{4.16}
$$

可以将名义态 $\hat{x}$ 视为由高频 IMU 驱动的主轨迹，无论载体如何旋转（即使旋转 $360^\circ$）或移动，都只按运动学公式向前积分；误差态 $\delta x$ 则是附着在主轨迹旁边的微小修正量，用于刻画传感器噪声和零偏估计误差导致的累积偏差。在没有激光雷达新观测输入之前，由于噪声零均值，误差态的均值估计保持在原点 $\widehat{\delta x} = 0$，滤波器只需通过线性方程递推其 $18\times 18$ 协方差矩阵 $P$。

---

## 二、推导误差态运动学方程与离散传递矩阵 $F_x$

下面推导误差态 $\delta x$ 随时间 $\tau$ 演化的运动学方程。

已知真实连续时间 IMU 运动学为（角速度测量 $\omega_m = \omega_{\text{true}} + b_g + n_g$，比力加速度测量 $a_m = a_{\text{true}} + b_a + n_a$，其中 $n_g, n_a$ 为白噪声，零偏导数为随机游走 $n_{bg}, n_{ba}$）：

$$
\dot{R} = R\,[\omega_m - b_g - n_g]_\times, \quad
\dot{p} = v, \quad
\dot{v} = R\,(a_m - b_a - n_a) + g_W.
$$

而名义态 $\hat{x}$ 只做无噪声的确定性积分，记名义去偏输入 $\hat{\omega} \triangleq \omega_m - \hat{b}_g$、$\hat{a} \triangleq a_m - \hat{b}_a$：

$$
\dot{\hat{R}} = \hat{R}\,[\hat{\omega}]_\times, \quad
\dot{\hat{p}} = \hat{v}, \quad
\dot{\hat{v}} = \hat{R}\,\hat{a} + \hat{g}_W, \quad
\dot{\hat{b}}_g = 0, \quad \dot{\hat{b}}_a = 0, \quad \dot{\hat{g}}_W = 0.
\tag{4.17}
$$

现在把式 (4.16) 分别代入真值微分方程，与名义态微分方程相减，忽略两个小量相乘的二阶无穷小项（例如 $\delta\phi \times \delta b_g \approx 0$）：

### 1. 姿态误差微分 $\delta\dot{\phi}$

把 $R = \hat{R}\exp([\delta\phi]_\times) \approx \hat{R}(I_3 + [\delta\phi]_\times)$ 对时间求导：

$$
\dot{R} \approx \dot{\hat{R}}(I_3 + [\delta\phi]_\times) + \hat{R}[\delta\dot{\phi}]_\times
= \hat{R}[\hat{\omega}]_\times(I_3 + [\delta\phi]_\times) + \hat{R}[\delta\dot{\phi}]_\times.
$$

另一方面，用真值运动学代入 $R$ 与 $b_g = \hat{b}_g + \delta b_g$，注意到 $\omega_m - b_g - n_g = \hat{\omega} - \delta b_g - n_g$：

$$
\dot{R} \approx \hat{R}(I_3 + [\delta\phi]_\times)[\hat{\omega} - \delta b_g - n_g]_\times
\approx \hat{R}[\hat{\omega}]_\times + \hat{R}[\delta\phi]_\times[\hat{\omega}]_\times - \hat{R}[\delta b_g + n_g]_\times.
$$

令两式相等，两边同时左乘 $\hat{R}^\top$ 并消去 $\hat{R}[\hat{\omega}]_\times$：

$$
[\delta\dot{\phi}]_\times = [\delta\phi]_\times[\hat{\omega}]_\times - [\hat{\omega}]_\times[\delta\phi]_\times - [\delta b_g + n_g]_\times.
$$

利用反对称矩阵的李括号恒等式 $[a]_\times [b]_\times - [b]_\times [a]_\times = [a \times b]_\times = -[[b]_\times a]_\times$，可得 $[\delta\phi]_\times[\hat{\omega}]_\times - [\hat{\omega}]_\times[\delta\phi]_\times = -[[\hat{\omega}]_\times \delta\phi]_\times$。去掉两边的 $[\cdot]_\times$ 算子，即得姿态误差动力学方程：

$$
\delta\dot{\phi} = -[\hat{\omega}]_\times \delta\phi - \delta b_g - n_g.
\tag{4.18}
$$

### 2. 速度与位置误差微分 $\delta\dot{v}, \delta\dot{p}$

对 $v = \hat{v} + \delta v$ 直接做差，利用 $R(a_m - b_a - n_a) \approx \hat{R}(I_3 + [\delta\phi]_\times)(\hat{a} - \delta b_a - n_a)$，展开并只留一阶小量，同时利用 $[\delta\phi]_\times \hat{a} = -[\hat{a}]_\times \delta\phi$：

$$
\begin{aligned}
\delta\dot{v} &= \dot{v} - \dot{\hat{v}} \approx \hat{R}[\delta\phi]_\times \hat{a} - \hat{R}\,\delta b_a - \hat{R}\,n_a + \delta g_W \\
&= -\hat{R}[\hat{a}]_\times \delta\phi - \hat{R}\,\delta b_a + \delta g_W - \hat{R}\,n_a, \\
\delta\dot{p} &= \dot{p} - \dot{\hat{p}} = \delta v,
\end{aligned}
\tag{4.19}
$$

而零偏与重力的误差导数直接由随机游走驱动：$\delta\dot{b}_g = n_{bg}$、$\delta\dot{b}_a = n_{ba}$、$\delta\dot{g}_W = 0$。

将上述六个方程整理为 $18\times 18$ 分块矩阵形式，即可写出连续时间误差状态空间方程：

$$
\delta\dot{x} = F_{\text{cont}}\,\delta x + G_{\text{cont}}\, n,
\qquad
n = \begin{bmatrix} n_g^\top, & n_a^\top, & n_{bg}^\top, & n_{ba}^\top \end{bmatrix}^\top \in \mathbb{R}^{12},
$$

$$
F_{\text{cont}} = \begin{bmatrix}
-[\hat{\omega}]_\times & 0 & 0 & -I_3 & 0 & 0 \\
0 & 0 & I_3 & 0 & 0 & 0 \\
-\hat{R}[\hat{a}]_\times & 0 & 0 & 0 & -\hat{R} & I_3 \\
0 & 0 & 0 & 0 & 0 & 0 \\
0 & 0 & 0 & 0 & 0 & 0 \\
0 & 0 & 0 & 0 & 0 & 0
\end{bmatrix} \in \mathbb{R}^{18\times 18},
\quad
G_{\text{cont}} = \begin{bmatrix}
-I_3 & 0 & 0 & 0 \\
0 & 0 & 0 & 0 \\
0 & -\hat{R} & 0 & 0 \\
0 & 0 & I_3 & 0 \\
0 & 0 & 0 & I_3 \\
0 & 0 & 0 & 0
\end{bmatrix} \in \mathbb{R}^{18\times 12}.
\tag{4.20}
$$

在一个极短的 IMU 采样间隔 $\Delta\tau$（典型值 $2\sim 5\,\mathrm{ms}$）内，离散状态转移矩阵取一阶（或对姿态角块取精确旋转阵 $\exp(-[\hat{\omega}\Delta\tau]_\times)$）即可：

$$
F_x \approx I_{18} + F_{\text{cont}}\,\Delta\tau, \qquad Q_d \approx G_{\text{cont}} Q_{\text{cont}} G_{\text{cont}}^\top\, \Delta\tau
$$

（若需处理剧烈旋转下的更精确离散化，左上角 $\delta\phi$ 对自身的子块可写为 $\exp(-[\hat{\omega}\Delta\tau]_\times)$，对应位置与速度对姿态、零偏的交叉耦合块按梯形中值积分保留，以保证转移阵满足群上的精确旋转传播。）

连续时间噪声协方差 $Q_{\text{cont}} = \operatorname{diag}(\sigma_g^2 I_3, \sigma_a^2 I_3, \sigma_{bg}^2 I_3, \sigma_{ba}^2 I_3) \in \mathbb{R}^{12\times 12}$ 中，前两块对应陀螺与加计白噪声，在每个 $\Delta\tau$ 内通过 $G_{\text{cont}}$ 直接增大姿态与速度误差的方差；后两块由随机游走驱动，使零偏协方差随时间缓慢增长，从而限制滤波器对历史零偏估计的过度信任。

因此，每收到一帧 IMU 数据，名义态 $\hat{x}$ 在流形上做中值积分，同时 $18\times 18$ 协方差按 $P \leftarrow F_x P F_x^\top + Q_d$ 线性传播；误差态的均值依然保持为 $\widehat{\delta x} = 0$，无需额外计算状态均值传播。

在工程实现中，两帧激光雷达相隔的 $50\sim 100\,\mathrm{ms}$ 窗口内通常会收到 $20\sim 50$ 帧 IMU 读数。名义态更新与误差态协方差传播只涉及 $3\times 3$ 旋转矩阵乘法和 $18\times 18$ 稀疏分块矩阵运算，计算开销较小。此外，前向传播过程中记录的各 IMU 采样时刻名义位姿与速度 $(\hat{R}(\tau_i), \hat{p}(\tau_i), \hat{v}(\tau_i))$，在激光扫描结束后还可用于将扫描期间因载体运动引起的点云畸变补偿回帧尾时刻（即反向传播去畸变）。

---

## 三、观测更新、状态注入与切空间重置（Reset）

当一帧激光雷达（或视觉特征）到达时，将激光点投影到当前名义态 $\hat{x}$ 预测的地图上，计算点到面观测残差，并在 $\hat{x}$ 的切空间（$\delta x = 0$ 处）对残差求雅可比矩阵 $H_k \in \mathbb{R}^{m\times 18}$。

由于误差态 $\delta x$ 位于平直欧氏向量空间 $\mathbb{R}^{18}$ 内，且先验均值 $\widehat{\delta x}^- = 0$，可直接将其代入 4.1 节的标准卡尔曼更新公式，得到后验误差均值 $\widehat{\delta x}^+ \in \mathbb{R}^{18}$ 与后验协方差 $P^+$：

$$
\begin{aligned}
K_k &= P^- H_k^\top \bigl(H_k P^- H_k^\top + R_k\bigr)^{-1}, \\
\widehat{\delta x}^+ &= K_k \bigl(z_k - h(\hat{x}^-, 0)\bigr), \qquad &\text{（注意 }\widehat{\delta x}^- = 0\text{，直接用残差更新增量）} \\
P^+ &= (I_{18} - K_k H_k)\, P^-.
\end{aligned}
\tag{4.21}
$$

得到最优修正量 $\widehat{\delta x}^+$ 后，将其注入流形上的名义态：

$$
\hat{x}_{\text{new}} \leftarrow \hat{x}^- \boxplus \widehat{\delta x}^+.
\tag{4.22}
$$

注入之后，修正常量已并入名义态，误差态均值随之归零（$\widehat{\delta x}_{\text{reset}} \leftarrow 0$）。此时需要进一步检查：协方差矩阵 $P^+$ 是否可以直接沿用。

先考虑旋转部分。注入前的参考坐标系是旧名义姿态 $\hat{R}^-$，其真值残差 $\delta\phi = \widehat{\delta\phi}^+ + \tilde{\delta\phi}$ 定义在 $\hat{R}^-$ 的切空间内；注入之后，名义姿态更新为 $\hat{R}_{\text{new}} = \hat{R}^- \exp([\widehat{\delta\phi}^+]_\times)$，新切空间相对旧切空间旋转了角度 $\widehat{\delta\phi}^+$。因此需要将残余随机误差 $\tilde{\delta\phi} = \delta\phi - \widehat{\delta\phi}^+$ 投影到新的切空间基准上，使新残余误差 $\delta\phi_{\text{new}}$ 保持物理真值不变：

$$
\hat{R}_{\text{new}} \exp([\delta\phi_{\text{new}}]_\times) = \hat{R}^- \exp([\widehat{\delta\phi}^+ + \tilde{\delta\phi}]_\times)
\;\Longrightarrow\;
\exp([\delta\phi_{\text{new}}]_\times) = \exp(-[\widehat{\delta\phi}^+]_\times) \exp([\widehat{\delta\phi}^+ + \tilde{\delta\phi}]_\times).
$$

根据第二章介绍的 Baker-Campbell-Hausdorff（BCH）展开与 $\mathrm{SO}(3)$ 右雅可比定义 $\exp([\phi+\eta]_\times) \approx \exp([\phi]_\times)\exp([J_r(\phi)\eta]_\times)$，对一阶小量 $\tilde{\delta\phi}$ 有：

$$
\delta\phi_{\text{new}} = J_r(\widehat{\delta\phi}^+)\, \tilde{\delta\phi} \approx \left(I_3 - \frac{1}{2}[\widehat{\delta\phi}^+]_\times\right) \tilde{\delta\phi}.
\tag{4.23}
$$

其余 15 维平移、速度、零偏与重力全部在平直欧氏空间里，切空间不随基准点移动而旋转，投影阵就是单位阵 $I_{15}$。把它们拼在一起，就得到了**切空间重置雅可比（Reset Jacobian）** $G \in \mathbb{R}^{18\times 18}$：

$$
G = \begin{bmatrix} J_r(\widehat{\delta\phi}^+) & 0 \\ 0 & I_{15} \end{bmatrix} \approx \begin{bmatrix} I_3 - \frac{1}{2}[\widehat{\delta\phi}^+]_\times & 0 \\ 0 & I_{15} \end{bmatrix},
\qquad
P_{\text{reset}} = G\, P^+\, G^\top.
\tag{4.24}
$$

工程注记：通常单步激光更新姿态修正量 $\widehat{\delta\phi}^+$ 只有几毫弧度，反对称项 $\frac{1}{2}[\widehat{\delta\phi}^+]_\times$ 的量级大约只有 $10^{-3}$，此时 $J_r \approx I_3$ 非常接近单位阵，部分轻量工程实现为了省去一次 $18\times 18$ 乘法会直接取 $G \approx I_{18}$；但在激光初值偏差较大、长时间盲推后重定位或出现大角度姿态跳变校正时，仍需完整保留 $G P^+ G^\top$ 以严格保持切空间协方差的几何一致性，防止姿态与速度的交叉协方差项出现偏差。

此外，若名义态中的姿态在内存中以单位四元数存储，更新注入时四元数乘法 $\hat{q}_{\text{new}} \leftarrow \hat{q}^- \otimes \operatorname{Exp}(\widehat{\delta\phi}^+)$ 属于 $\mathrm{SO}(3)$ 群内部的保范数乘法，理论上保持单位长度；工程中每步执行一次归一化仅用于消除浮点舍入误差（如 4.2 节所述的模长漂移），不会影响位于 $3$ 维切空间内的 $18\times 18$ 协方差矩阵 $P$。

---

## 四、ESKF 的三点结构优势

与 4.2 节的直接 EKF 相比，现代激光-惯性 SLAM（从早期的 MSCKF 到 FAST-LIO 系列）普遍采用 ESKF 的原因可归纳为三点：

1. **最小维数、非奇异的协方差矩阵**
   名义态 $\hat{R}$ 可以按 $3\times 3$ 旋转矩阵或 $4$ 维四元数存储，而不进入协方差矩阵；协方差矩阵 $P \in \mathbb{R}^{18\times 18}$ 中只包含 $3$ 维自由的旋转切向微扰 $\delta\phi$。自由度与物理流形维数相等，避免了冗余参数导致的径向秩亏与奇异性。
2. **围绕原点 $\delta x = 0$ 线性化，远离大角度非线性区**
   即使载体发生大角度旋转（例如连续旋转 $10$ 圈），姿态大信号也由名义态积分处理。线性动力学矩阵 $F_{\text{cont}}$ 与雅可比始终在 $\delta x = 0$ 附近展开，$\exp([\delta\phi]_\times) \approx I_3 + [\delta\phi]_\times$ 的小角近似在真实姿态误差足够小时有效，也不会遇到万向节锁死。
3. **高阶交叉项可安全忽略，且计算异步解耦**
   激光观测通常按几十毫秒的周期修正名义态，并把估计的误差均值重置为零。重置本身不能保证真实误差很小。仅当跟踪稳定、真实误差足够小时，推导式 (4.18)–(4.19) 时忽略的二阶项（如 $O(\|\delta\phi\|\cdot\|\delta b_g\|)$）在数值上很小；同时高频 IMU 名义积分与低频滤波更新相互解耦，计算效率较高。

至此，ESKF 解决了直接 EKF 的流形加法与协方差秩亏问题，但 4.2 节指出的单步线性化误差仍未消除：标准 ESKF 仅在预测名义态 $\hat{x}^-$ 处搜索近邻并线性化一次，若预测状态 $\hat{x}^-$ 偏差较大（例如 $2^\circ$），点云容易匹配到错误的邻近平面。下一节将引入迭代误差状态卡尔曼滤波（ESIKF）消除单步线性化误差，并用 Woodbury 矩阵求逆引理将 $2000\times 2000$ 量级的矩阵求逆降维至 $18\times 18$。

> 导航： [上一节：4.2 EKF 与线性化隐患](./02_ekf_and_linearization_trap.md) | [全书目录](../../README.md) | [下一节：4.4 迭代误差状态滤波 ESIKF 与 Woodbury 降维](./04_esikf_and_woodbury_reduction.md)
