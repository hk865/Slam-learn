> 导航： [上一节：2.1 为什么三维旋转不能直接相加](./01_why_rotations_cannot_be_added.md) | [全书目录](../../README.md) | [下一节：2.3 流形微积分：左右扰动、伴随与右雅可比](./03_perturbation_and_right_jacobian.md)

# 2.2 李代数 so(3)/se(3)、指数对数映射与罗德里格斯公式完整推导

上一节通过对正交约束 $R^\top R = I_3$ 求导，引出了单位阵 $I_3$ 处的切空间李代数 $\mathfrak{so}(3)$（反对称矩阵空间）及刚体旋转微分方程：

$$
\dot{R}(t) = R(t)\,[\omega(t)]_\times
$$

本节回答两个问题：已知一小段时间内的恒定角速度 $\omega$，如何将其积分回满足 $R^\top R = I_3$ 的旋转矩阵（指数映射、罗德里格斯公式及其逆过程对数映射）；加入平移构成刚体位姿 $T \in \mathrm{SE}(3)$ 后，切空间步长如何映射为 $4\times 4$ 变换矩阵。

---

## 一、解微分方程：指数映射与 $[\hat{\phi}]_\times^3$ 周期律

设一小段时间 $\Delta t$ 内角速度保持常量 $\omega \in \mathbb{R}^3$，初始时刻 $R(0) = I_3$。将微分方程 $\dot{R}(t) = R(t)[\omega]_\times$ 类比常系数线性微分方程 $\dot{x} = a x$（仅将标量 $a$ 替换为常矩阵 $[\omega]_\times$）：对 $R(t) = I_3 + t[\omega]_\times + \frac{t^2}{2!}[\omega]_\times^2 + \cdots$ 逐项求导，恰好等于 $R(t)[\omega]_\times$。于是 $t = \Delta t$ 时刻的精确解由**矩阵指数函数**给出：

$$
R(\Delta t) = \exp\big([\omega \Delta t]_\times\big)
$$

把累积旋转矢量记作 $\phi \triangleq \omega \Delta t \in \mathbb{R}^3$。它是一个指向旋转轴方向的向量，长度恰为转过的弧度角 $\theta \triangleq \|\phi\|_2 \ge 0$。当 $\theta > 0$ 时，把方向和大小拆开，写成单位旋转轴 $\hat{\phi} \triangleq \phi / \theta$（满足 $\|\hat{\phi}\|_2 = 1$）与角度 $\theta$ 的乘积：$\phi = \theta \hat{\phi}$。

按矩阵指数的泰勒幂级数定义，把 $[\phi]_\times = \theta [\hat{\phi}]_\times$ 展开成无穷级数：

$$
\exp([\phi]_\times) = \sum_{k=0}^{\infty} \frac{1}{k!}([\phi]_\times)^k = I_3 + \theta[\hat{\phi}]_\times + \frac{\theta^2}{2!}[\hat{\phi}]_\times^2 + \frac{\theta^3}{3!}[\hat{\phi}]_\times^3 + \frac{\theta^4}{4!}[\hat{\phi}]_\times^4 + \cdots
$$

数值计算无法直接求和无穷级数，但单位向量反对称矩阵 $[\hat{\phi}]_\times$ 的高次幂具有周期性，下面逐步推导这一规律。

任取一个三维向量 $v \in \mathbb{R}^3$，因为 $[\hat{\phi}]_\times v = \hat{\phi} \times v$，连续左乘两次 $[\hat{\phi}]_\times$ 就是矢量二重外积 $\hat{\phi} \times (\hat{\phi} \times v)$。利用三维矢量“三矢积公式” $a \times (b \times c) = (a^\top c)b - (a^\top b)c$（也可直接展开三个坐标分量验证）：

$$
[\hat{\phi}]_\times^2 v = \hat{\phi} \times (\hat{\phi} \times v) = (\hat{\phi}^\top v)\hat{\phi} - (\hat{\phi}^\top \hat{\phi})v = \big(\hat{\phi}\hat{\phi}^\top - I_3\big) v
$$

由于上式对任意向量 $v \in \mathbb{R}^3$ 均成立（其中 $\hat{\phi}^\top \hat{\phi} = \|\hat{\phi}\|_2^2 = 1$），消去右端的 $v$ 即得平方公式：

$$
[\hat{\phi}]_\times^2 = \hat{\phi}\hat{\phi}^\top - I_3
$$

也可以从几何分解理解这一步：将任意向量 $v$ 拆分为沿转轴 $\hat{\phi}$ 的分量 $v_\parallel = (\hat{\phi}^\top v)\hat{\phi} = (\hat{\phi}\hat{\phi}^\top)v$，以及垂直于转轴的分量 $v_\perp = v - v_\parallel$。作用一次 $[\hat{\phi}]_\times v = \hat{\phi} \times v$ 后，平行分量 $v_\parallel$ 变为零，垂直分量 $v_\perp$ 在垂直平面内逆时针旋转 $90^\circ$（长度不变，因 $\hat{\phi}$ 为单位向量）；再作用一次 $[\hat{\phi}]_\times$，它继续在同一平面内旋转 $90^\circ$，共旋转 $180^\circ$ 变为 $-v_\perp$。于是 $[\hat{\phi}]_\times^2 v = -v_\perp = -(v - \hat{\phi}\hat{\phi}^\top v) = (\hat{\phi}\hat{\phi}^\top - I_3)v$。

再左乘一次 $[\hat{\phi}]_\times$ 计算三次幂。由于 $[\hat{\phi}]_\times \hat{\phi} = \hat{\phi} \times \hat{\phi} = 0$，可得：

$$
[\hat{\phi}]_\times^3 = [\hat{\phi}]_\times \big(\hat{\phi}\hat{\phi}^\top - I_3\big) = \big([\hat{\phi}]_\times \hat{\phi}\big)\hat{\phi}^\top - [\hat{\phi}]_\times = -[\hat{\phi}]_\times
$$

三次幂回到一次幂的负值。继续往后相乘：
- $[\hat{\phi}]_\times^4 = [\hat{\phi}]_\times^3 [\hat{\phi}]_\times = -[\hat{\phi}]_\times^2$；
- $[\hat{\phi}]_\times^5 = -[\hat{\phi}]_\times^3 = +[\hat{\phi}]_\times$；
- $[\hat{\phi}]_\times^6 = +[\hat{\phi}]_\times^2$……

所有高于二次的矩阵幂次均化简为 $[\hat{\phi}]_\times$（奇数次）与 $[\hat{\phi}]_\times^2$（偶数次）的线性组合。

---

## 二、罗德里格斯公式、几何直觉与对数映射（含数值奇异保护）

将无穷级数按 $k=0$、奇数次幂和偶数次幂（$k \ge 2$）分为三部分：

$$
\exp([\phi]_\times)
= I_3 + \left(\theta - \frac{\theta^3}{3!} + \frac{\theta^5}{5!} - \cdots\right)[\hat{\phi}]_\times
+ \left(\frac{\theta^2}{2!} - \frac{\theta^4}{4!} + \frac{\theta^6}{6!} - \cdots\right)[\hat{\phi}]_\times^2
$$

第一组括号恰好是 $\sin\theta$ 的泰勒展开；第二组对比 $\cos\theta = 1 - \frac{\theta^2}{2!} + \frac{\theta^4}{4!} - \cdots$，恰好等于 $1 - \cos\theta$。由此得到**罗德里格斯公式（Rodrigues' Formula）**：

$$
\exp([\phi]_\times) = I_3 + \sin\theta\,[\hat{\phi}]_\times + (1 - \cos\theta)[\hat{\phi}]_\times^2
$$

### 1. 罗德里格斯公式的代数与几何检验

1. **代数检验（用熟悉的绕 $z$ 轴旋转验算）**：代入 $\hat{\phi} = [0, 0, 1]^\top$，算得 $[\hat{\phi}]_\times = \begin{bmatrix} 0 & -1 & 0 \\ 1 & 0 & 0 \\ 0 & 0 & 0 \end{bmatrix}$ 与 $[\hat{\phi}]_\times^2 = \begin{bmatrix} -1 & 0 & 0 \\ 0 & -1 & 0 \\ 0 & 0 & 0 \end{bmatrix}$。代入罗德里格斯公式：
   $$
   \exp([0,0,\theta]^\top_\times) = \begin{bmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & 1 \end{bmatrix} + \sin\theta\begin{bmatrix} 0 & -1 & 0 \\ 1 & 0 & 0 \\ 0 & 0 & 0 \end{bmatrix} + (1-\cos\theta)\begin{bmatrix} -1 & 0 & 0 \\ 0 & -1 & 0 \\ 0 & 0 & 0 \end{bmatrix} = \begin{bmatrix} \cos\theta & -\sin\theta & 0 \\ \sin\theta & \cos\theta & 0 \\ 0 & 0 & 1 \end{bmatrix}
   $$
   这与绕 $z$ 轴的基础旋转矩阵完全一致。
2. **几何分解直觉**：把 $[\hat{\phi}]_\times^2 = \hat{\phi}\hat{\phi}^\top - I_3$ 代入再作用到任意向量 $v$ 上，得到 $\exp([\phi]_\times)v = (\hat{\phi}^\top v)\hat{\phi} + \cos\theta\,(v - (\hat{\phi}^\top v)\hat{\phi}) + \sin\theta\,(\hat{\phi}\times v)$。第一项是 $v$ 沿转轴方向的分量，旋转前后保持不变；后两项则把垂直于转轴的分量在垂直平面内按逆时针转过 $\theta$ 角。

实际写代码时要注意一个细节：如果 $\theta$ 极其微小（比如 IMU 在 $200\text{ Hz}$ 下步长只有 $5\text{ ms}$，$\theta \approx 10^{-4}\text{ rad}$），直接除 $\theta$ 算 $\hat{\phi} = \phi / \theta$ 会有除零风险。此时先把 $\theta$ 塞回括号，直接写出：

$$
\exp([\phi]_\times) = I_3 + \frac{\sin\theta}{\theta}[\phi]_\times + \frac{1 - \cos\theta}{\theta^2}[\phi]_\times^2
$$

当 $\theta < 10^{-6}$ 时，用泰勒展开 $\frac{\sin\theta}{\theta} \approx 1 - \frac{\theta^2}{6}$ 和 $\frac{1-\cos\theta}{\theta^2} \approx \frac{1}{2} - \frac{\theta^2}{24}$，既不除零又把截断误差压到机器精度以下。

### 2. 对数映射 $\log(R)$ 与数值奇异保护

如果已知一个旋转矩阵 $R \in \mathrm{SO}(3)$，如何求回对应的旋转矢量 $\phi = \log(R)^\vee \in \mathbb{R}^3$？利用罗德里格斯公式的两个基本矩阵特征（迹和反对称部分）即可求解：

1. **取迹求转角 $\theta$**：矩阵的迹 $\mathrm{tr}(\cdot)$ 具有线性性。注意到反对称矩阵对角线全零，所以 $\mathrm{tr}([\hat{\phi}]_\times) = 0$；而 $\mathrm{tr}([\hat{\phi}]_\times^2) = \mathrm{tr}(\hat{\phi}\hat{\phi}^\top - I_3) = \|\hat{\phi}\|_2^2 - 3 = 1 - 3 = -2$。因此：
   $$
   \mathrm{tr}(R) = \mathrm{tr}(I_3) + \sin\theta\cdot 0 + (1-\cos\theta)\cdot(-2) = 1 + 2\cos\theta
   $$
   移项得到 $\theta = \arccos\!\left(\mathrm{clip}\!\left(\frac{\mathrm{tr}(R) - 1}{2}, -1, 1\right)\right) \in [0, \pi]$（加上限幅防止浮点舍入算出 $1.0000000002$ 导致 `acos` 返回 `NaN`）。
2. **取反对称差求轴向 $\hat{\phi}$**：将 $R$ 与其转置 $R^\top$ 相减。由于 $I_3$ 和 $[\hat{\phi}]_\times^2$ 都是对称矩阵（$A^\top = A$），相减时全部消去；只有 $[\hat{\phi}]_\times$ 是反对称的（$A^\top = -A$），相减后加倍：
   $$
   R - R^\top = 2\sin\theta\,[\hat{\phi}]_\times \implies \phi = \theta\,\hat{\phi} = \frac{\theta}{2\sin\theta}(R - R^\top)^\vee
   $$

工程实现中需要处理两个数值奇异端点：
- **$\theta \to 0$（小角度）**：$\sin\theta \to 0$，把 $\frac{\theta}{2\sin\theta}$ 换成泰勒展开 $\frac{1}{2}\big(1 + \frac{\theta^2}{6}\big)$，平稳过渡到零向量。
- **$\theta \to \pi$（翻转接近 $180^\circ$）**：此时 $\sin\theta$ 再次趋近于零，$R - R^\top$ 也接近零矩阵，上述公式会导致旋转轴被舍入误差淹没。此时需退回罗德里格斯公式本身，代入 $\theta = \pi$（$\sin\pi = 0, \cos\pi = -1$），得到：
  $$
  R = I_3 + 2[\hat{\phi}]_\times^2 = 2\hat{\phi}\hat{\phi}^\top - I_3 \implies \hat{\phi}\hat{\phi}^\top = \frac{R + I_3}{2}
  $$
  该矩阵的三列分别为 $\hat{\phi}_x\hat{\phi}, \hat{\phi}_y\hat{\phi}, \hat{\phi}_z\hat{\phi}$，即每一列均平行于转轴 $\hat{\phi}$。工程上只需选取 $(R + I_3)$ 中模长最大的一列（确保分母不为零）进行单位化，即可得到转轴 $\hat{\phi}$（若需保证 $\theta \in [0,\pi]$ 下的符号连续性，可根据非零分量的乘积符号校验正负），再乘以 $\theta$。

  例如，对于绕 $y$ 轴旋转 $180^\circ$ 的矩阵 $R = \mathrm{diag}(-1, 1, -1)$，先算 $R - R^\top = 0$（常规公式在此处失效），再计算 $\frac{R + I_3}{2} = \mathrm{diag}(0, 1, 0)$。第一列和第三列均为零，第二列 $[0, 1, 0]^\top$ 模长最大，单位化后得到转轴 $\hat{\phi} = [0, 1, 0]^\top$，乘以 $\theta = \pi$ 即还原出 $\phi = [0, \pi, 0]^\top$。

  从几何上看，全体长度不超过 $\pi$ 的旋转矢量 $\phi$ 在三维空间里刚好填满一个**半径为 $\pi$ 的实心球**。球心对应单位阵 $I_3$（零旋转）；而当旋转角逼近球面边界 $\theta = \pi$ 时，朝相反方向转 $180^\circ$ 的 $\pi \hat{\phi}$ 和 $-\pi \hat{\phi}$ 在物理上对应同一个姿态。所以 $\log(R)$ 总是在这个实心球内部挑选“转角最小”的那条最短测地线路径（$\theta \in [0, \pi]$），这也是跨过 $180^\circ$ 时旋转矢量会出现符号对跖跳变、而我们在第 2.3 节避免直接用全局 $\phi$ 做增量优化的几何根源。

---

## 三、引入平移：$\mathrm{SE}(3)$ 的矩阵指数与螺旋线直觉

真实的载体既有朝向也有位置。把旋转 $R \in \mathrm{SO}(3)$ 与平移向量 $t \in \mathbb{R}^3$ 装进一个 $4\times 4$ 齐次变换矩阵，构成**三维欧氏群 $\mathrm{SE}(3)$**（Special Euclidean Group）：

$$
T = \begin{bmatrix} R & t \\ 0_{1\times 3} & 1 \end{bmatrix} \in \mathrm{SE}(3) \subset \mathbb{R}^{4\times 4}
$$

对应的六维切空间向量称为**旋量（Twist）** $\xi \in \mathbb{R}^6$。需要特别提醒一下符号顺序：遵循主流李群工具规范（Solà 等，2018），本书统一把平移部分 $\rho \in \mathbb{R}^3$ 排在前三维、旋转部分 $\phi \in \mathbb{R}^3$ 排在后三维，即 $\xi = \begin{bmatrix} \rho \\ \phi \end{bmatrix} \in \mathbb{R}^6$（部分文献与代码库会把 $\phi$ 放前、$\rho$ 放后，写接口前务必核对顺序）。它的 $4\times 4$ 李代数矩阵定义（记作 $\mathfrak{se}(3)$）为：

$$
\xi^\wedge \triangleq \begin{bmatrix} [\phi]_\times & \rho \\ 0_{1\times 3} & 0 \end{bmatrix} \in \mathbb{R}^{4\times 4}
$$

注意右下角为 $0$ 而非 $1$，因为对齐次变换的恒等约束 $T(0) = I_4$ 求导时，常数 $1$ 的导数为 $0$。下面将 $\xi^\wedge$ 代入矩阵指数 $\exp(\xi^\wedge) = I_4 + \sum_{k=1}^\infty \frac{1}{k!}(\xi^\wedge)^k$，检验右上角的平移向量 $t$ 是否等于 $\rho$。

答案是否定的。我们先写出 $(\xi^\wedge)^k$ 的前几项以观察规律：

$$
(\xi^\wedge)^2 = \begin{bmatrix} [\phi]_\times & \rho \\ 0^\top & 0 \end{bmatrix}\begin{bmatrix} [\phi]_\times & \rho \\ 0^\top & 0 \end{bmatrix} = \begin{bmatrix} [\phi]_\times^2 & [\phi]_\times \rho \\ 0^\top & 0 \end{bmatrix}, \qquad
(\xi^\wedge)^3 = \begin{bmatrix} [\phi]_\times^2 & [\phi]_\times\rho \\ 0^\top & 0 \end{bmatrix}\begin{bmatrix} [\phi]_\times & \rho \\ 0^\top & 0 \end{bmatrix} = \begin{bmatrix} [\phi]_\times^3 & [\phi]_\times^2 \rho \\ 0^\top & 0 \end{bmatrix}
$$

归纳出一般通项（$k \ge 1$）：$(\xi^\wedge)^k$ 的左上角是 $[\phi]_\times^k$，右上角是 $[\phi]_\times^{k-1} \rho$，最底下一行恒为零。将无穷级数展开，最底下一行由 $I_4$ 贡献出一个 $1$，上面两块分别求和：

$$
\exp(\xi^\wedge) = \begin{bmatrix}
\sum_{k=0}^{\infty}\frac{1}{k!}[\phi]_\times^k & \left(\sum_{k=0}^{\infty}\frac{1}{(k+1)!}[\phi]_\times^k\right)\rho \\[8pt]
0_{1\times 3} & 1
\end{bmatrix}
= \begin{bmatrix} \exp([\phi]_\times) & J_l(\phi)\,\rho \\ 0_{1\times 3} & 1 \end{bmatrix}
$$

右上角出现的那个 $3\times 3$ 系数矩阵 $J_l(\phi) \triangleq \sum_{k=0}^\infty \frac{1}{(k+1)!}[\phi]_\times^k$ 叫做**$\mathrm{SO}(3)$ 的左雅可比矩阵（Left Jacobian）**。把 $[\hat{\phi}]_\times^3 = -[\hat{\phi}]_\times$ 周期律再代入一次对它求和：
- 一次项与高次奇数项之和：$\left(\frac{1}{2!} - \frac{\theta^2}{4!} + \frac{\theta^4}{6!} - \cdots\right) \theta [\hat{\phi}]_\times = \frac{1-\cos\theta}{\theta^2}[\phi]_\times$；
- 二次项与高次偶数项之和：$\left(\frac{1}{3!} - \frac{\theta^2}{5!} + \frac{\theta^4}{7!} - \cdots\right) \theta^2 [\hat{\phi}]_\times^2 = \frac{\theta-\sin\theta}{\theta^3}[\phi]_\times^2$；

合并即得解析闭式（小角度 $\theta\to 0$ 时，使用泰勒近似 $J_l(\phi) \approx I_3 + \frac{1}{2}[\phi]_\times + \frac{1}{6}[\phi]_\times^2$）：

$$
J_l(\phi) = I_3 + \frac{1-\cos\theta}{\theta^2}[\phi]_\times + \frac{\theta-\sin\theta}{\theta^3}[\phi]_\times^2 \in \mathbb{R}^{3\times 3}
$$

为什么平移 $t$ 不等于 $\rho$，而是受到 $J_l(\phi)$ 的作用？这一结果有明确的物理含义：设想一辆小车以恒定偏航角速度 $\omega = [0, 0, \theta]^\top$ 和恒定机体系前向线速度 $\rho = [L, 0, 0]^\top$ 行驶 $1$ 秒。按直线计算里程为 $L$，但小车实际沿半径为 $L/\theta$ 的圆弧运动。将 $J_l([0,0,\theta]^\top)$ 左乘 $[L, 0, 0]^\top$，得到终点在起步坐标系中的位置恰好为 $\big[\frac{L}{\theta}\sin\theta,\; \frac{L}{\theta}(1-\cos\theta),\; 0\big]^\top$，这正是圆弧弦终点的三维坐标。$J_l(\phi)$ 的作用正是将“边旋转边前进”的螺旋运动精确积分为起点到终点的弦向位移。

相应地，从给定的 $T = (R, t) \in \mathrm{SE}(3)$ 求对数映射 $\log(T)^\vee = \xi = [\rho^\top, \phi^\top]^\top$，只需要先用 $\mathrm{SO}(3)$ 对数映射算出 $\phi = \log(R)^\vee$，再把平移用左雅可比的逆矩阵解回去：$\rho = J_l(\phi)^{-1} t$，其中：

$$
J_l(\phi)^{-1} = I_3 - \frac{1}{2}[\phi]_\times + \left(\frac{1}{\theta^2} - \frac{1+\cos\theta}{2\theta\sin\theta}\right)[\phi]_\times^2
$$

实际编写 $J_l(\phi)$ 与 $J_l(\phi)^{-1}$ 时，同样要给 $\theta \to 0$ 留好保护分支：把三角函数按泰勒级数展开约去分母上的 $\theta^2$ 与 $\theta^3$，当 $\theta < 10^{-6}$ 时，$J_l(\phi)^{-1}$ 的二次项系数 $\frac{1}{\theta^2} - \frac{1+\cos\theta}{2\theta\sin\theta}$ 会平稳收敛到 $\frac{1}{12}$，所以直接写成 $J_l(\phi)^{-1} \approx I_3 - \frac{1}{2}[\phi]_\times + \frac{1}{12}[\phi]_\times^2$，避免浮点下溢引起的数值抖动。

最后核对 $\mathrm{SE}(3)$ 的矩阵乘法与逆矩阵规则——它们将在后面构造传感器残差时频繁出现。给定连续两段位姿变换 $T_{AB} = (R_{AB}, t_{AB})$ 和 $T_{BC} = (R_{BC}, t_{BC})$，直接按 $4\times 4$ 分块矩阵相乘，合成位姿为 $T_{AC} = T_{AB} T_{BC} = (R_{AB} R_{BC},\; R_{AB} t_{BC} + t_{AB})$；而求逆变换 $T_{BA} = T_{AB}^{-1}$ 时，不能直接将平移取反写成 $(-R_{AB}^\top, -t_{AB})$。由 $T_{AB}^{-1} T_{AB} = I_4$ 验算可知，必须先逆转再减去平移在局部系里的投影：

$$
T_{AB}^{-1} = \begin{bmatrix} R_{AB}^\top & -R_{AB}^\top t_{AB} \\ 0_{1\times 3} & 1 \end{bmatrix}
$$

顺着这组乘法与求逆规则，即可直接对应回 1.1 节中激光点经外参进入世界系、相机将世界点反投影回相机系的变换公式。同时也可以看到为什么 $\mathrm{SE}(3)$ 在群乘法意义下并不是简单的“旋转与平移各算各的直积 $\mathrm{SO}(3)\times\mathbb{R}^3$”：因为每一次连续变换 $T_{AB} T_{BC}$ 的平移里都混进了前一步的旋转矩阵 $R_{AB} t_{BC}$，旋转和平移在群上天然耦合在一起，这正是矩阵指数里必须乘上左雅可比 $J_l(\phi)$ 的深层原因。

最后总结本节的几何结构：在刚体运动学里，切空间向量 $\xi = [\rho^\top, \phi^\top]^\top$ 刻画的是“沿着固定局部速度与角速度运动一秒”所代表的**瞬时螺旋生成器**；通过 $\exp(\xi^\wedge)$ 积分出来的 $T = (R, t)$，左上角 $R = \exp([\phi]_\times)$ 严格满足 $R^\top R = I_3$ 与 $\det(R) = +1$，右上角 $t = J_l(\phi)\rho$ 自动补偿了转动导致的路径弯曲，底行 $[0,0,0,1]$ 确保齐次变换在乘法下始终封闭。

至此，本节完成了从切空间到 $\mathrm{SO}(3)$ 与 $\mathrm{SE}(3)$ 流形的指数映射、对数映射以及左雅可比 $J_l(\phi)$ 的推导。下一节将在此基础上讨论李群上的微扰 $\exp(\delta\phi^\wedge)$ 与求导，推导左右扰动模型、伴随矩阵与右雅可比 $J_r(\phi)$。

> 导航： [上一节：2.1 为什么三维旋转不能直接相加](./01_why_rotations_cannot_be_added.md) | [全书目录](../../README.md) | [下一节：2.3 流形微积分：左右扰动、伴随与右雅可比](./03_perturbation_and_right_jacobian.md)
