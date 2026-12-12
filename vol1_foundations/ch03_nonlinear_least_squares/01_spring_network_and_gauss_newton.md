> 导航： [上一节：2.5 统一观测函数](../ch02_kinematics_and_lie_algebra/05_unified_observations.md) | [全书目录](../../README.md) | [下一节：3.2 信息矩阵、特征值与几何退化](./02_information_matrix_and_degeneracy.md)

# 3.1 弹簧网络直觉：高斯-牛顿法与 LM 阻尼逐步推导

在第二章里，我们已经学会了用旋转矩阵 $R_i \in \mathrm{SO}(3)$ 与平移向量 $p_i \in \mathbb{R}^3$ 组成刚体位姿 $X_i = T_{WI_i} = (R_i, p_i) \in \mathrm{SE}(3)$，也掌握了用切空间微小扰动 $\delta\xi = [\delta\phi^\top, \delta p^\top]^\top \in \mathbb{R}^6$ 和流形广义加减 $\boxplus, \boxminus$ 来处理旋转矩阵的正交约束。

本节要回答的问题是：激光雷达扫回两千个点，每个点都给出一条几何误差——按当前猜测的位姿 $X_i$ 把它投到地图 $\mathcal{M}$ 里，它和最近的墙面还差一段距离 $r_{ik}(\mathcal{X}, \mathcal{M})$。面对成百上千条相互牵制、甚至彼此矛盾的几何误差，求解器如何一步一步把状态 $\mathcal{X}$ 推向平衡位置？

如果直接从“目标函数、泰勒展开、法方程”讲起，容易留下几个疑问：为什么高斯-牛顿法的二阶海森矩阵里少了一项，为什么步长过大会发散，阻尼系数 $\lambda$ 到底在阻尼什么。本节先从一个物理模型——房间里的一张弹簧网——开始，再逐步引入符号。

---

## 一、把 SLAM 问题看成一张弹簧网

第一步是建立模型：把状态、观测和噪声分别对应到弹簧网中的积木、弹簧和刚度。

设想一架无人机刚进入一条走廊。在某一个时刻，状态估计器手里有两组待定的参数：当前帧或若干历史帧的位姿集合 $\mathcal{X}$，以及地图参数 $\mathcal{M}$（比如特征点坐标或平面方程）。为聚焦核心机制，我们先把所有待优化的流形状态统一打包记为抽象状态变量 $x$，其对应的切空间自由度维数为 $n$（例如单个位姿时 $n=6$，18 维惯性状态时 $n=18$）。

每一条传感器观测——无论是激光雷达的一个点到平面距离，还是轮式里程计给出的一段位移约束——都对应一个向量残差（residual）：

$$
r_k(x) \in \mathbb{R}^{d_k}, \qquad k = 1, 2, \dots, K.
$$

例如，点到面约束的残差是标量（$d_k=1$），点到点约束的残差是三维向量（$d_k=3$）。把第 $k$ 条残差对应的传感器噪声协方差记为 $\Sigma_k \in \mathbb{R}^{d_k \times d_k}$（对称正定），定义信息权重矩阵 $W_k = \Sigma_k^{-1}$。

现在搭一个物理模型：**把待求状态 $x$ 看成悬浮在三维空间里的刚性积木块，把每一条观测 $r_k(x)$ 看成一根连接积木块与地图锚点的理想弹簧。**

1. 残差 $r_k(x)$ 对应弹簧的形变量。当预测结果和真实观测完全吻合时，弹簧处于自然原长，$r_k(x) = 0$；位姿猜偏了，弹簧被拉长或压缩，$r_k(x) \ne 0$。
2. 权重 $W_k = \Sigma_k^{-1}$ 对应弹簧的劲度系数（刚度）。高精度传感器（噪声方差 $\Sigma_k$ 很小）对应一根粗硬的钢弹簧，$W_k$ 很大，错开一毫米就会产生很大的回弹力；粗略估计（$\Sigma_k$ 很大）对应一根松弛的橡皮筋，$W_k$ 很小，对积木块的拉动有限。
3. 马氏距离平方对应单根弹簧的弹性势能。回忆中学物理公式 $E = \frac{1}{2} k (\Delta l)^2$；当残差是多维向量且各方向噪声大小不同时，这根多维弹簧存储的弹性势能是：

$$
E_k(x) = \frac{1}{2}\, r_k(x)^\top \Sigma_k^{-1} r_k(x) = \frac{1}{2}\, \|r_k(x)\|_{\Sigma_k}^2.
$$

把全部 $K$ 根弹簧的势能加起来（暂取标准二次代价 $\rho(s)=s$ 且权重系数 $w_k=1$），全局最大后验（MAP）最小二乘问题 $\min_{\mathcal{X},\mathcal{M}} \sum w_{ik}\rho(\|r_{ik}\|_{\Sigma_{ik}}^2)$ 就有了清晰的物理意义——**松开手，让整张弹簧网自己弛豫到总弹性势能最小、所有弹簧拉力互相抵消的静态平衡点**：

$$
\min_{x}\; F(x) = \frac{1}{2} \sum_{k=1}^{K} r_k(x)^\top W_k\, r_k(x) = \frac{1}{2}\, r(x)^\top W\, r(x).
\tag{3.1}
$$

在后半个等号里，我们把所有残差纵向叠成一个总残差列向量 $r(x) = [r_1^\top, r_2^\top, \dots, r_K^\top]^\top \in \mathbb{R}^m$（总观测标量维数 $m = \sum_k d_k$），把各条弹簧的刚度块沿对角线排成一个分块对角矩阵 $W = \operatorname{diag}(W_1, \dots, W_K) \in \mathbb{R}^{m \times m}$。这种紧凑记法便于后续的矩阵推导。

至此，求解问题被表述为寻找弹簧网势能 (3.1) 的最小点。接下来说明为什么这个最小点不能一步求出。

---

## 二、为什么不能一步求解，而需要迭代线性化

式 (3.1) 给出了要最小化的目标。本小节回答：能否像解线性方程组那样一步求出最小点？如果不能，退而求其次的做法是什么？

如果每根弹簧都严格遵循胡克定律，即 $r(x)$ 是关于 $x$ 的线性函数 $r(x) = J x + b$，问题就很简单：总势能 $F(x)$ 是一个开口向上的二次碗，求导令其为零，解一次线性方程组就能得到碗底。

但在三维世界里，**几乎所有几何残差都是非线性的**。以最常见的激光点到面残差为例：把雷达局部系点 ${}^L p_k \in \mathbb{R}^3$ 变换到世界系平面（法向为 $n_k$、过参考点 $q_k$），残差写成：

$$
r_k(X) = n_k^\top \bigl( R\, {}^L p_k + p - q_k \bigr) \in \mathbb{R}.
$$

这里的 $R \in \mathrm{SO}(3)$ 内部包含正弦和余弦函数，而且状态 $X$ 不在欧氏空间里——两个旋转矩阵不能直接相加再除以二。也就是说，弹簧长度随积木转动按三角函数变化，积木的活动“滑轨”本身也是弯曲的流形。因此我们无法一次算出全局碗底的位置，只能采用局部试探策略：

站在当前猜测状态 $\hat{x}$ 处，沿切空间试探性地迈出一步微小的步长 $\delta x \in \mathbb{R}^n$，到达新状态 $\hat{x} \boxplus \delta x$。对于刚体位姿 $X=(R,p)$，这一步流形加法具体定义为右扰动：

$$
\hat{X} \boxplus \delta\xi = \bigl(\hat{R}\exp([\delta\phi]_\times),\; \hat{p} + \delta p\bigr), \qquad \delta\xi = \begin{bmatrix}\delta\phi \\ \delta p\end{bmatrix} \in \mathbb{R}^6.
\tag{3.2}
$$

只要这一步 $\delta x$ 足够小，弯曲的弹簧在当前点附近看起来就像一根直的线性弹簧。这就是一阶泰勒展开的几何含义：

$$
r(\hat{x} \boxplus \delta x) \approx r(\hat{x}) + J(\hat{x})\,\delta x,
\qquad
J(\hat{x}) \triangleq \left.\frac{\partial\, r(\hat{x} \boxplus \delta x)}{\partial\, \delta x}\right|_{\delta x = 0} \in \mathbb{R}^{m \times n}.
\tag{3.3}
$$

这里需要注意维度：$r(\hat{x})$ 是 $m \times 1$ 的残差向量，$\delta x$ 是 $n \times 1$ 的切空间步长，雅可比矩阵 $J \in \mathbb{R}^{m \times n}$ 的第 $k$ 行块衡量的是：沿状态第 $j$ 个切空间方向挪动单位距离时，第 $k$ 根弹簧伸长或缩短多少。

作为练习，可以把 $r_k(X)$ 按式 (3.2) 展开，并利用 $\exp([\delta\phi]_\times)\approx I + [\delta\phi]_\times$ 与 $a \times b = -[b]_\times a$，得到单点平面残差的雅可比为 $[({}^L p_k \times \hat{R}^\top n_k)^\top,\; n_k^\top] \in \mathbb{R}^{1\times 6}$。

本小节得到了局部线性模型 (3.3)。下面把它代回势能 (3.1)，推出每一步应当怎样走。

---

## 三、从势能最小化推出高斯-牛顿法方程

现在把近似表达式 (3.3) 代回总势能公式 (3.1)。把当前点 $\hat{x}$ 处记作 $r = r(\hat{x})$、$J = J(\hat{x})$，局部近似势能 $\tilde{F}(\delta x)$ 就成为关于欧氏向量 $\delta x \in \mathbb{R}^n$ 的二次多项式：

$$
\begin{aligned}
F(\hat{x} \boxplus \delta x) \approx \tilde{F}(\delta x)
&= \frac{1}{2}\, (r + J\delta x)^\top W (r + J\delta x) \\
&= \frac{1}{2}\, \bigl(r^\top W r + r^\top W J\delta x + \delta x^\top J^\top W r + \delta x^\top J^\top W J\delta x\bigr).
\end{aligned}
$$

注意到 $W = W^\top$ 是对称矩阵，中间两项互为转置且都是 $1\times 1$ 标量，因此 $\delta x^\top J^\top W r = r^\top W J\delta x$，合并后化简为：

$$
\tilde{F}(\delta x) = \frac{1}{2}\, r^\top W r + \bigl(J^\top W r\bigr)^\top \delta x + \frac{1}{2}\, \delta x^\top \bigl(J^\top W J\bigr) \delta x.
\tag{3.4}
$$

为了找到让这个局部二次碗达到最低点的最优步长 $\delta x^*$，我们对 $\tilde{F}(\delta x)$ 关于向量 $\delta x$ 求导并令梯度为零。利用矩阵求导基本法则 $\frac{\partial (a^\top \delta x)}{\partial \delta x} = a$ 与 $\frac{\partial (\frac{1}{2}\delta x^\top H \delta x)}{\partial \delta x} = H \delta x$（当 $H=H^\top$ 时）：

$$
\frac{\partial \tilde{F}(\delta x)}{\partial \delta x} = J^\top W r + (J^\top W J)\,\delta x = 0.
$$

移项整理，就得到贯穿全书的**高斯-牛顿（Gauss-Newton, GN）法方程**：

$$
H\, \delta x = -g,
\qquad
\text{其中 } H \triangleq J^\top W J \in \mathbb{R}^{n \times n},\quad g \triangleq J^\top W r \in \mathbb{R}^{n}.
\tag{3.5}
$$

(3.5) 式两边各有对应的物理含义：
- 右端项 $-g = -J^\top W r$ 是所有弹簧通过雅可比“杠杆臂”汇聚到积木块上的合外力（与合力矩）。每一根弹簧的内部拉力是 $-W_k r_k$，经杠杆矩阵 $J_k^\top$ 折算到状态的各个自由度上再累加，驱动积木移动。
- 左端项 $H = J^\top W J$ 是系统在当前位姿下表现出的**等效总刚度矩阵（信息矩阵）**。刚度越大，同样的合外力推出的位移 $\delta x$ 越小；下一节将分解 $H$ 的特征值，分析走廊退化的成因。

算出一组 $\delta x$ 后，在流形上更新当前估计：

$$
\hat{x} \leftarrow \hat{x} \boxplus \delta x.
$$

然后在新的 $\hat{x}$ 处重新计算残差 $r(\hat{x})$ 和雅可比 $J(\hat{x})$（如果使用点云最近邻，通常还会重新寻找一遍对应关系），再解一次 (3.5) 式。如此反复，直到步长 $\|\delta x\|$ 或势能下降量小到可以忽略为止。

这样就得到了高斯-牛顿法的完整迭代。下面考察它在推导中省略了什么，以及这种省略在什么条件下会导致发散。

---

## 四、高斯-牛顿法省略了什么，在什么情况下会发散

与经典的牛顿法对比，可以看到一个关键差别。对原目标函数 $F(x)$ 做严格的二阶泰勒展开，真实的二阶导数（精确海森矩阵 $\nabla^2 F$）由两项组成：

$$
\nabla^2 F(\hat{x}) = \underbrace{J^\top W J}_{H_{\mathrm{GN}}} \;+\; \underbrace{\sum_{k=1}^K \sum_{j=1}^{d_k} \bigl(W_k r_k\bigr)_j \, \nabla^2 r_{k,j}(\hat{x})}_{\text{被高斯-牛顿忽略的残差二阶项}}.
$$

高斯-牛顿法舍去第二项，理由有两个：
1. 计算代价高。如果状态有上千维，计算每条残差的二阶张量 $\nabla^2 r_{k,j}$ 代价很高，而且这些二阶项可能让海森矩阵失去半正定性（出现负特征值，使解出的步长朝上坡方向而不是下坡方向）；而 $H_{\mathrm{GN}} = J^\top W J$ 只要权重 $W \succ 0$，就一定是对称半正定的，计算也只需一阶雅可比。
2. 靠近真值时第二项接近零。当模型正确且接近最优解时，绝大多数内点残差 $r_k \approx 0$，或者正负噪声相互抵消，于是乘在二阶导前面的系数 $(W_k r_k)_j$ 接近于零。

然而，**工程中的风险出现在离真值还比较远，或者几何约束很弱的时候**。两种常见的失败情形如下：
- 情形一（大初值误差 + 强非线性）：比如两帧点云初始航向偏了 $15^\circ$，此时残差 $r_k$ 很大，二阶项 $\sum (W_k r_k)\nabla^2 r_k$ 不可忽略。一阶近似的切线把碗底预测到很远的位置，高斯-牛顿法迈出一个很大的 $\delta x$，把状态推离最优解，越迭代势能越高。
- 情形二（通道退化导致矩阵接近奇异）：如果机器人位于长直走廊中，沿走廊轴向没有墙面约束，对应的 $J$ 有一列接近零，导致 $H = J^\top W J$ 接近奇异（不可逆，或条件数达到 $10^{12}$）。此时求解 $H\delta x = -g$ 相当于用一个接近零的刚度去除梯度中的微小噪声，会算出沿走廊方向上百米的步长，迭代随即发散。

两种情形的共同点是：步长超出了线性近似可信的范围，或者落在了刚度接近零的方向上。下面的 LM 方法针对的正是这两点。

---

## 五、LM 阻尼与置信域：如何限制步长

针对步长过大和退化方向步长失控这两个问题，1944 年 Levenberg 与 1963 年 Marquardt 给出了一个简单而有效的办法：既然担心步长超出一阶线性近似的可靠范围（**置信域**，Trust Region），就在弹簧网的每一个自由度上额外加一根把积木拉回原位的“虚拟地锚弹簧”，刚度为 $\lambda D$。

于是，我们在局部二次近似目标 (3.4) 上加上一个惩罚步长过大的阻尼项 $\frac{1}{2}\lambda\,\delta x^\top D\,\delta x$（其中 $\lambda > 0$ 为阻尼因子，矩阵 $D$ 通常取单位阵 $I_n$ 或取 $H$ 对角元组成的尺度阵 $\operatorname{diag}(H)$（若有零对角元，需加正下限），用于消除旋转弧度与平移米之间的量纲差异）。求导令零后，法方程变为 **Levenberg-Marquardt（LM）阻尼方程**：

$$
\bigl(H + \lambda D\bigr)\,\delta x = -g.
\tag{3.6}
$$

这一项 $+\lambda D$ 带来两个效果：
1. 保证正定。只要 $D \succ 0$ 且 $\lambda > 0$，即使原信息矩阵 $H$ 有多个零特征值（严重几何退化），$H + \lambda D$ 也一定严格正定、可逆。退化方向上的 $\delta x$ 被地锚弹簧 $\lambda D$ 拉向零，不会失控。
2. 在两种方法之间平滑过渡：
   - 当 $\lambda \to 0$ 时，若 $H$ 正定，地锚撤掉后得到高斯-牛顿步。在解处残差为零、雅可比满列秩且足够光滑时才有通常的局部二阶收敛保证；
   - 当 $\lambda \to \infty$ 时，$H$ 相对于 $\lambda D$ 可以忽略，解变成 $\delta x \approx -\frac{1}{\lambda} D^{-1} g$，即沿预条件负梯度迈出短步。$D=I$ 时得到通常的**最速下降方向**。

每一步的 $\lambda$ 应取多大？固定一个常数并不合适，需要比较“实际下降量”与“线性模型预测的下降量”是否一致。这就引出 LM 算法的核心量——**增益比（置信域缩放因子）$\rho_{\text{gain}}$**：

$$
\rho_{\text{gain}} = \frac{F(\hat{x}) - F(\hat{x} \boxplus \delta x)}{\tilde{F}(0) - \tilde{F}(\delta x)}.
\tag{3.7}
$$

分母 $\tilde{F}(0) - \tilde{F}(\delta x)$ 是线性弹簧模型预测的势能下降量。利用式 (3.4) 和法方程 $(H+\lambda D)\delta x = -g$，当 $D$ 正定、步长非零时，分母可化为以下正值：

$$
\tilde{F}(0) - \tilde{F}(\delta x) = -g^\top \delta x - \frac{1}{2}\delta x^\top H \delta x = \frac{1}{2}\delta x^\top \bigl(\lambda D \delta x - g\bigr) > 0.
$$

分子 $F(\hat{x}) - F(\hat{x}\boxplus \delta x)$ 则是迈出这一步后、用真实的非线性残差重新计算得到的实际势能下降量。比较两者，求解器按如下规则决策：
- 若 $\rho_{\text{gain}} > 0$（最好接近 $1$，比如 $>0.25$）：说明一阶线性近似在当前步长范围内可靠，势能确实按模型预测下降。此时接受这次更新 $\hat{x} \leftarrow \hat{x}\boxplus\delta x$，并根据增益比调整阻尼 $\lambda$（如 $\lambda \leftarrow \lambda \cdot \max(\frac{1}{3}, 1-(2\rho_{\text{gain}}-1)^3)$ ）。这条规则在增益比大于 $0.5$ 时减小阻尼，小于 $0.5$ 时增大阻尼。
- 若 $\rho_{\text{gain}} \le 0$：说明线性模型的预测与实际不符——真实的非线性函数在这个方向上已经上翘，迈过去后总势能反而上升。此时拒绝更新，保持 $\hat{x}$ 不变，同时增大阻尼 $\lambda$（如 $\lambda \leftarrow 2\lambda$ 并成倍放大惩罚），收缩置信域半径，用更短、更接近梯度方向的试探步再试一次。

到这里，非线性最小二乘求解器的完整流程已经走通：用弹簧网建立势能目标，在流形切空间做泰勒展开推导出 $H\delta x = -g$，再用 $\lambda D$ 与 $\rho_{\text{gain}}$ 控制非线性发散与奇异解。下一节将分析信息矩阵 $H = J^\top W J$ 本身，说明它的特征值与特征向量如何揭示“走廊退化”，以及如何借助它做变量消元。

> 导航： [上一节：2.5 统一观测函数](../ch02_kinematics_and_lie_algebra/05_unified_observations.md) | [全书目录](../../README.md) | [下一节：3.2 信息矩阵、特征值与几何退化](./02_information_matrix_and_degeneracy.md)
