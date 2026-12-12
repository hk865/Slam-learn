> 导航： [上一节：2.2 李代数与罗德里格斯公式](./02_exp_log_and_rodrigues.md) | [全书目录](../../README.md) | [下一节：2.4 刚体与 IMU 连续时间运动学](./04_imu_kinematics_and_state_manifold.md)

# 2.3 流形微积分：左右扰动、伴随矩阵与右雅可比 Jr

上一节通过指数映射 $\exp$ 与对数映射 $\log$ 建立了切空间旋转向量 $\phi$ 与旋转矩阵 $R = \exp([\phi]_\times)$ 之间的双向转换。在优化求解中，需要在当前旋转估计 $R$ 的切空间内施加小增量 $\delta\phi \in \mathbb{R}^3$，并计算激光残差 $r(R) = Rp - q$ 对 $\delta\phi$ 的雅可比矩阵 $J$。

由于矩阵乘法不满足交换律（$AB \neq BA$），$\exp([\phi]_\times)\exp([\delta\phi]_\times)$ 并不等于 $\exp([\phi+\delta\phi]_\times)$。本节沿着 Solà 等人（2018）建立的微李群微积分体系，回答切空间增量如何映射到群上的扰动，并推导左右扰动模型、伴随矩阵与右雅可比。

---

## 一、非对易的代价：BCH 近似与广义加减 $\boxplus, \boxminus$

以指向 $x$ 轴的粉笔 $v = [1, 0, 0]^\top$ 做个直观实验：
- **顺序 A**：先绕 $x$ 轴转 $90^\circ$（粉笔就在 $x$ 轴上，转完依然指着 $[1, 0, 0]^\top$），再绕 $z$ 轴转 $90^\circ$（粉笔被扫向 $y$ 轴，停在 $[0, 1, 0]^\top$）；
- **顺序 B**：先绕 $z$ 轴转 $90^\circ$（粉笔转到 $y$ 轴 $[0, 1, 0]^\top$），再绕 $x$ 轴转 $90^\circ$（绕 $x$ 轴把 $y$ 轴立起来，粉笔停在了 $z$ 轴 $[0, 0, 1]^\top$）。

两次旋转的角度相同，仅交换先后顺序，结果却相差 $90^\circ$。这种“先后顺序不可互换”的性质称为**非对易性**。因此，两个指数矩阵相乘时，不能像实数指数那样写成 $e^a e^b = e^{a+b}$：

$$
\exp([\phi_1]_\times)\,\exp([\phi_2]_\times) \neq \exp([\phi_1 + \phi_2]_\times)
$$

一般地，Baker–Campbell–Hausdorff（BCH）公式把两个指数矩阵乘积的对数展开成了一串嵌套的矩阵交换子（李括号 $[A, B] = AB - BA$，而在 $\mathfrak{so}(3)$ 里刚好 $[[\phi_1]_\times, [\phi_2]_\times] = [[\phi_1]_\times \phi_2]_\times$）：

$$
\log\!\Big(\exp([\phi_1]_\times)\exp([\phi_2]_\times)\Big)^\vee
= \phi_1 + \phi_2 + \frac{1}{2}[\phi_1]_\times \phi_2 + \frac{1}{12}[\phi_1]_\times^2 \phi_2 + \frac{1}{12}[\phi_2]_\times^2 \phi_1 + \cdots
$$

交叉项 $\frac{1}{2}\phi_1 \times \phi_2$ 表明，只要两根旋转轴不平行，连续两次旋转就会产生第三个方向的分量。

当其中一个增量非常小（比如 $\phi_2 = \delta\phi$ 是优化步长里的微扰，$\|\delta\phi\| \ll 1$，只保留 $\delta\phi$ 的一阶线性项、把 $\delta\phi^2$ 及更高阶全部丢掉）时，把上面围绕 $\phi$ 展开的无穷级数按线性系数合并，刚好缩成**右雅可比 $J_r(\phi)$ 与左雅可比 $J_l(\phi)$**（其中 $J_r(\phi) \triangleq J_l(-\phi)$，后面立刻给出闭式）：

$$
\log\!\Big(\exp([\phi]_\times)\exp([\delta\phi]_\times)\Big)^\vee \approx \phi + J_r^{-1}(\phi)\,\delta\phi
$$

将等式两边调换方向，其几何含义如下：如果在李代数坐标 $\phi$ 上直接加一个向量 $\delta\phi$，映射回弯曲的 $\mathrm{SO}(3)$ 曲面时，等价于在原矩阵 $R = \exp([\phi]_\times)$ 上乘以一个被 $J_r(\phi)$（右乘）或 $J_l(\phi)$（左乘）“扭弯矫正过”的小旋转：

$$
\exp([\phi + \delta\phi]_\times) \approx \exp([\phi]_\times)\,\exp\!\big([J_r(\phi)\,\delta\phi]_\times\big) \approx \exp\!\big([J_l(\phi)\,\delta\phi]_\times\big)\,\exp([\phi]_\times)
$$

为了不依赖特定的全局坐标参数化，工程上通常绕开“全局 $\phi$”，直接在当前所在位置 $R$ 自己的局部切空间里做加减法，定义**流形广义加 $\boxplus$ 与广义减 $\boxminus$**：

- **右扰动约定（本书默认用于载体状态更新与误差定义）**：
  $$
  R \boxplus \delta\phi \triangleq R\,\exp([\delta\phi]_\times), \qquad R_2 \boxminus R_1 \triangleq \log\!\big(R_1^\top R_2\big)^\vee \in \mathbb{R}^3
  $$
- **左扰动约定（部分文献用于固定世界系对齐）**：
  $$
  R \boxplus_L \delta\phi \triangleq \exp([\delta\phi]_\times)\,R, \qquad R_2 \boxminus_L R_1 \triangleq \log\!\big(R_2 R_1^\top\big)^\vee \in \mathbb{R}^3
  $$

验证闭环自洽性：$R_1 \boxplus (R_2 \boxminus R_1) = R_1 \exp(\log(R_1^\top R_2)) = R_1 (R_1^\top R_2) = R_2$。同时无需维护全局旋转矢量 $\phi$，无论机器人如何旋转，当前姿态始终由正交矩阵 $R$（或单位四元数）存储，每步微调仅作用于切空间的局部小量 $\delta\phi \in \mathbb{R}^3$ 上，从而避免了全局坐标的奇异性。

---

## 二、左扰动与右扰动的物理直觉，以及伴随矩阵如何“跨系搬运”

同样乘一个小旋转 $\exp([\delta\phi]_\times)$，乘在 $R$ 左边和乘在 $R$ 右边在物理意义上有何区别？

记住本书的坐标系记号：$R = R_{WI}$ 把载体/IMU 系 $I$ 里的矢量变换到世界系 $W$（即 $p_W = R_{WI} p_I$）。

1. **右扰动 $R_{WI} \exp([\delta\phi_I]_\times)$**：按照矩阵从右往左作用在列向量上的顺序，先把载体内部的小误差 $\exp([\delta\phi_I]_\times)$ 作用到载体点上，再乘 $R_{WI}$ 转到世界系。所以，右扰动 $\delta\phi_I$ 位于载体局部系 $I$ 中——例如陀螺仪测出的角速度误差、载体系下的小偏转，均写在右边。
2. **左扰动 $\exp([\delta\phi_W]_\times) R_{WI}$**：先用 $R_{WI}$ 把点搬进世界系 $W$，再在外面包一层绕世界系坐标轴转过的小旋转。所以，左扰动 $\delta\phi_W$ 位于固定参考系（世界系 $W$）中。

既然同一个物理微调可以站在世界系 $W$ 说成 $\delta\phi_W$，也可以站在载体系 $I$ 说成 $\delta\phi_I$，这两个 $3$ 维扰动向量之间必然只差一个线性坐标系转换，下面推导这一关系。令左右两种写法表示的最终旋转矩阵完全相等：

$$
\exp([\delta\phi_W]_\times)\, R_{WI} = R_{WI}\, \exp([\delta\phi_I]_\times)
$$

两边同时右乘 $R_{WI}^\top$，得：

$$
\exp([\delta\phi_W]_\times) = R_{WI}\, \exp([\delta\phi_I]_\times)\, R_{WI}^\top
$$

对于任意旋转矩阵 $R \in \mathrm{SO}(3)$ 与向量 $v \in \mathbb{R}^3$，有一个常用的叉乘协变恒等式：$R[v]_\times R^\top = [Rv]_\times$。用三行代数就能证明它——任取测试向量 $w \in \mathbb{R}^3$，因为右手旋转保持叉乘（$\det(R) = +1$ 不改变手性），先把 $w$ 逆转回局部系再叉乘，和先转 $v$ 再和 $w$ 叉乘结果相同：

$$
\big(R[v]_\times R^\top\big) w = R\big(v \times (R^\top w)\big) = (Rv) \times (RR^\top w) = (Rv) \times w = [Rv]_\times w
$$

剥掉任意测试向量 $w$，即证 $R[v]_\times R^\top = [Rv]_\times$。进而幂级数里的每一项都满足 $R[v]_\times^k R^\top = (R[v]_\times R^\top)^k = [Rv]_\times^k$，求和直接给出：

$$
R_{WI}\, \exp([\delta\phi_I]_\times)\, R_{WI}^\top = \exp\!\big([R_{WI}\,\delta\phi_I]_\times\big)
$$

对比等号两边，可得 $\delta\phi_W = R_{WI}\,\delta\phi_I$。这正是**$\mathrm{SO}(3)$ 的伴随矩阵（Adjoint Matrix）**：

$$
\mathrm{Ad}_R = R \in \mathbb{R}^{3\times 3}
$$

同样的搬运逻辑直接推广到包含平移的 6 自由度位姿 $T = \begin{bmatrix} R & t \\ 0^\top & 1 \end{bmatrix} \in \mathrm{SE}(3)$。设局部系 $I$ 下的 6 维微小旋量扰动为 $\delta\xi_I = [\delta\rho_I^\top, \delta\phi_I^\top]^\top \in \mathbb{R}^6$，我们求把 $T\exp(\delta\xi_I^\wedge) T^{-1}$ 搬回参考系 $W$ 对应的李代数矩阵：

$$
T\,\delta\xi_I^\wedge\,T^{-1}
= \begin{bmatrix} R & t \\ 0^\top & 1 \end{bmatrix}
\begin{bmatrix} [\delta\phi_I]_\times & \delta\rho_I \\ 0^\top & 0 \end{bmatrix}
\begin{bmatrix} R^\top & -R^\top t \\ 0^\top & 1 \end{bmatrix}
= \begin{bmatrix} R[\delta\phi_I]_\times R^\top & -R[\delta\phi_I]_\times R^\top t + R\delta\rho_I \\ 0^\top & 0 \end{bmatrix}
$$

利用刚刚证明的 $R[\delta\phi_I]_\times R^\top = [R\delta\phi_I]_\times$，再交换叉乘顺序 $-[R\delta\phi_I]_\times t = [t]_\times (R\delta\phi_I)$，右上角化为 $R\delta\rho_I + [t]_\times R \delta\phi_I$。把它写成 $6\times 6$ 矩阵乘以 $\delta\xi_I$ 的分块形式，便得到了 $\mathrm{SE}(3)$ 的**伴随矩阵** $\mathrm{Ad}_T \in \mathbb{R}^{6\times 6}$：

$$
\mathrm{Ad}_T = \begin{bmatrix} R & [t]_\times R \\ 0_{3\times 3} & R \end{bmatrix} \in \mathbb{R}^{6\times 6}, \qquad \exp\!\big((\mathrm{Ad}_T\,\delta\xi)^\wedge\big) = T\,\exp(\delta\xi^\wedge)\,T^{-1}
$$

记住它的物理含义：$\mathrm{Ad}_T$ 就是把一个在子坐标系里的微小位姿旋量扰动（或者刚体速度旋量）原封不动搬运到父坐标系里的线性变换器（它的逆也很干脆：$\mathrm{Ad}_{T^{-1}} = \mathrm{Ad}_T^{-1}$）。

---

## 三、残差雅可比推导与右雅可比 $J_r(\phi)$

下面利用上述微积分推导 SLAM 中最常见的旋转点残差 $r(R) = Rp - q \in \mathbb{R}^3$ 对位姿扰动 $\delta\phi \in \mathbb{R}^3$ 的雅可比矩阵。

### 1. 右扰动下的导数

令 $R$ 沿右扰动迈出一小步 $R \leftarrow R\exp([\delta\phi]_\times)$。因为 $\|\delta\phi\| \ll 1$，指数映射展开到一阶就是 $\exp([\delta\phi]_\times) \approx I_3 + [\delta\phi]_\times$。计算残差增量：

$$
\begin{aligned}
r(R\boxplus \delta\phi) - r(R)
&= R\exp([\delta\phi]_\times)p - Rp \\
&\approx R(I_3 + [\delta\phi]_\times)p - Rp \\
&= R\big([\delta\phi]_\times p\big)
\end{aligned}
$$

为将 $p$ 写成矩阵形式并把自变量 $\delta\phi$ 移至最右侧，利用三维叉乘反交换律 $\delta\phi \times p = -p \times \delta\phi = -[p]_\times \delta\phi$，可得：

$$
r(R\boxplus \delta\phi) - r(R) \approx -R[p]_\times\,\delta\phi
$$

于是雅可比矩阵直接落地（维度显式为 $3\times 3$）：

$$
\frac{\partial (Rp)}{\partial \delta\phi_R} = -R[p]_\times \in \mathbb{R}^{3\times 3}
$$

### 2. 左扰动下的导数与伴随验算

换成左扰动 $R \leftarrow \exp([\delta\phi]_\times)R \approx (I_3 + [\delta\phi]_\times)R$，再算一遍：

$$
r(R\boxplus_L \delta\phi) - r(R) \approx (I_3 + [\delta\phi]_\times)Rp - Rp = [\delta\phi]_\times (Rp) = -[Rp]_\times\,\delta\phi
$$

所以左扰动雅可比为：

$$
\frac{\partial (Rp)}{\partial \delta\phi_L} = -[Rp]_\times \in \mathbb{R}^{3\times 3}
$$

用前文的伴随关系 $\delta\phi_L = R\,\delta\phi_R$ 验算链式法则：$-[Rp]_\times (R\,\delta\phi_R) = -\big(R[p]_\times R^\top\big) R\,\delta\phi_R = -R[p]_\times \delta\phi_R$，左右两条路线结果一致。

### 3. 完整 $\mathrm{SE}(3)$ 位姿扰动雅可比

如果点经过完整刚体位姿 $T = (R, t) \in \mathrm{SE}(3)$ 变换成 $Tp = Rp + t \in \mathbb{R}^3$，按右扰动 $T \leftarrow T\exp(\delta\xi^\wedge)$（记得 $\delta\xi = [\delta\rho^\top, \delta\phi^\top]^\top \in \mathbb{R}^6$，一阶展开 $\exp(\delta\xi^\wedge) \approx \begin{bmatrix} I_3 + [\delta\phi]_\times & \delta\rho \\ 0^\top & 1 \end{bmatrix}$）：

$$
T\exp(\delta\xi^\wedge) \begin{bmatrix} p \\ 1 \end{bmatrix} - T \begin{bmatrix} p \\ 1 \end{bmatrix}
\approx \begin{bmatrix} R & t \\ 0^\top & 1 \end{bmatrix}
\begin{bmatrix} [\delta\phi]_\times & \delta\rho \\ 0^\top & 0 \end{bmatrix}
\begin{bmatrix} p \\ 1 \end{bmatrix}
= \begin{bmatrix} R\delta\rho - R[p]_\times \delta\phi \\ 0 \end{bmatrix}
$$

直接读出 $3\times 6$ 雅可比矩阵：

$$
\frac{\partial (Rp + t)}{\partial \delta\xi_R} = \begin{bmatrix} R & -R[p]_\times \end{bmatrix} \in \mathbb{R}^{3\times 6}
$$

对于点到面残差 $r = n^\top(Rp + t - q) \in \mathbb{R}^1$，由链式法则左乘行向量 $n^\top \in \mathbb{R}^{1\times 3}$，即可得到 $1\times 6$ 行雅可比 $J = \begin{bmatrix} n^\top R & -n^\top R[p]_\times \end{bmatrix}$。

### 4. 逆变换点 $T^{-1} q$ 对位姿的雅可比

前面第 1.1 节写相机重投影残差时，出现过把世界地图点 $q_W$ 搬回载体或相机局部系的操作：$q_I = T_{WI}^{-1} q_W = R^\top(q_W - t) \in \mathbb{R}^3$。如果优化器里想调优当前位姿 $T = (R, t) \in \mathrm{SE}(3)$，那 $q_I$ 对右扰动 $\delta\xi_R = [\delta\rho^\top, \delta\phi^\top]^\top$ 的导数怎么算？

无需拆开转置与减法逐项求导，直接将右扰动代入求逆公式即可。当 $T \leftarrow T\exp(\delta\xi^\wedge)$ 时，利用矩阵乘积求逆规则 $(AB)^{-1} = B^{-1} A^{-1}$，其逆变为：

$$
\big(T\exp(\delta\xi^\wedge)\big)^{-1} = \exp(-\delta\xi^\wedge)\,T^{-1} \approx \begin{bmatrix} I_3 - [\delta\phi]_\times & -\delta\rho \\ 0^\top & 1 \end{bmatrix} T^{-1}
$$

乘到齐次坐标 $\begin{bmatrix} q_W \\ 1 \end{bmatrix}$ 上，注意 $T^{-1}\begin{bmatrix} q_W \\ 1 \end{bmatrix}$ 正是原本的局部点 $\begin{bmatrix} q_I \\ 1 \end{bmatrix}$，于是变化量一行算出：

$$
\Delta q_I \approx \big(I_3 - [\delta\phi]_\times\big) q_I - \delta\rho - q_I = -\delta\rho - [\delta\phi]_\times q_I = -\delta\rho + [q_I]_\times \delta\phi
$$

直接读出 $3\times 6$ 雅可比矩阵：

$$
\frac{\partial (T^{-1} q_W)}{\partial \delta\xi_R} = \begin{bmatrix} -I_3 & [q_I]_\times \end{bmatrix} \in \mathbb{R}^{3\times 6}
$$

该结果形式简洁，无需显式包含 $R$，仅由已知的局部点坐标 $q_I$ 即可构造，适用于相机视觉与激光局部系残差的雅可比计算。

### 5. 为什么工程里全用“扰动模型”，而不用“直接对全局 $\phi$ 求导”？

初学李代数的读者常会疑惑：既然 $R = \exp([\phi]_\times)$，为什么不直接把全局旋转向量 $\phi$ 当成自变量，算 $\frac{\partial (Rp)}{\partial \phi}$ 再写 `phi = phi + dphi` 呢？

只要拿本节开头的 BCH 关系算一笔账，答案立现。如果把全局向量 $\phi$ 加上 $\delta\phi$，根据 $\exp([(\phi + \delta\phi)]_\times) \approx \exp([\phi]_\times)\exp([J_r(\phi)\delta\phi]_\times)$，代入点旋转公式会多出一个尾巴：

$$
\frac{\partial \big(\exp([\phi]_\times)p\big)}{\partial \phi} = -R[p]_\times J_r(\phi) \in \mathbb{R}^{3\times 3}
$$

这不仅使一帧十万个激光点上的每个点都要多乘一次 $3\times 3$ 矩阵 $J_r(\phi)$、增加计算开销，而且当全局角度逼近 $\theta \to \pi$ 时，$\phi$ 还会遇到对跖边界奇异性。相反，改用当前位置处的**扰动模型**（直接设微扰为 $\delta\phi$，更新时执行群乘法 $R \leftarrow R\exp([\delta\phi]_\times)$），则消去了 $J_r(\phi)$，点级关于 $\delta\phi$ 的雅可比简化为 $-R[p]_\times$。

另外在实现 $\mathrm{SE}(3)$ 步长更新时，代码里通常有两种等价程度极高的流形更新写法，看清它们的细微差别才不会读代码发懵：
- **严格 $\mathrm{SE}(3)$ 指数更新**：解出 $\delta\xi = [\delta\rho^\top, \delta\phi^\top]^\top$ 后，严格执行 $T \leftarrow T\exp(\delta\xi^\wedge)$，即 $R \leftarrow R\exp([\delta\phi]_\times)$、$t \leftarrow t + R J_l(\delta\phi)\delta\rho$（当一步步长很小时 $J_l(\delta\phi)\approx I_3$）；
- **解耦的 $\mathrm{SO}(3)\times\mathbb{R}^3$ 切空间更新**：直接把位置更新写成世界系里的 $t \leftarrow t + \delta p$，把旋转写成 $R \leftarrow R\exp([\delta\phi]_\times)$。此时因为位置扰动 $\delta p$ 定义在世界系而非局部系，计算点变换 $Rp + t$ 的平移雅可比就从 $R$ 简化成了单位阵 $I_3$，即 $\frac{\partial (Rp+t)}{\partial (\delta p, \delta\phi)} = [I_3,\; -R[p]_\times]$。只要雅可比定义与更新算子 $\boxplus$ 成对匹配，这两种选法在一阶收敛上完全合法，也是下一节把位置、速度、零偏装进同一个复合状态流形时的标准做法。

### 6. 右雅可比 $J_r(\phi)$ 与 $J_r^{-1}(\phi)$ 的解析公式及实战推演

最后，补齐前面 BCH 里反复露面的**右雅可比 $J_r(\phi)$**。根据右雅可比定义，对 $\phi \in \mathbb{R}^3$（$\theta = \|\phi\|_2$），将左雅可比取负号即得 $J_r(\phi) = J_l(-\phi)$：

$$
J_r(\phi) = I_3 - \frac{1 - \cos\theta}{\theta^2}[\phi]_\times + \frac{\theta - \sin\theta}{\theta^3}[\phi]_\times^2 \in \mathbb{R}^{3\times 3}
$$

它的精确逆矩阵为：

$$
J_r^{-1}(\phi) = I_3 + \frac{1}{2}[\phi]_\times + \left(\frac{1}{\theta^2} - \frac{1 + \cos\theta}{2\theta\sin\theta}\right)[\phi]_\times^2 \in \mathbb{R}^{3\times 3}
$$

（当 $\theta \to 0$ 时，使用低阶泰勒展开保护：$J_r(\phi) \approx I_3 - \frac{1}{2}[\phi]_\times + \frac{1}{6}[\phi]_\times^2$，$J_r^{-1}(\phi) \approx I_3 + \frac{1}{2}[\phi]_\times + \frac{1}{12}[\phi]_\times^2$。）

在实际工程中，以下三类问题需要用到 $J_r(\phi)$ 来计算雅可比或协方差。以因子图后端中常见的**相对旋转测地线残差** $r = \log\!\big(\Delta\tilde{R}_{ij}^\top R_i^\top R_j\big)^\vee \in \mathbb{R}^3$ 为例（其中 $\Delta\tilde{R}_{ij}$ 是两帧之间的测量相对旋转）：

1. 对 $R_j$ 施加右扰动 $R_j \leftarrow R_j\exp([\delta\phi_j]_\times)$，括弧里直接变成了 $\Delta\tilde{R}_{ij}^\top R_i^\top R_j \exp([\delta\phi_j]_\times) = \exp([r]_\times)\exp([\delta\phi_j]_\times)$。套用本节一开头的 BCH 公式，取完对数之后残差变为 $r + J_r^{-1}(r)\,\delta\phi_j$，因此：
   $$
   \frac{\partial r}{\partial \delta\phi_j} = J_r^{-1}(r) \in \mathbb{R}^{3\times 3}
   $$
2. 对 $R_i$ 施加右扰动 $R_i \leftarrow R_i\exp([\delta\phi_i]_\times)$，因为 $R_i$ 取了转置，进去变成了 $\exp([-\delta\phi_i]_\times)$ 并夹在中间：$\Delta\tilde{R}_{ij}^\top \exp([-\delta\phi_i]_\times) R_i^\top R_j$。用上面刚推的伴随矩阵把夹在中间的扰动“搬”到最右边去：设 $R_{ji} \triangleq R_j^\top R_i$，则 $\exp([-\delta\phi_i]_\times) R_i^\top R_j = R_i^\top R_j \exp([-R_j^\top R_i\,\delta\phi_i]_\times)$，再套一次 BCH，立马推得：
   $$
   \frac{\partial r}{\partial \delta\phi_i} = -J_r^{-1}(r)\, R_j^\top R_i \in \mathbb{R}^{3\times 3}
   $$
   可以看到，只有当误差 $r \approx 0$ 时 $J_r^{-1}(r)$ 才退化成 $I_3$；当大闭环刚开始收敛、初始误差 $r$ 达到三四十度时，拿 $I_3$ 偷懒替代 $J_r^{-1}(r)$ 会让迭代步方向算歪而剧烈震荡甚至跑飞。
3. **IMU 高频积分与预积分**：陀螺仪测量噪声 $n_g \Delta t$ 进到姿态更新 $\exp([(\omega_m - b_g - n_g)\Delta t]_\times)$ 里时，通过 $J_r((\omega_m - b_g)\Delta t)$ 拆成严格的一阶右扰动；而在因子图预积分里，零偏 $b_g$ 更新后也可以直接用 $J_r$ 做一阶线性拉回，免去重新跑几百步积分的算力浪费。

至此，本节建立了三维刚体流形上的左右扰动模型、伴随矩阵以及右雅可比 $J_r(\phi)$ 的求导规则。下一节将把这些李群工具应用于六轴 IMU 物理模型，推导连续时间运动学方程、离散中值积分以及复合流形状态向量。

> 导航： [上一节：2.2 李代数与罗德里格斯公式](./02_exp_log_and_rodrigues.md) | [全书目录](../../README.md) | [下一节：2.4 刚体与 IMU 连续时间运动学](./04_imu_kinematics_and_state_manifold.md)
