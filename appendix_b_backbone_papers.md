# 附录 B：两级论文主线与延伸查阅总表

> 导航： [附录 A：统一符号表](./appendix_a_math_and_symbols.md) | [全书目录](./README.md) | 全书末页

为帮助初学者在众多算法变种中理清脉络，本教材将参考文献划分为两个层级：第一层是正文主线需精读的骨架论文（共约二十篇，覆盖从数学地基到三维建图与多模态闭环的核心环节）；第二层是分布于各章末尾的延伸查阅与变种路标（按“已发表顶刊/顶会论文”与“预印本 / 开源工作”分别标注，并说明各自改动了骨架论文中的哪一具体模块）。

---

## 一、全书骨架主线论文（约 20 篇）

| 主线阶段 | 论文简写与发表出处 | 核心贡献 | 核心对应章节 |
|---|---|---|---|
| **数学与估计地基** | **Solà et al. (2018)** *A micro Lie theory for state estimation in robotics*, arXiv/技术导论经典讲义 | 统一了机器人状态估计里的左/右扰动、$J_r$ 与 $\boxplus/\boxminus$ 流形微积分符号规范 | 第 2 章 |
| **IMU 预积分** | **Forster et al. (2017)** *On-Manifold Preintegration for Real-Time Visual-Inertial Odometry*, IEEE TRO | 将高频 IMU 积分在流形上改写为相对增量并用一阶雅可比对零偏更新，避免因子图重积分计算量剧增 | 第 5、10 章 |
| **因子图与 iSAM2** | **Dellaert & Kaess (2017)** *Factor Graphs for Robot Perception*, Foundations and Trends in Robotics | 确立了二分因子图、变量消元与贝叶斯树（Bayes Tree）增量求解的现代后端范式 | 第 5、12 章 |
| **经典点云配准** | **Besl & McKay (1992)** ICP (*TPAMI*); **Chen & Medioni (1992)** Point-to-Plane (*IVC*) | 确立了未知对应下的迭代最近邻与“点到面释放切向滑移”的两大几何配准基石 | 第 8 章 |
| **分布配准** | **Segal et al. (2009)** *Generalized-ICP*, RSS | 用双端局部协方差统一了点到点、点到面与面到面配准，铺垫概率化残差加权 | 第 8 章 |
| **激光里程计开山** | **Zhang & Singh (2014)** *LOAM: Lidar Odometry and Mapping in Real-time*, RSS | 确立边缘/平面特征分类、高频里程计 + 低频建图双线程、静态 KD-Tree 的行业原型 | 第 7、8 章 |
| **滤波型 LIO 与动态树** | **Xu & Zhang (2021)** *FAST-LIO* (*RA-L*); **Xu et al. (2022)** *FAST-LIO2* (*TRO*) | 用反向传播去畸变、ESIKF + Woodbury 降维（将求逆压回状态维数）与 `ikd-Tree` 显著提升了实时 LIO 的计算效率 | 第 4、7、10、12 章 |
| **概率自适应体素 Map** | **Yuan et al. (2022)** *Efficient and Probabilistic Adaptive Voxel Mapping (VoxelMap)*, IEEE RA-L | 把原始点云 Map 进化为带球坐标不确定度传播的八叉树概率平面模型，从地图层面直接服务配准权重 | 第 6、7、8、9 章 |
| **因子图型 LIO** | **Shan et al. (2020)** *LIO-SAM: Tightly-coupled Lidar Inertial Odometry via Smoothing and Mapping*, IROS | 把预积分与激光里程计关键帧装配进全历史因子图，展示了回环与多源融合的标准架构 | 第 5、12、13 章 |
| **纯视觉骨架** | **Qin et al. (2018)** *VINS-Mono* (*TRO*); **Campos et al. (2021)** *ORB-SLAM3* (*TRO*) | 分别树立了紧耦合滑窗 VIO 与关键帧共视图/词袋重定位的多地图范式，作为激光退化互补参照 | 第 11、13 章 |
| **LVIO 到 LIVO** | **Shan et al. (2021)** *LVI-SAM* (*ICRA*); **Lin & Zhang (2022)** *R3LIVE* (*ICRA*); **Zheng et al. (2024)** *FAST-LIVO2* (*TRO*) | 演进完成“子系统拼接 $\to$ 单状态共用图 $\to$ 激光平面引导图像单应仿射直接法光度对齐” | 第 11 章 |
| **子图与全局搜索** | **Hess et al. (2016)** *Cartographer* (*ICRA*); **Kim & Kim (2018)** *Scan Context* (*IROS*) | 确立了以局部子图为节点、用分支定界做回环扫描匹配的后端路线，以及旋转不变环形高度描述子粗搜索 | 第 7、13 章 |
| **全局平面 BA 与双轨图** | **Liu et al. (2023)** *BALM2* (*TRO*); **Liu et al. (2024)** *Voxel-SLAM* (arXiv 预印本 / 开源参考实现) | 用每体素 10 标量解析消元把全局平面 BA 算进实时可行区间，并通过短/长双轨完成可逆地图重投影 | 第 6、7、14 章 |
| **动态筛选与语义防污染** | **Schmid et al. (2023)** *Dynablox* (*RA-L*); **Chen et al. (2019)** *SuMa++* (*IROS*) | 将自由空间射线穿空证据与语义风险先验变成前端观测筛选和静态骨架生命周期的定量支柱 | 第 15、16 章 |
| **4D 场景图与 3DGS 建图** | **Schmid et al. (2024)** *Khronos* (*RSS*); **Hong et al. (2024)** *LIV-GaussMap* (*RA-L*); **X. Lang et al. (2025)** *Gaussian-LIC* (IEEE ICRA 2025，早期版本 2024 年 arXiv) | 把 Map 从几何平面向上扩展至时空物体场景图，向下扩展至与几何骨架解耦的高斯外观表征 | 第 7、16、17 章 |
| **标定与严谨评测** | **Zhu et al. (2022)** *LI-Init* (*IROS*); **Sturm et al. (2012)** (*IROS*); **Zhang & Scaramuzza (2018)** (*IROS*) | 把外参/时偏纳入可观估计状态，并确立了禁止用 $\mathrm{Sim}(3)$ 对齐掩盖尺度漂移、坚持客观对齐评测的基准协议 | 第 18 章 |

以上约二十篇骨架论文构成了全书的主干脉络；在此基础上，第二节按主题列出可供延伸查阅的变种与前沿文献。

---

## 二、按主题分类的延伸变种与前沿路标

> 注意：以下条目用于在掌握骨架论文后向细节与前沿延伸。同行评议已发表论文与 arXiv 预印本分列标注，引用数据时须注意两者的成熟度与复现口径差异。

### 1. 数学基础、滤波工具与退化诊断
- **已发表**：
  - **Barfoot (2017 / 2024 2nd ed.)**, *State Estimation for Robotics*（剑桥大学出版社）：机器人三维姿态估计与流形矩阵微积分的经典专著，完整推导左/右扰动等价性。
  - **He et al. (2021)**, *Embedding Manifold Constraints into Kalman Filters (`IKFoM`)*, IEEE TIE：把流形 $\boxplus/\boxminus$ 与 ESIKF 抽象成通用模块化符号引擎，将 `FAST-LIO` 思想工程标准化。
  - **Zhang et al. (2016)**, *On Degeneracy of Optimization-based State Estimation Problems*, ICRA：提出局部信息矩阵特征值诊断与退化子空间更新投影（退化路标② 经典源头）。
  - **Tuna et al. (2023)**, *X-ICP: Localizability-Aware LiDAR Registration for Robotic Localization in Extreme Environments*, TRO：将退化检测从整帧全局标量细化到 6 个自由度局部分解。

### 2. 地图存储、特征工程与运动先验
- **已发表**：
  - **Bai et al. (2022)**, *Faster-LIO: Lightweight Tightly Coupled Lidar-Inertial Odometry Using Parallel Sparse Incremental Voxels (`iVox`)*, IEEE RA-L：用空间体素哈希替代树遍历，实现更缓存友好的 $O(1)$ 近邻查询。
  - **Vizzo et al. (2023)**, *KISS-ICP*, IEEE RA-L：仅依靠自适应阈值、体素下采样与恒速模型即实现高稳健性纯点到点 ICP 的极简工程范例。
  - **Shan & Englot (2018)**, *LeGO-LOAM*, IROS：用地面分割解耦 $(z,\text{roll},\text{pitch})$ 与 $(x,y,\text{yaw})$（阅读时须注意其在缓长坡道下的倾角压扁适用边界）。
  - **He et al. (2023)**, *Point-LIO: Robust High-Bandwidth Light-Weight LiDAR-Inertial Odometry*, Advanced Intelligent Systems：逐点高带宽更新状态以应对高动态角速度与冲击饱和场景。
  - **Hartley et al. (2020)**, *Contact-aided Invariant Extended Kalman Filtering for Robot State Estimation*, IJRR：展示四足足底接触先验如何在无几何特征退化长廊中锁定速度与位置漂移。
  - **Behley & Stachniss (2018)**, *SuMa: Efficient LiDAR-based SLAM*, RSS：用投影距离图与有向面元完成大尺度城市稠密几何构建。
  - **Millane et al. (2024)**, *nvblox*, ICRA：基于 GPU TSDF 块与代理网格实现实时路径规划可读的连续表面重构。
- **预印本 / 延伸参考**：
  - **Voxel-LIVO 脉络与可逆纹素协同思路**：在 `VoxelMap` 骨架基础上把视觉纹素潜变量并入同一体素进行 Schur 补协同求解的延展框架（阅读时注意对比其与 `FAST-LIVO2` 的显存与多帧耦合填充代价）。

### 3. 后端、重访检索与多模态紧耦合
- **已发表**：
  - **Lu & Milios (1997)**, *Globally Consistent Range Scan Alignment for Environment Mapping*, Autonomous Robots：历史上首次把多扫描配准形式化为全局位姿网络优化。
  - **Mangelson et al. (2018)**, *Pairwise Consistent Measurement Set Maximization (`PCM`)*, ICRA：在进入 PGO 之前用成对几何一致性筛除误回环离群边。
  - **Yuan et al. (2023)**, *STD: Stable Triangle Descriptor for 3D Place Recognition*, ICRA（及后续二进制三角扩展 `BTC`, TRO 2024）：利用局部平面共面与三角形边长不变量替代全局网格，增强对视角变化的鲁棒性。
  - **Liu & Zhang (2021)**, *BALM: Bundle Adjustment for Lidar Mapping*, IEEE RA-L：`BALM2` 的前代，首次明确给出激光特征簇特征值对位姿求导的系统闭式表达。

### 4. 动态、语义、场景图与外观重建前沿
- **已发表**：
  - **Lim et al. (2021)**, *ERASOR: Egocentric Ratio of Pseudo Occupancy-Based Dynamic Object Removal*, IEEE RA-L：用垂直高度比例替代传统 3D 射线追踪完成地面以上动态障碍静态清洗。
  - **Zhang et al. (2020)**, *VDO-SLAM* (arXiv/TRO 2021)；**Bescos et al. (2021)**, *DynaSLAM II* (IEEE RA-L)：将刚体动态物体作为额外 $\mathrm{SE}(3)$ 节点纳入优化器联合求解。
  - **Yang & Scherer (2019)**, *CubeSLAM* (*TRO*)；**Nicholson et al. (2019)**, *QuadricSLAM* (*RA-L*)：用紧凑三维长方体和双曲面椭球表达物体地标，减少对原始点云尺寸的依赖。
  - **Hughes et al. (2022 / 2024)**, *Hydra*, RSS / IJRR：把度量格网、物体、房间走廊与建筑层级实时组织成分层 3D 场景图。
- **2026 年前沿预印本 / 近期演进（未正式同行评议见刊工作须独立核验实验口径）**：
  - **TopoSurfel / 代理网格与各向异性自适应纹理方向（含 `A²TG`、`T²-Splat` 等 2025–2026 arXiv 预印本）**：探索在激光-视觉骨架生成的代理面元与网格上按图像梯度动态分配切向纹理分辨率，缓解普通 3D 高斯在大面积平墙上因追求精细文字而发生基元数量与显存急剧增长的问题。详见 [17.3 节末尾路标](./vol5_unified_extensions/ch17_surfels_3dgs_and_appearance/03_anisotropic_texture_and_frontier_map.md)。

以上两级文献体系分别对应全书主线与各章延伸路标，读者可结合各章正文中的符号约定与验证实验对照阅读。

> 导航： [附录 A：统一符号表](./appendix_a_math_and_symbols.md) | [全书目录](./README.md) | 全书末页
