# LiDAR 与多模态 SLAM：从几何直觉到统一优化

这是一本模块化的 SLAM 教材，面向具备基础线性代数与微积分知识的工科读者，从零建立直觉并推导公式。全书共五卷 18 章 59 节，不采用“公式查表”的写法：每一节从一个真实的物理困境或工程异常出发，用文字叙述逐步引出公式，并配有可直接执行的纯 NumPy 数值验证实验。

本页依次说明全书围绕的目标函数与三条主线、三条阅读路线、全书目录，以及附录与验证脚本的位置。

---

## 一、全书围绕的目标函数与三条主线

全书十八章涉及传感器运动学、卡尔曼滤波、因子图、体素地图、激光-视觉融合、动态剔除、语义场景图、3D 高斯与标定评测，但始终围绕同一个目标函数展开：

$$\min_{\mathcal{X},\,\mathcal{M}} \sum_{i,k} w_{ik}\,\rho\!\left(\|r_{ik}(\mathcal{X},\mathcal{M})\|_{\Sigma_{ik}}^2\right)$$

围绕这个目标函数，全书有三条相互关联的工程主线：

1. **增益与噪声的同一性**：任何一帧观测进入优化器时，只有确认符合模型假设（同一静态刚体表面、一致的几何或外观约束）的点，才对当前状态 $\mathcal{X}$ 与地图 $\mathcal{M}$ 产生正向信息增益。不符合假设的点，例如运动物体、半静态滞留物、大倾斜误差下的误关联点，并不需要另起一套理论来处理，它们都可以视为结构化噪声。前端退化选点，以及卷五的动态剔除、语义加权、3D 高斯外观解耦与时空标定，都是在同一套有效点筛选、先验加权 $w_{ik}$、状态扩维 $\mathcal{X}$ 与原语表达 $\mathcal{M}$ 上做出的扩展。
2. **退化是算法演进的路标**：点到点匹配消除不了激光稀疏线束的跨线假拉力，由此出现了点到面；点到面释放了切向约束，又带来了长廊与空旷平地的切向退化；高噪声虚假满秩与移动横板误通过门控，使系统需要借助 IMU 重力先验、地面与轮足本体先验；在低度长坡道上，地面先验反而损害高程估计，于是走廊纵向与几何纹理的补全交给了相机与紧耦合 LIVO。每一次算法演进，针对的都是前一代暴露出来的退化。
3. **Map 是前后端共同的结构枢纽**：后端回环与全局 BA 并不是与前端无关的独立模块，回环可以理解为“基于历史静态 Map 的、非连续的、全局化的前端匹配”。Map 也不只是只读的近邻缓存，它存储的是特征统计量与优化中间值，包括法向、协方差、10 标量充分统计量、置信度状态与关键帧归属。特征与先验决定了 Map 如何存储、分桶与增删改，也决定了后端重优化之后整张地图能否一致地重投影更新。

先看一帧数据怎样变成下一帧的匹配依据。第 2 章的[统一观测函数](./vol1_foundations/ch02_kinematics_and_lie_algebra/05_unified_observations.md)把每条输入写成可以复算的残差。

```mermaid
flowchart TD
    S["点云、图像、IMU 与轮速"] --> A["对齐时间，预测位姿"]
    A --> C["查找对应，构造残差"]
    M["局部地图"] --> C
    C --> U["更新当前状态"]
    G["可用的卫星定位观测"] --> U
    U --> M
    U --> K["保存关键帧与观测归属"]
    K --> P["重访验证与历史优化"]
    P -->|重建受影响的区域| M
```

这三条主线决定了全书的章节安排。下一部分按读者背景给出三条阅读路线。

---

## 二、按读者背景选择阅读路线

读者的基础与目标不同，进入全书的顺序也可以不同：

- **零基础系统筑基路线**：按自然顺序通读全书。先稳步走完卷一（1–5 章），亲手推出李代数右雅可比、弹簧网络信息矩阵、KF → EKF → ESKF → ESIKF 的演进与 Woodbury 降维、以及 3 帧因子图的 Schur 补边缘化；再进入卷二看懂 Map 的内部构造与演进史，最后沿卷三到卷五把整个系统串联起来。
- **有工程经验的问题排查路线**：可先精读 [1.2 第一性原理](./vol1_foundations/ch01_slam_overview/02_signal_vs_noise_and_degeneracy.md) 与 [1.3 前后端统一视角](./vol1_foundations/ch01_slam_overview/03_frontend_map_backend_and_metrics.md)，再按具体问题查阅对应章节：走廊打滑看第 9–11 章，斜坡压扁看 [10.2 地面先验与长坡道陷阱](./vol3_frontend_and_multimodal/ch10_motion_and_terrain_priors/02_ground_prior_and_long_ramp_trap.md)，地图重影与回环分摊看第 6、13、14 章，停车场半静态车辆冲突看第 15–16 章，外参时偏与评测失真看第 18 章。
- **前沿研究与论文溯源路线**：先通览 [附录 B：两级论文主线与延伸路标](./appendix_b_backbone_papers.md) 了解约二十篇骨架级论文构成的领域主干，结合第 7 章的地图表征演进史与第 14、16、17 章定位自己关注的技术分支，再按每章末尾的延伸路标查阅原始文献。

三条路线涉及的章节都可以在下面的总目录中找到。

---

## 三、全书总目录（五卷 18 章 59 节）

目录按卷列出全部章节，每卷标题后注明对应的文件夹。

### 1. 卷一：全景与从零搭建数学引擎 (`vol1_foundations/`)

- **第 1 章　SLAM 的全貌：传感器观测、状态、目标函数与退化路标**
  - [1.1 传感器各自看见什么：观测参数、状态向量与统一残差母式](./vol1_foundations/ch01_slam_overview/01_sensors_states_and_objective.md)
  - [1.2 第一性原理：符合假设的是增益，其余皆为噪声，以及退化路标](./vol1_foundations/ch01_slam_overview/02_signal_vs_noise_and_degeneracy.md)
  - [1.3 前端、Map 与后端的统一视角，以及评测尺子](./vol1_foundations/ch01_slam_overview/03_frontend_map_backend_and_metrics.md)
- **第 2 章　三维刚体运动、李群与李代数入门及统一观测函数**
  - [2.1 为什么三维旋转不能直接相加：SO(3) 几何直觉与反对称矩阵](./vol1_foundations/ch02_kinematics_and_lie_algebra/01_why_rotations_cannot_be_added.md)
  - [2.2 李代数 so(3)/se(3)、指数对数映射与罗德里格斯公式完整推导](./vol1_foundations/ch02_kinematics_and_lie_algebra/02_exp_log_and_rodrigues.md)
  - [2.3 流形微积分：左右扰动、伴随矩阵与右雅可比 Jr](./vol1_foundations/ch02_kinematics_and_lie_algebra/03_perturbation_and_right_jacobian.md)
  - [2.4 刚体与 IMU 连续时间运动学：重力、零偏与复合流形状态](./vol1_foundations/ch02_kinematics_and_lie_algebra/04_imu_kinematics_and_state_manifold.md)
  - [2.5 统一观测函数：ICP、双目、VIO、GPS、RTK 与轮速计](./vol1_foundations/ch02_kinematics_and_lie_algebra/05_unified_observations.md)
- **第 3 章　非线性最小二乘与信息矩阵的物理直觉**
  - [3.1 弹簧网络直觉：高斯-牛顿法与 LM 阻尼逐步推导](./vol1_foundations/ch03_nonlinear_least_squares/01_spring_network_and_gauss_newton.md)
  - [3.2 信息矩阵 H = J^T W J：特征值、零空间与几何退化](./vol1_foundations/ch03_nonlinear_least_squares/02_information_matrix_and_degeneracy.md)
  - [3.3 面对外点：Huber/Cauchy 鲁棒核与迭代重加权最小二乘（IRLS）](./vol1_foundations/ch03_nonlinear_least_squares/03_robust_kernels_and_irls.md)
- **第 4 章　卡尔曼滤波的本质与演进：从 KF 到 EKF、ESKF、ESIKF**
  - [4.1 从两把不同精度的尺子推出 KF：最小方差融合与高斯 MAP 的等价性](./vol1_foundations/ch04_kalman_filter_ladder/01_kf_essence_from_two_rulers.md)
  - [4.2 走向非线性：EKF 推导、一阶线性化及其流形隐患](./vol1_foundations/ch04_kalman_filter_ladder/02_ekf_and_linearization_trap.md)
  - [4.3 为什么三维姿态 + IMU 逼出 ESKF：名义态与误差态分离的三大红利](./vol1_foundations/ch04_kalman_filter_ladder/03_eskf_error_state_separation.md)
  - [4.4 迭代误差状态滤波（ESIKF = 流形高斯-牛顿）与 Woodbury 降维](./vol1_foundations/ch04_kalman_filter_ladder/04_esikf_and_woodbury_reduction.md)
- **第 5 章　因子图优化的本质：从稀疏线性方程到滑窗边缘化与 iSAM2**
  - [5.1 从概率图模型到稀疏块状海森矩阵：手算 3 帧小图](./vol1_foundations/ch05_factor_graphs/01_probabilistic_graph_to_sparse_hessian.md)
  - [5.2 稀疏消元（Cholesky/QR）与 IMU 预积分](./vol1_foundations/ch05_factor_graphs/02_variable_elimination_and_imu_preintegration.md)
  - [5.3 滑窗为何不能硬删旧帧：Schur 补边缘化与先验信息保持](./vol1_foundations/ch05_factor_graphs/03_sliding_window_and_schur_marginalization.md)
  - [5.4 贝叶斯树增量更新（iSAM2），以及打通滤波与因子图的对偶性](./vol1_foundations/ch05_factor_graphs/04_isam2_and_filter_graph_duality.md)

### 2. 卷二：Map 的本质、存储与演进史 (`vol2_map_backbone/`)

- **第 6 章　Map 到底存了什么：存储、增删改与特征/优化中间值的耦合**
  - [6.1 Map 远不止缓存：它存的特征统计量、协方差与优化中间值](./vol2_map_backbone/ch06_what_map_stores_and_mutates/01_features_and_intermediate_quantities.md)
  - [6.2 Map 的增删改：增量插入、惰性淘汰，以及“烘焙世界系 vs 可逆关键帧”分水岭](./vol2_map_backbone/ch06_what_map_stores_and_mutates/02_add_delete_and_mutable_history.md)
  - [6.3 前端局部 Map 与后端全局 Map 的关系、边界与协同](./vol2_map_backbone/ch06_what_map_stores_and_mutates/03_local_map_vs_global_map.md)
- **第 7 章　Map 表达的演进史：从点云到体素、可逆子图、面元与 3D 高斯**
  - [7.1 点云、静态 KD-Tree（LOAM）到增量动态树 ikd-Tree（FAST-LIO2）](./vol2_map_backbone/ch07_map_representation_evolution/01_point_cloud_kdtree_to_ikdtree.md)
  - [7.2 空间哈希 iVox（Faster-LIO）与概率自适应平面体素（VoxelMap）](./vol2_map_backbone/ch07_map_representation_evolution/02_spatial_hash_and_probabilistic_voxels.md)
  - [7.3 面向后端修订的子图与可逆体素图（Cartographer、BALM2、Voxel-SLAM）](./vol2_map_backbone/ch07_map_representation_evolution/03_submaps_and_reversible_voxel_maps.md)
  - [7.4 走向连续表面与外观：面元（SuMa）、网格与 3D 高斯（Gaussian-LIC）](./vol2_map_backbone/ch07_map_representation_evolution/04_surfels_meshes_and_3d_gaussians.md)

### 3. 卷三：前端与多模态观测扩展——以“退化”为路标 (`vol3_frontend_and_multimodal/`)

- **第 8 章　几何特征与匹配演进：从点到点 ICP 到点到面、分布与 Scan-to-Map**
  - [8.1 SVD、点到点 ICP（Besl 1992）与激光线束稀疏采样造出的“跨线假拉力”](./vol3_frontend_and_multimodal/ch08_geometry_and_matching/01_svd_icp_and_sparse_ring_pull.md)
  - [8.2 点到面（Chen 1992）、PCA 谱间隔与 LOAM 边面特征（退化路标①）](./vol3_frontend_and_multimodal/ch08_geometry_and_matching/02_point_to_plane_loam_and_pca.md)
  - [8.3 分布到分布（GICP）与带球坐标不确定度传播的 Scan-to-Map（VoxelMap）](./vol3_frontend_and_multimodal/ch08_geometry_and_matching/03_gicp_and_voxelmap_uncertainty.md)
- **第 9 章　大平面优化、选点策略与广义退化诊断**
  - [9.1 大平面的隐性陷阱：共享面误差过自信与 10 标量消元](./vol3_frontend_and_multimodal/ch09_planes_selection_and_degeneracy/01_shared_plane_overconfidence.md)
  - [9.2 不是点越多越准：信息矩阵贡献选点、预算控制与早停](./vol3_frontend_and_multimodal/ch09_planes_selection_and_degeneracy/02_information_point_selection.md)
  - [9.3 路标②：退化诊断（Zhang 2016）与两大陷阱（移动横板、高噪声虚假满秩）](./vol3_frontend_and_multimodal/ch09_planes_selection_and_degeneracy/03_generalized_degeneracy_and_traps.md)
- **第 10 章　运动先验与地形自由度约束：IMU、地面与轮速/足式本体**
  - [10.1 100 ms 扫描撕裂：IMU 反向传播去畸变与重力对俯仰/横滚的锁定](./vol3_frontend_and_multimodal/ch10_motion_and_terrain_priors/01_deskew_and_imu_gravity_lock.md)
  - [10.2 地面平面优化与低度长坡道陷阱：为什么地面法向不等于真实重力](./vol3_frontend_and_multimodal/ch10_motion_and_terrain_priors/02_ground_prior_and_long_ramp_trap.md)
  - [10.3 退化长廊里的主动本体先验：轮速与四足接触运动学约束](./vol3_frontend_and_multimodal/ch10_motion_and_terrain_priors/03_wheel_and_legged_kinematics.md)
- **第 11 章　视觉与激光的正交补全：从 VIO 骨架到 LVIO/LIVO 主线**
  - [11.1 纯视觉骨架：VINS-Mono 与 ORB-SLAM3 为何能补长廊纹理却受困于尺度与弱纹理](./vol3_frontend_and_multimodal/ch11_vio_to_livo_completion/01_vio_backbone_vins_and_orbslam3.md)
  - [11.2 LVIO/LIVO 演进：从 LVI-SAM、R3LIVE 到 FAST-LIVO2](./vol3_frontend_and_multimodal/ch11_vio_to_livo_completion/02_lvisam_r3live_to_fastlivo2.md)
  - [11.3 激光平面与视觉纹素在体素地图中的协同（含可逆纹素 Schur 补）](./vol3_frontend_and_multimodal/ch11_vio_to_livo_completion/03_unified_voxel_livo_and_bandwidth.md)

### 4. 卷四：后端——基于 Map 的非连续全局匹配与特征/先验驱动的地图重优化 (`vol4_backend_and_map_opt/`)

- **第 12 章　短时序融合、松紧耦合与前后端的本质统一**
  - [12.1 松耦合与紧耦合的数学分水岭：同源信息重复计权问题](./vol4_backend_and_map_opt/ch12_coupling_and_horizon_unity/01_tight_vs_loose_coupling.md)
  - [12.2 单步 ESIKF（FAST-LIO2）、滑窗因子图与关键帧因子图（LIO-SAM）对比](./vol4_backend_and_map_opt/ch12_coupling_and_horizon_unity/02_single_step_sliding_and_full_history.md)
  - [12.3 前后端优化的本质统一与工程分工：同一母式，不同时间窗口与延迟预算](./vol4_backend_and_map_opt/ch12_coupling_and_horizon_unity/03_unity_of_frontend_and_backend.md)
- **第 13 章　非连续重访静态 Map：关键帧、粗到细检索与鲁棒位姿图**
  - [13.1 破题：回环与重定位即“基于历史静态 Map 的非连续全局前端匹配”](./vol4_backend_and_map_opt/ch13_revisit_keyframes_and_pgo/01_backend_as_global_frontend_on_map.md)
  - [13.2 性能导向的粗到细检索：Scan Context 全局粗筛到基于子图 Map 的细配准](./vol4_backend_and_map_opt/ch13_revisit_keyframes_and_pgo/02_coarse_to_fine_retrieval.md)
  - [13.3 鲁棒位姿图优化（Cartographer、LIO-SAM）：误差分摊与抗误回环](./vol4_backend_and_map_opt/ch13_revisit_keyframes_and_pgo/03_robust_pose_graph_optimization.md)
- **第 14 章　特征与先验主导 Map 的全局平面 BA 与可逆地图重投影**
  - [14.1 特征与先验如何主导 Map 的优化：参数化、分桶、合并规则与权重设计](./vol4_backend_and_map_opt/ch14_prior_driven_map_optimization/01_how_features_and_priors_shape_map_opt.md)
  - [14.2 全局多帧平面 BA：BALM2 10 标量解析消元与薄墙双面法向定向](./vol4_backend_and_map_opt/ch14_prior_driven_map_optimization/02_balm2_and_thin_wall_orientation.md)
  - [14.3 系统闭环：从 T_map_odom 补丁到 Voxel-SLAM 双轨地图协同与可逆重投影](./vol4_backend_and_map_opt/ch14_prior_driven_map_optimization/03_reversible_map_reprojection.md)

### 5. 卷五：统一框架下的观测筛选、状态与表达扩展 (`vol5_unified_extensions/`)

- **第 15 章　时间维度的观测筛选与刚体状态扩展（动态与半静态）**
  - [15.1 回到前端有效点筛选：瞬态动态与半静态为何骗过鲁棒核，以及射线穿空自由空间证据](./vol5_unified_extensions/ch15_dynamic_and_semistatic/01_temporal_outlier_filtering_on_map.md)
  - [15.2 Map 四态骨架生命周期：只让确认符合静态假设的点产生增益](./vol5_unified_extensions/ch15_dynamic_and_semistatic/02_four_state_skeleton_lifecycle.md)
  - [15.3 状态向量扩展与工程边界：刚体车辆跟踪 vs 非刚体人体的实用分界](./vol5_unified_extensions/ch15_dynamic_and_semistatic/03_rigid_object_state_extension.md)
- **第 16 章　先验加权、关联过滤与高层原语扩展（语义与场景图）**
  - [16.1 类别先验扩展前端权重 W 与关联：隔离不稳定类进入信息矩阵与静态 Map](./vol5_unified_extensions/ch16_semantic_priors_and_scene_graphs/01_semantic_weighting_and_association.md)
  - [16.2 停车场三策略定量对照：按类硬剔除、动态检测与联合估计的精度-退化权衡](./vol5_unified_extensions/ch16_semantic_priors_and_scene_graphs/02_parking_lot_ablation_insight.md)
  - [16.3 Map 原语向上扩展：物体级几何原语与时空 4D 场景图](./vol5_unified_extensions/ch16_semantic_priors_and_scene_graphs/03_object_primitives_and_4d_scene_graph.md)
- **第 17 章　Map 原语与外观残差扩展（面元、3D 高斯与自适应纹理）**
  - [17.1 承接第 7/14 章：把地图原语扩展到面元与 3D 高斯，引入可微渲染残差](./vol5_unified_extensions/ch17_surfels_3dgs_and_appearance/01_extending_map_primitives_and_residuals.md)
  - [17.2 实时 SLAM 里的几何骨架与外观表达解耦：LIV-GaussMap 与 Gaussian-LIC 的防漂移架构](./vol5_unified_extensions/ch17_surfels_3dgs_and_appearance/02_geometry_appearance_decoupling.md)
  - [17.3 自适应纹理与面元前沿路标（严格区分已发表工作与 2026 预印本）](./vol5_unified_extensions/ch17_surfels_3dgs_and_appearance/03_anisotropic_texture_and_frontier_map.md)
- **第 18 章　隐藏参数标定、模型自洽评测与全书收束**
  - [18.1 把固定常数纳入状态：外参 T_IL, T_CL 与时间偏移的时空标定](./vol5_unified_extensions/ch18_calibration_evaluation_and_outlook/01_spatiotemporal_calibration_as_state.md)
  - [18.2 不自欺欺人的评测方法论：ATE/RPE 对齐陷阱、NEES 一致性与留出几何评测](./vol5_unified_extensions/ch18_calibration_evaluation_and_outlook/02_rigorous_evaluation_and_nees.md)
  - [18.3 全书收束：同一母式下的五卷全貌与尚未解决的开放问题](./vol5_unified_extensions/ch18_calibration_evaluation_and_outlook/03_unified_synthesis_and_open_problems.md)

---

## 四、附录与纯 NumPy 数值验证脚本

正文之外，附录提供统一符号与论文索引，验证脚本用于复现各章的数值结果。

- [附录 A：全书统一符号表、矩阵维度规范与常用恒等式](./appendix_a_math_and_symbols.md)
- [附录 B：两级论文主线与延伸查阅总表](./appendix_b_backbone_papers.md)
- 配套纯 NumPy 验证脚本位于 [verify/run_all.py](./verify/run_all.py)（不依赖 SciPy），覆盖五卷 18 章的核心推导与反例数值核对（[verify_vol1.py](./verify/verify_vol1.py) 至 [verify_vol5.py](./verify/verify_vol5.py)）。在教材根目录下运行以下命令，可复现全书的数值对照：

```bash
python3 verify/run_all.py
```

其中 `verify/observe.py` 和 `verify/check_sensors.py` 对应 §2.5，分别复算视觉与惯性、卫星与车轮的观测。`verify/check_estimation.py`、`verify/check_matching.py`、`verify/check_map.py` 检查滤波与因子图、几何匹配和地图优化中的公式。它们均由 `run_all.py` 调用。

### 插图与离线阅读

- 拓扑与流程图使用 Mermaid。直接阅读 Markdown 时可由支持 Mermaid 的阅读器绘制。离线 HTML 将书中用到的流程图语法转换为 SVG，点图可放大。
- 几何图由 `figures/draw_*.py` 生成，需安装 NumPy、Matplotlib 和中文字体。双目参考视差、标定及出处见 [data/SOURCE.txt](data/SOURCE.txt)。停车场图使用 [DCReg 第 1976 帧](https://github.com/JokerJohn/DCReg/tree/8ce8451b15491a4bbe17cf85ab02a8bed6696861/DCReg/data/Parking-Lot-example)。重绘时将该目录中的 PCD 和位姿文本放在同一文件夹，运行 `python3 figures/draw_parking.py 数据目录`。其余绘图脚本不需要额外数据。
- 重建单文件读本可在根目录运行 `python3 render.py`，依赖 Python 3.10+、markdown-it-py 3、Node.js、Graphviz 的 dot 命令和中文字体。读本默认打开 §2.5，左上角书名返回全书目录。
