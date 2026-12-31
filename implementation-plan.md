# 接触算法实现方案（Rust：`ansatz` 核心库 + `programs` 主程序）

> 配套综述：[`有限元接触问题研究综述/有限元接触问题研究综述.md`](有限元接触问题研究综述/有限元接触问题研究综述.md)
> 口径与综述一致：分离为正，间隙 $g_N\ge 0$；受压为正，法向力 $\lambda_N\ge 0$；$g_N\lambda_N=0$。
> 路线不变：**每阶段 = 最小实现 + 解析/半解析基准 + 故意失败实验 + 一页结论**，用最小代码把综述 §5/§7 的重难点复现成可测量的坏现象，再据此选题。

---

## 0 结论与分工

| 放哪里 | 放什么 | 不放什么 |
|---|---|---|
| `~/Documents/ansatz`（核心库，唯一对外库） | 离散近似层：接触**运动学**（投影、间隙、法向/切向）、**接触对搜索**（消费 `spatial::SpatialIndex`/`Aabb`）、**接触组装算子**（罚/乘子耦合/摩擦返回映射的残差与切线，返回 `Triplets`/`Doublets`）；后续的有限应变算子、质量算子、无网格形函数 | 求解流程、活动集外层循环、载荷步控制、时间积分、CLI、输出格式、VTK/CSV |
| `contact/programs`（本目录，`src/bin/*.rs`） | 一工况一文件的算例：拼装配 → 集合 `Triplets` → faer 求解 → 指标打印/输出；活动集/半光滑 Newton/Newmark 等**外层迭代在主程序里** | 形函数、积分、单元级物理（这些若发现缺失应补进 `ansatz`） |

理由：与 `ansatz` 现有契约一致——核心库只负责"近似 + 积分 + 组装"，约束施加流程与求解器都在算例代码里；且接触的接触对搜索/投影是纯几何，正好可以放在 `src/contact/` 与 `src/spatial/` 并列。

**两条硬规矩**

1. 一次只加一个新机制（不要 大变形 + 摩擦 + Mortar + 半光滑 Newton 同时上）。
2. 每个算例固定输出一组指标（§7），失败算例也留档。

---

## 1 `ansatz` 现状与接口契约（已核验，2026-12）

- crate `ansatz 0.4.0`，edition 2024，`rustc 1.88.0`；`cargo build --lib` 通过（1.6 s）。
- 依赖 `faer 0.24.4`（默认稀疏后端），可选 `dhat`/`rayon`。
- 已实现：`element/{seg2,tri3,quad4,poi1,crtri3,crtet4,p0tri3,rttri3,tet4}`、积分规则标记类型（`GaussLegendre1D`/`Dunavant`/`TensorProductQuad`/`Keast`/`TensorProductHex`/`Point`、`FullIntegration`/`ReducedIntegration`）、`operation/{bar,heat,elasticity}`（刚度、体力、面力、罚函数、**拉格朗日乘子边界条件** `displacement_lagrangian`/`temperature_lagrangian`、L²/能量误差、应力应变恢复）、`spatial::{Aabb, SpatialIndex}`（均匀网格，注释明确"backend 可换 BVH"）、`sparse_vector::Doublet`。
- 边界：`io/mod.rs` 已删除，GMSH 读取在仓库根 `segments/gmsh.rs`（算例用 `#[path]` 引入，不进 crate）。
- 约定（不能破）：`Variable<D,C,P,N>`；算子返回 `Triplets`/`Doublets`，**对称刚度只产下三角**（配 `sp_cholesky(Side::Lower)`），鞍点/非对称必须全量（配 `sp_lu`）；不引入运行时 `dyn`/单元判别；物理式用指标求和写；源码/rustdoc 英文，提交信息中文 + Conventional Commits；`unwrap/expect/panic` 在 crate 里被 `deny`（公开路径用 `Result`）。
- ⚠️ 当前工作树有未提交改动（`PLAN.md`、`src/operation/elasticity.rs` 的乘子 BC、`src/element/{crtri3,crtet4}.rs`、`segments/gmsh.rs` 迁移、`tests/` 等）——**接触开发前先不碰这些文件，也先不提交**。
- 与本课题直接相关的两个既有件可复用：①`displacement_lagrangian` 的 `(G, Gᵀ, C)` 装配模式就是接触混合系统的现成范本（`sp_lu` 求解、全量 triplets）；②`p0tri3`/`rttri3`（P0/RT0 混合热）可作为 P4 的对偶乘子空间候选，不必从零造混合单元。

---

## 2 已建立：`programs/` 与 P0

```
contact/programs/
  Cargo.toml            contact-programs，ansatz = { path = "../../ansatz" }，faer 0.24.4
  Cargo.lock            从 ~/Documents/ansatz/Cargo.lock 复制（见 README 的 offline 说明）
  README.md             运行方式与约定
  .gitignore            /target, /runs
  src/bin/
    p0_patchtest_elasticity.rs    P0：平面应变线弹性 patch test（结构化 Quad4 + 罚函数 Dirichlet）
    p1a_bar_wall_penalty.rs       P1a：1D 杆撞刚性墙，单侧罚 + 活动集外循环（ansatz 零改动）
```

实跑（`cargo run --offline --release --bin p0_patchtest_elasticity -- n`）：

| n | 单元数 | L² 误差 | 能量误差(相对) | max 节点误差 | 时间 |
|---|---|---|---|---|---|
| 4 | 16 | 2.767e-5 | 3.928e-4 | 5.293e-5 | 1.3 ms |
| 8 | 64 | 2.776e-5 | 4.320e-4 | 5.245e-5 | 0.54 ms |
| 16 | 256 | 2.789e-5 | 4.654e-4 | 5.241e-5 | 1.4 ms |
| 32 | 1024 | 2.797e-5 | 4.956e-4 | 5.234e-5 | 5.5 ms |

结论：线性场精确复现，误差停在**罚函数边界条件地板**（$\sim E/\alpha\approx 10^{-4}$ 相对），加密不降——正是后续接触罚函数"有限罚参数必然穿透"的同一机制；P0 的验收容差按地板设（`nodal<1e-4, energy_rel<1e-3`）。

实跑 `p1a_bar_wall_penalty`（`L=1, EA=100, n=10, g0=0.002`，$P_{cr}=EA g_0/L=0.2$）：

```
P = 0.1: active = [],   iters = 1, u_tip = 1.000000e-3, penetration = 0, reaction = 0
P = 0.2: active = [10], iters = 2, u_tip = 2.000000e-3, penetration = 2.0e-15（临界恰好接触）
P = 0.5: active = [10], iters = 2, u_tip = 2.000300e-3, penetration = 3.000e-7, reaction = 0.3000
eps sweep (P=0.5): 1e0 → δ=2.970e-3, λ=0.00297; 1e3 → δ=2.727e-4, λ=0.2727;
                   1e7 → δ=2.99997e-8, λ=0.299997；与闭式解相对误差 ~1e-8
verdict: PASS
```

要点：①活动集外循环 1–2 次即稳定；②穿透 $g_{\text{pen}}\propto 1/\varepsilon$、反力趋近 $P-P_{cr}=0.3$——"精度 vs 罚参数"的 1D 原型；③固定端也用罚函数，因此精度上限是 $E/\alpha$ 地板（与 P0 同一现象）；④不接触的节点不能被罚（否则产生虚假黏附力）——单侧性必须靠活动集，不能用双边罚项代替。

> 环境注意：本机 crates.io 索引超时，且 `faer` 依赖的 `private-gemm-x86 0.1.20` 已被 yank，**新解析依赖会失败**。故 `programs/Cargo.lock` 从 ansatz 复制 pin 版本，命令加 `--offline`。要改依赖需在能联网时做。

---

## 3 `ansatz` 侧要新增什么（按阶段）

> 下表的模块/函数名是**提案**，按你的偏好先列出来等你确认，不自行落地命名；每个阶段只加其所需，不预先铺 。

| 阶段 | `ansatz` 新增（提案） | `programs` 算例 | 验收指标 |
|---|---|---|---|
| **P1** 最简接触（小变形无摩擦） | **先做 1D，见 §3.1**（`ansatz` 零改动，全用 `bar::*` + `Poi1`）；2D 才需要 `src/contact/kinematics.rs`（`project` 点→主面最近点，返回 `xi, gap, normal, tangent`；`gap>=0` 为分离）、`src/contact/search.rs`（`candidates`，先暴力再 `SpatialIndex`）、`src/operation/contact.rs::penalty_nts(facets, u, eps_n)`（下三角，配 Cholesky） | `p1a_bar_wall_penalty`（已完成）、`p1b_*`、`p1c_*`、`p1d_friction_bar`（1D，见 §3.1）；之后才是 `p1_hertz`（2D） | 1D：闭式解吻合到罚地板；活动集/翻摆动可复现。2D：$a,p_0$ 误差 <5%；穿透 $\propto 1/\varepsilon_N$；压力锯齿图 |
| **P2** 约束施加升级 | `operation/contact.rs::lagrangian_nts(...) -> TripletsAndDoublets`（全量，配 `sp_lu`，复用 `displacement_lagrangian` 的 G/Gᵀ 装配模式）；**活动集/半光滑 Newton 外层循环放主程序**（不属于 crate） | `p2_hertz_active_set`、`p2_flipflop` | 穿透→1e-12；活动集正确时 Newton 局部二次；flip-flop 可复现 |
| **P3** 摩擦 | `src/contact/friction.rs`：Coulomb 返回映射（纯函数，历史状态由主程序持有并传入 `&[f64]`）+ 一致切线；`operation/contact.rs::coulomb_nts(...)`（**非对称，全量 triplets**） | `p3_slider`（刚性平面滑块，$\mu P$ 饱和 + 往复路径）、`p3_cattaneo`（部分滑移，黏着半径 $c=a(1-Q/\mu F)^{1/3}$） | 切线有限差分误差 <1e-6；黏着半径吻合；路径依赖记录 |
| **P4** 非匹配界面与压力质量 | 段—段/Mortar 需要界面积分重叠分段工具（`src/contact/overlap.rs` 提案）+ 双正交乘子空间（可先复用 `p0tri3`/`rttri3` 的模式） | `p4_patchtest_contact`（常压力、网格比 1:1/2:1/3:1）、`p4_nts_vs_mortar` | 常压力传递误差；压力锯齿对比；反力/力矩平衡；条件数 |
| **P5** 大变形 / 大滑移 / 自接触 | 有限应变算子（StVK/Neo-Hookean `stiffness` 新算子，指标求和写）；当前构形投影与法向更新；搜索升级为 BVH（`spatial::SpatialIndex` 的 backend 已是"可换 BVH"设计） | `p5_indentation_large`、`p5_self_contact` | 搜索召回 100%（对暴力校验）；最大穿透、能量/外力功、Newton；搜索耗时占比 |
| **P6** 动力 | `operation::contact` 的质量/阻尼项如缺则补 `elasticity::mass`（当前无） | `p6_bar_impact`（1D 弹性杆撞墙，解析波系）、`p6_bounce` | 总能量误差、动量、回弹速度、时间步收敛 |
| **P7** 无网格 | 见 §4 的接口问题：MLS/RKPM 形函数 + 背景积分/节点积分 + 稳定化 | `p7_hertz_meshfree`、`p7_slide_oscillation`（同基准 FEM vs 无网格振荡对比） | 一致性检验（多项式再生误差 ~1e-14）；振荡幅度对比；稳定化参数扫描 |

---

## 3.1 1D 起步子路线（先做）

**为什么先 1D**：间隙是一个标量、法向方向固定（+x）、没有投影/法向计算/接触搜索/界面积分。于是注意力全部落在综述 §1、§5.1 最核心的那几件事上：**互补条件、活动集、罚参数与穿透、乘子/半光滑 Newton、摩擦返回映射与路径依赖**。
**1D 故意不覆盖**：投影不唯一、法向不连续、压力锯齿、非匹配界面传压、表面求积——这些 2D 才出现（留到 P4/P5）。不要把 1D 的"好"外推成"二维也这样"。

| 子步 | 内容 | ansatz 依赖 | 解析对照 | 验收 |
|---|---|---|---|---|
| **P1a**（已完成）单杆撞墙 | 1D 杆 [0,L] 左端固定、右端集中力 P，刚性墙在 $L+g_0$；单侧罚 + 活动集外循环（节点 2 行代码） | **零改动**：`bar::stiffness / point_load / point_displacement_penalty` + `Poi1` | $u_{tip}=PL/(EA)$；$P_{cr}=EA g_0/L$；$g_{\text{pen}}=(PL/(EA)-g_0)/(1+\varepsilon L/(EA))$，$\lambda=\varepsilon g_{\text{pen}}$ | 罚扫 1e0–1e7 与闭式误差 <1e-6（已过）；穿透 $\propto 1/\varepsilon$ |
| **P1b** 多约束活动集 | 串联 2–3 根杆 + 多个初始间隙 → 活动集组合（none/left/right/both）；枚举全部活动集得精确解 | 算例内组装小稠密 KKT（≤ 几十自由度，不建新算子） | 枚举活动集唯一解 | 惩罚解随 $\varepsilon$ 趋于枚举解；**flip-flop** 与载荷步 1→10 的影响可复现 |
| **P1c** 乘子 / 半光滑 Newton | 同一问题换 KKT：点乘子 + 活动集（PDASS）与半光滑 Newton（FB/min），对比罚函数 | 1D 算例内直接做（先不进 crate；稳定后再考虑下沉） | 穿透 → 1e-12；活动集正确时二次收敛 | 迭代数、Newton 阶、约束冗余（节点重合）现象 |
| **P1d** 1D 摩擦杆 | 杆放在刚性摩擦基底上（每个节点库仑极限 $\mu q h$），端部受拉 → 黏着区 / 滑移区；再做往复加载 | 返回映射（纯函数）+ 一致切线（FD 校验） | 连续极限：$T(x)=T_0-\mu q x$，滑移区长度 $x_s=T_0/(\mu q)$；$x_s<L$ 时剩余段黏着 | 切线 FD <1e-6；网格加密下 $x_s$ 收敛；往复加载路径依赖 |

> 先例：P1a 已经验证了“**1D 不需要给 ansatz 加任何东西**”——罚接触项就是 `point_displacement_penalty` 在活动节点上、指定值 $\bar u = W - x_i$（即 $\tfrac12\varepsilon(u-\bar u)^2$，$u>\bar u$ 一侧由活动集开关）。等 1D 的算子形式稳定（尤其 P1b/P1c 的 KKT 组装被写第 3 次）再决定是否下沉到 `ansatz`，避免过早定接口。

---

## 4 需要你拍板的接口决定（定了我再动手）

1. **接触模块归属**：新开 `src/contact/{mod,kinematics,search,friction}.rs` + `src/operation/contact.rs`，还是全部并进 `src/operation/contact.rs`？（我倾向前者：几何/搜索不是算子。）
2. **对称约定**：罚/法向乘子接触的切线对称 → 继续"只产下三角"（Cholesky）；摩擦非对称 → 全量（`sp_lu`）。要不要拆成 `penalty_nts`（下三角）与 `friction_nts`（全量，文档注明），还是在 `contact` 模块统一"全量 + 文档注明用 LU"？（与 `elasticity::stiffness` 的下三角契约对齐更安全。）
3. **搜索与算子的分工**：建议 `search.rs` 产出候选对（纯几何），算子只消费对列表；换网格/换搜索不改算子。若你想把搜索放进算子内部，需要重定签名。
4. **历史状态怎么传**：摩擦历史（切向量/黏着标志）建议由主程序以 `&[f64]` 切片传入算子、算子返回残差+切线、状态更新放主程序（保持 crate 无状态）。同意吗？
5. **无网格入口**：`Element<D,P,N>` 的 `N` 是编译期常量，容纳不了"可变邻域点个数"的 MLS/RKPM 支撑集。要么 (a) 新增 `Approximation` trait（返回 `Vec` 形函数，无 `N` 泛型）专门给无网格；要么 (b) 固定最大邻域 `NMAX` 的固定长数组 + 掩码。这个决定影响 P7 全部，建议 P5 之后再定，但先记在这。

---

## 5 阶段故障实验（每阶段必做，用来找研究点）

- **P1（1D 先做）**：①扫 $\varepsilon_N$ 跨 4 个量级 → 穿透 $g_{\text{pen}}\propto 1/\varepsilon_N$、反应力趋于 $P-P_{cr}$（1D 已做，见 §3.1）；②多约束串联杆：错活动集/抖动 → flip-flop、载荷步 1→10 结果是否相同；③罚 vs 乘子：穿透 vs 迭代数；④摩擦杆：黏着/滑移分区、切向切线 FD、往复加载的路径依赖。
- **P1（2D 才做）**：加密网格/改积分点数 → 节点力压力云图锯齿；主从互换后 $a,p_0$ 漂移（1D 无此现象：1D 无投影、法向固定、无界面求积）。
- **P2**：①错初始活动集 → flip-flop 迭代历史；②主从节点重合 → $B$ 行线性相关 → 鞍点奇异/压力振荡；③罚+活动集 vs 纯乘子条件数与迭代对比；约束数 > 自由度数时的冗余。
- **P3**：①去掉切线的非对称/法向随切向变化项 → Newton 从 ~5 次涨到几十次；②小 $\mu$、近零滑移 → 黏滑振荡、换路径看解是否不同；③记录多解/分岔迹象（不求全解）。
- **P4**：3:1 网格比下 NTS 压力锯齿 vs 段—段/Mortar 平滑压力的同图对比（最经典的"新界面离散"动机图）。
- **P5**：①故意让包围盒漏掉近接触候选 → 漏检→穿透/不收敛（提高 Newton 精度无法补救）；②角点/近平行边投影不唯一→法向跳变污染切线；③去掉切线几何项→Newton 退化。
- **P6**：罚刚度大 → 显式稳定步长骤减；耗散参数 vs 回弹精度（"耗散大就稳定"但回弹速度被吃掉）。
- **P7**：C0-FEM vs 无网格表面的滑动接触力振荡（同网格、同罚/Lagrange）；支持域/稳定化参数扫描 → 形函数病态/伪零能模态/接触区硬化；无网格 Dirichlet 乘子与接触乘子共用空间的近奇异。

---

## 6 选题判据与候选方向

判据（照综述 §7.2 的证据要求）：现象可稳定复现（≥3 次/多网格）；根因能靠"只差一个机制"的前后对照证明；有解析/公开基准；有可量化指标（$a,p_0$、压力 $L^2$、条件数、迭代数、穿透、漏检率、能量误差、耗时）；**必须能写出失败案例**。

| # | 题目 | 承自 | 最小证据 |
|---|---|---|---|
| A | 光滑界面（无网格/高阶）抑制滑动接触压力振荡的**代价—收益** | P4+P7 | 同基准同网格同约束：NTS-C0 vs 无网格的振荡幅度、对支持域/罚参数的敏感性 |
| B | 无网格节点积分**稳定化 × 接触约束**耦合 | P7 | patch test + 压力 $L^2$ + 条件数 + 稳定化参数扫描 |
| C | **Nitsche 摩擦接触**（对称/非对称变体、参数选择） | P2+P3+P4 | Hertz + Cattaneo–Mindlin + patch test；Nitsche 参数规则；条件数/迭代对照 |
| D | 接触感知**降阶/代理**：新活动集外推失败量化 | P1–P3 | 训练分布外活动集的压力/黏滑/耗能误差 + 异常回退 |
| E | 大变形自接触**搜索召回与退化几何** | P5 | 召回率、漏检后果、BVH 成本 |
| F | 接触区/活动集的**后验误差与自适应** | P2+P4 | 残差/目标导向指标在 Hertz、滑块上的有效性 |

**建议**：P0→P3（约 4 周）打通并记两页现象日志；再按日志里最刺眼、最易复现的一条选 A 或 B（想直接做无网格）或 C（想练变分理论）。不要先做 D。

---

## 7 验证与记录规范

- 每算例先 `println!` 指标；需要横向对比时写 `programs/runs/<stage>/<case>/metrics.json`（已 gitignore），字段固定：
  `mesh{ nx, ny, elem }, params{ eps_n, mu, ... }, active_set_iters, newton_iters, linear_iters, max_penetration, reaction_sum, applied_force, force_balance_rel, pressure_L2_rel, a, p0_max, energy_error_rel, search_recall, wall_time_s`。
- 回归：能进 `ansatz` 的几何/算子写 crate 内 `#[cfg(test)]`（如投影的解析用例、切线有限差分）；算例级断言写在 `programs/src/bin/*.rs` 末尾（如 P0 的 `verdict: PASS/FAIL`）。
- 现象日志：`notes/P#.md`，每阶段三行：现象 / 根因（改哪一行验证的）/ 判断（能不能写、和谁比）。

---

## 8 里程碑（1 人，每周 ~15 h）

| 周 | 内容 | 检查点 |
|---|---|---|
| W1 | P0（已完成）+ P1 a/b（1D 罚接触、活动集） | P0 通过；`p1a` 闭式吻合；flip-flop 可复现 |
| W2 | P1 c/d（1D 乘子/半光滑 Newton、1D 摩擦杆）→ 然后进入 2D | 穿透 <1e-12；切线 FD <1e-6；黏着区长度吻合 |
| W2+ | 2D 投影/搜索/罚 NTS + Hertz | $a,p_0$<5%；穿透—条件数曲线；锯齿图 |
| W3 | P2 | 穿透 <1e-10；flip-flop 可复现 |
| W4 | P3 | 切线 FD <1e-6；$\mu P$ 与 Cattaneo 半径 |
| W5–6 | P4 + P5 | patch test；3:1 锯齿图；搜索召回 100% |
| W7 | P6 | 1D 撞墙能量/回弹指标 |
| W8–9 | P7a–c | 一致性检验；FEM vs 无网格振荡对比图；稳定化扫描 |
| W10 | 选题决策 | 按 §6 判据打分，写 2 页 proposal |

---

## 9 参考资料（按用途）

**书/综述**
- Wohlmuth, B. *Variationally consistent discretization schemes and numerical algorithms for contact problems*. Acta Numerica 20 (2011).
- Wriggers, P. *Computational Contact Mechanics*, 2nd ed., Springer, 2006；Laursen, T. A. *Computational Contact and Impact Mechanics*, Springer, 2002.
- Johnson, K. L. *Contact Mechanics*, CUP, 1985（Hertz / Cattaneo–Mindlin 解析式）；Barber, J. R. *Contact Mechanics*, Springer, 2018.
- Popp, A., Gee, M., Wall, W. A. *A finite deformation mortar contact formulation using a primal–dual active set strategy*. IJNME 79 (2009).
- Puso, M. A., Laursen, T. A. *A mortar segment-to-segment contact method for large deformation solid mechanics*. CMAME 193 (2004).
- Yang, B., Laursen, T. A. *A contact searching algorithm including bounding volume trees applied to finite sliding mortar formulations*. Comput. Mech. 41 (2008).
- Chouly, F., Hild, P. *A Nitsche-based method for unilateral contact problems: numerical analysis*. SIAM J. Numer. Anal. 51 (2013)；Chouly, Hild, Lleras, Renard 关于摩擦 Nitsche 的系列工作。
- Araya, R., Chouly, F. *Residual a posteriori error estimation for frictional contact with Nitsche method*. J. Sci. Comput. 96 (2023).
- Hesch, C., Betsch, P. *Transient three-dimensional contact problems: mortar method, mixed methods and conserving integration*. Comput. Mech. 48 (2011)；Dirani, Monasse, *An explicit pseudo-energy conservative scheme for contact between deformable solids*. IJNME (2023).
- Wriggers, Rust, Reddy, *A virtual element method for contact*. Comput. Mech. 58 (2016).
- **无网格**：Belytschko, Lu, Gu. *Element-free Galerkin methods*. IJNME 37 (1994)；Liu, G. R. *Mesh Free Methods: Moving Beyond the Finite Element Method*, 2nd ed., CRC, 2009；Belytschko 等 *Meshless methods: An overview and recent developments* (CMAME 1996)；检索词 `RKPM contact`、`meshfree large deformation contact`、`MPM contact`、`Nitsche meshfree contact`。
- **基准**：NAFEMS R0081 接触基准集；Ansys *Contact Technology Guide*。

**检索关键词**：`variationally consistent contact discretization`、`dual mortar contact`、`primal-dual active set contact`、`semismooth Newton contact`、`Nitsche friction contact`、`contact patch test`、`contact search BVH self-contact`、`energy-momentum contact`、`contact surrogate ROM`。
