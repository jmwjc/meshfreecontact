# programs — 接触算法算例主程序

一工况一文件：`src/bin/<case>.rs`，与 `ansatz` 的「编译期确定选择」约定一致
（单元、积分规则、算子、输出格式都写死在算例源码里，不做运行时分支）。

- 离散核心（形函数、积分、组装算子）在 `../../ansatz`，本包通过 path 依赖引用。
- 求解、约束施加流程、后处理输出都写在算例里（ansatz 不拥有求解器）。

## 运行

```bash
cd programs
cargo run --offline --release --bin p0_patchtest_elasticity        # n = 8
cargo run --offline --release --bin p0_patchtest_elasticity -- 32  # n = 32
```

> 本机 crates.io 索引偶发超时、且 `faer` 依赖的 `private-gemm-x86 0.1.20` 已被 yank，
> 全新解析会失败；`Cargo.lock` 从 `~/Documents/ansatz/Cargo.lock` 复制而来（pin 住可用版本），
> 改动依赖时请在能联网时更新锁文件。`target/`、`runs/` 已 gitignore。

## 已建立

| bin | 阶段 | 内容 | 验收 |
|---|---|---|---|
| `p0_patchtest_elasticity` | P0 | 平面应变线弹性 patch test（结构化 Quad4，罚函数 Dirichlet，稀疏 Cholesky） | 线性场精确复现到罚误差地板（~E/α≈5e-5，不随加密下降） |
| `p1a_bar_wall_penalty` | P1a | 1D 杆撞刚性墙：单侧罚接触 + 活动集外循环（复用 `bar::*`，ansatz 零改动） | 与闭式解（$P_{cr}=EA g_0/L$、$\delta=(PL/EA-g_0)/(1+\varepsilon L/EA)$）误差 <1e-6；扫 ε 得穿透 $\propto1/\varepsilon$ |

## 约定

- 输出一律先 `println!` 关键指标，后续需要沉淀时再写 `runs/<stage>/<case>/metrics.json`（目录已预留，不入库）。
- 新算例优先复制最接近的旧算例改参数，不先造通用 CLI；同一段代码重复到第 3 次再抽成 `src/lib.rs` 里的公用函数或沉淀进 `ansatz`。
- 网格文件放 `msh/`；需要 GMSH 读取时用 `#[path = "../../../ansatz/segments/gmsh.rs"] mod gmsh;` 引入该代码段。
- 接触相关算子（罚函数、活动集、摩擦返回映射、搜索）按 `implementation-plan.md` §2 的规划进 `ansatz`（`src/contact/` 与 `src/operation/contact.rs`），本包只消费。
