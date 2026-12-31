# 1D 杆撞墙（P1a）：最简接触算例

> 对应程序：`programs/src/bin/p1a_bar_wall_penalty.rs`
> 运行：`cd programs && cargo run --offline --release --bin p1a_bar_wall_penalty`
> 口径：与综述一致，间隙分离为正 $g_N\ge 0$、受压为正 $\lambda_N\ge 0$、$g_N\lambda_N=0$。
> 目标：在 1D 下把「单边约束 + 活动集 + 罚参数」跑到解析可对照、可复现的最小闭环——它不需要投影、法向、搜索和界面积分，因此能把注意力全部放在互补条件上。

---

## 1 物理模型与符号

一根等截面弹性杆，长度 $L$，轴向刚度 $EA$，沿 $x$ 轴放置：

- **左端固定**：$x=0$，$u(0)=0$（程序里用罚函数施加，$\alpha_{\text{fix}}$ 很大）；
- **右端受集中拉力**：$x=L$ 处 $P>0$（向 $+x$ 方向拉）；
- **刚性墙（障碍）**：位于 $x=W=L+g_0$，$g_0\ge 0$ 为初始间隙；墙不可变形、不可穿透；
- 杆上每个节点 $i$ 都有法向间隙（1D 里就是沿 $x$ 的距离）：
  $$g_{N,i}(u)=W-(x_i+u_i)$$
  接触（活动）当且仅当 $g_{N,i}<0$，此时法向接触力 $\lambda_i=-\varepsilon_N g_{N,i}\ge 0$ 指向 $-x$。

位移场：节点 $i=0,\dots,n$，$x_i=i h$，$h=L/n$；未知量 $u_i$。

---

## 2 示意图（ASCII）

### 2.1 几何与边界条件

```
                   1D linear elastic bar: axial stiffness EA, n Seg2 elements
  fixed end
  u_0 = 0
    #
    #----o----------o----------o--------- ... ---------o----------o
    #   x_0        x_1        x_2                    x_{n-1}    x_n = L
    #   (n=0)      (n=1)      (n=2)        ...         ...      (n=n)
   x=0                                                        |
                                                              |
                                                              v  u_tip  (tip displacement, +x)
                                                              
                                                              P --->   (tip load, +x)
                                                              |      |
                                                              v      |
   the rigid wall sits beyond the bar tip at x = W = L + g0         |
                                                                     |
        bar tip                                                      |
          [o]  |<------------------------ g0 ------------------->|  |||
   ----------+-----------------------------------------------------+--|||-------------> x
          x = L                                                 x = W   ||| rigid wall
                                                                        ||| (no penetration)

   unknowns : u_0 .. u_n   (one scalar per node; u_0 = 0 imposed by penalty)
   spacing   : h = L / n,  x_i = i * h
   gap       : g_N,i = W - (x_i + u_i)     separation positive (review convention)
   contact   : g_N,i < 0  ->  lambda_i = -eps_N * g_N,i >= 0  (points to -x)
```

### 2.2 接触/分离两种状态（符号约定与综述一致）

```
        SEPARATED (g_N > 0, lambda = 0)          CONTACT (g_N <= 0, lambda >= 0)

               tip o                                    tip o
                   |                                        |== lambda  (wall pushes -x)
                   |                                        |
                   | g_N = W - (x_n + u_n) > 0              | contact: g_N = 0 (exact)
                   |                                        |          g_N = -g_pen < 0 (penalty)
        -----------+------------ wall x = W     -----------+------------ wall x = W
        no reaction                              g_N * lambda = 0  (complementarity)
```

### 2.3 罚函数 + 活动集外循环

```
           +----------------------------------------------------------------+
           | (W, P, eps_N) given; start with empty active set A = { }       |
           +----------------------------------------------------------------+
                                         |
                                        v
           +----------------------------------------------------------------+
           | assemble  K = K_bar + alpha_fix (fixed end)                    |
           |             + sum_{i in A} eps_N * e_i e_i^T                   |
           |          F = P + sum_{i in A} eps_N * (W - x_i) * e_i          |
           +----------------------------------------------------------------+
                                         |
                                        v
           +----------------------------------------------------------------+
           | solve K u = F   (sparse Cholesky, lower-triangle storage)      |
           +----------------------------------------------------------------+
                                         |
                                        v
           +----------------------------------------------------------------+
           | A_new = { i : g_N,i(u) = W - (x_i + u_i) < 0 }                 |
           +----------------------------------------------------------------+
                                        |
                                        A_new == A ?  -- no --> back to "assemble"
                                        |
                                       yes
                                        v
           +----------------------------------------------------------------+
           | output u_tip, g_pen = max(0, -g_N), lambda = eps_N * g_pen     |
           +----------------------------------------------------------------+
```

```
   one-sidedness: only nodes in A get the penalty term (u_i > W - x_i);
   a two-sided penalty would create a spurious adhesion force on separated nodes.
```

---

## 3 数学问题

连续形式（1D Signorini + 线弹性）：

$$\min_{u(x)} \ \frac12\int_0^L EA\,(u')^2\,\mathrm{d}x - P\,u(L)
\qquad \text{s.t.}\qquad g_N(u)=W-L-u(L)\ge 0 \ \ (\text{节点/端点处})$$

离散后是带不等式约束的二次规划：

$$\min_{u\in\mathbb{R}^{n+1}} \ \tfrac12 u^{\mathsf T} K u - f^{\mathsf T} u,\qquad
K_{ij}=\sum_{e}\int_{e} EA\,N_i' N_j'\,\mathrm{d}x + \alpha_{\text{fix}}\,\delta_{i0}\delta_{j0}$$
$$f_n = P,\qquad g_{N,i}(u) = W-x_i-u_i\ge 0,\qquad \lambda_i\ge 0,\qquad g_{N,i}\lambda_i=0$$

**罚函数 + 活动集**（程序采用）：对活动节点 $i\in A$ 施加单侧罚项

$$\Pi_c=\sum_{i\in A}\frac{\varepsilon_N}{2}\bigl(u_i-\bar u_i\bigr)^2,\qquad \bar u_i := W-x_i\ \ (\text{杆端到墙的位移})$$

它等价于刚度加 $\varepsilon_N$、载荷加 $\varepsilon_N\bar u_i$，正好是 `ansatz::operation::bar::point_displacement_penalty` 在点单元 `Poi1` 上的作用（程序里没有新增任何算子）。注意**必须单侧**：只有 $u_i>\bar u_i$ 的节点才进 $A$，否则会引入虚假的黏附拉力。

---

## 4 解析解（闭式对照）

**无接触时** 杆内轴力 $N=P$ 常数，$u(x)=Px/(EA)$，故 $u_{tip}=PL/(EA)$。
接触恰好发生的临界载荷由 $g_N=0$ 得

$$P_{cr}=\frac{EA\,g_0}{L}$$

**接触发生后**（$P>P_{cr}$），法向接触力 $\lambda\ge0$（墙对杆向左），平衡给出杆内轴力 $N=P-\lambda$：

$$u_{tip}=\frac{(P-\lambda)L}{EA},\qquad \lambda=\varepsilon_N\,(-g_N)=\varepsilon_N\left(u_{tip}-g_0\right)$$

联立得

$$\lambda=\frac{\dfrac{PL}{EA}-g_0}{\dfrac1{\varepsilon_N}+\dfrac{L}{EA}},\qquad
g_{\text{pen}}:= -g_N = u_{tip}-g_0=\frac{\dfrac{PL}{EA}-g_0}{1+\dfrac{\varepsilon_N L}{EA}}$$

三点值得记住：

1. $g_{\text{pen}} \sim 1/\varepsilon_N$（大 $\varepsilon_N$ 时 $g_{\text{pen}}\to0$ 且 $\lambda\to P-P_{cr}$）——这是"罚参数换精度"的最简量化；
2. 分母里的 $L/(EA)$ 是杆自身柔度：**有限罚误差不是单纯的 $1/\varepsilon_N$，还受结构柔度影响**；
3. $P<P_{cr}$ 时 $\lambda=0$——活动集是**离散开关**，解随 $P$ 非光滑（$P=P_{cr}$ 处导数跳变）。

---

## 5 程序实现要点

| 项 | 取值 / 做法 |
|---|---|
| 单元 | $n=10$ 个 `Seg2<1>` 线性杆单元，$h=L/n$ |
| 左端固定 | `point_displacement_penalty(&[Poi1(0)], α_fix=1e10, 0.0)` |
| 右端拉力 | `point_load(&[Poi1(n)], [P])` |
| 接触罚项 | 对 $i\in A$ 调 `point_displacement_penalty(&[Poi1(i)], ε_N, W-x_i)` |
| 求解 | `SparseColMat::sp_cholesky(Side::Lower)`（刚度只产下三角） |
| 收敛判据 | 活动集 $A$ 不再变化（本算例 1–2 次即稳定，上限 50 次断言） |
| 符号约定 | $g_{N,i}=W-(x_i+u_i)$，穿透 $g_{\text{pen}}=\max(0,-g_{N})$，$\lambda=\varepsilon_N g_{\text{pen}}$ |

**为什么 1D 不需要给 `ansatz` 加东西**：罚接触项就是"在某个点把位移罚到指定值"，已有 `point_displacement_penalty` 足够；单侧性由算例里的活动集循环负责。等 P1b/P1c 的 KKT 组装重复到第 3 次，再决定是否下沉进 `ansatz`。

---

## 6 验证结果（实跑）

参数：$L=1$，$EA=100$，$n=10$，$g_0=0.002$，故 $P_{cr}=EA g_0/L=0.2$。

**载荷—活动集扫描**（$\varepsilon_N=10^6$）：

| $P$ | 活动集 $A$ | 迭代 | $u_{tip}$ | 自由解 $PL/EA$ | 穿透 $g_{\text{pen}}$ | 反力 $\lambda$ |
|---|---|---|---|---|---|---|
| 0.1 | $\varnothing$ | 1 | 1.000000e-3 | 1.000000e-3 | 0 | 0 |
| 0.2 | $\{10\}$ | 2 | 2.000000e-3 | 2.000000e-3 | 1.998e-15 | 0（临界恰好接触） |
| 0.5 | $\{10\}$ | 2 | 2.000300e-3 | 5.000000e-3 | 3.000e-7 | 0.3000 |

**罚参数扫描**（$P=0.5$，接触活动）：

| $\varepsilon_N$ | 穿透 $g_{\text{pen}}$ | 闭式 $g_{\text{pen}}$ | 相对误差 | 反力 $\lambda$ |
|---|---|---|---|---|
| $10^0$ | 2.970297e-3 | 2.970297e-3 | 1.7e-8 | 0.002970 |
| $10^1$ | 2.727273e-3 | 2.727273e-3 | 1.6e-8 | 0.027273 |
| $10^2$ | 1.500000e-3 | 1.500000e-3 | 1.2e-8 | 0.150000 |
| $10^3$ | 2.727273e-4 | 2.727273e-4 | 7.6e-9 | 0.272727 |
| $10^4$ | 2.970297e-5 | 2.970297e-5 | 6.8e-9 | 0.297030 |
| $10^5$ | 2.997003e-6 | 2.997003e-6 | 6.7e-9 | 0.299700 |
| $10^6$ | 2.999700e-7 | 2.999700e-7 | 6.9e-9 | 0.299970 |
| $10^7$ | 2.999970e-8 | 2.999970e-8 | 9.2e-9 | 0.299997 |

结论（PASS）：所有罚参数下与闭式解相对误差 $\sim10^{-8}$，精度上限由固定端罚函数 $\alpha_{\text{fix}}$ 的地板决定（与 P0 patch test 同一现象）。

---

## 7 这个算例揭示的问题（后续阶段的动机）

1. **精度—参数权衡**：穿透 $g_{\text{pen}}\propto1/\varepsilon_N$ 单调下降，但罚参数越大系统条件数越差（1D 尚可忽略，2D 会被放大）；"罚参数该取多大"没有与网格/材料无关的统一答案。→ P1c 用乘子消除穿透，回到这个权衡做对照。
2. **单侧性只能靠活动集**：写双边罚项会在分离节点上产生虚假黏附力（`P=0.1` 时若不筛活动集，结果直接错）。→ 活动集更新就是非光滑求解的最简形态，多约束（P1b）会出现 flip-flop。
3. **解对载荷非光滑**：$P_{cr}$ 左右导数跳变、接触状态是离散开关；用牛顿法解它是"错工具"——这正是综述 §1.3 里"接触首先是互补问题"的最简体现。→ P1c 实现 PDASS / 半光滑 Newton。
4. **1D 覆盖不到的东西**：投影不唯一、法向不连续、压力锯齿、非匹配网格、界面积分——这些从 2D（P4/P5）才开始出现，不能把 1D 的"好"外推。

---

## 8 复现命令与预留接口

```bash
cd programs
cargo run --offline --release --bin p1a_bar_wall_penalty
```

- 网格/载荷/罚参数写死在算例源码里（`ansatz` 的"一工况一文件、编译期确定选择"约定）。
- 若要扫参数，复制本算例后改常量，不要加运行时 CLI 选项。
- 记录规范见 `implementation-plan.md` §7：输出指标字段（`max_penetration`、`reaction_sum`、`active_set_iters`、`wall_time_s`…）。
