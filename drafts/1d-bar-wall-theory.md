# 1D 杆撞墙：理论推导（离散、线性化、活动集/半光滑 Newton）

> 配套算例：`programs/src/bin/p1a_bar_wall_penalty.rs`；示意与数值结果见 `drafts/1d-bar-wall-case.md`。
> 约定与综述一致：分离为正 $g_N\ge0$，受压为正 $\lambda_N\ge0$，$g_N\lambda_N=0$；$\langle x\rangle:=\max(x,0)$。
> 全文把「罚函数」「拉格朗日乘子 / 活动集」「半光滑 Newton」「Nitsche」四种约束施加方式的**残差与一致切线**都写成 1D 可核对的形式。
> 符号约定：**虚位移**（检验函数/变分方向）一律记 $\delta u$，**变分与线性化**一律用 $\delta$ 表示（一阶变分 $\delta\Pi_\varepsilon$、二阶变分 $\delta^2\Pi_\varepsilon$、残差的线性化 $\delta R_\varepsilon$）；Newton 增量方向记 $\Delta u$；穿透量记 $g_{\text{pen}}:=\max(0,-g_N)$（不用 $\delta$，以免与变分符号冲突）。

---

## 0 符号与无量纲参数

| 量 | 含义 |
|---|---|
| $L$ | 杆长，$[0,L]$ |
| $EA$ | 轴向刚度（$E$ 模量，$A$ 截面面积） |
| $n$ | 单元数，$h=L/n$，节点 $x_i=ih$（$i=0,\dots,n$） |
| $u(x)$ | 轴向位移；节点值 $u_i:=u(x_i)$，$u_0=0$ 为固定端 |
| $P$ | 右端向 $+x$ 的集中拉力 |
| $W=L+g_0$ | 刚性墙位置，$g_0\ge0$ 为初始间隙 |
| $g_N$ | 法向间隙（标量场，1D 中退化为每节点一个数） |
| $\lambda$ | 法向接触力（墙对杆，指向 $-x$，受压为正） |
| $\varepsilon$ | 接触罚参数（应力/长度量纲；$k_c=\varepsilon$ 是接触刚度） |
| $\alpha_{\text{fix}}$ | 固定端罚参数（仅程序数值处理用） |
| $\Pi:=\dfrac{\varepsilon L}{EA}$ | **罚刚度比**（无量纲），后文所有罚解只依赖它 |
| $t(u):=EA\,u'(L)$ | 端部轴力（拉为正），$=P-\lambda$ 对精确解成立 |
| $\delta u$ | 虚位移（检验函数/变分方向），$\delta u\in V_h$ |
| $\delta$ | 变分/线性化符号：$\delta\Pi_\varepsilon$、$\delta R_\varepsilon$、$\delta^2\Pi_\varepsilon$ |
| $\Delta u$ | Newton 线性化增量方向 |
| $g_{\text{pen}}:=\max(0,-g_N)$ | 穿透量（法向间隙为负的量） |

---

## 1 连续问题

### 1.1 强形式

位移 $u\in H^1(0,L)$，满足

$$
\text{(平衡)}\quad -EA\,u''=0 \ \text{ on }(0,L),\qquad
\text{(固定)}\quad u(0)=0,\qquad
\text{(端部)}\quad t(u)=EA\,u'(L)=P-\lambda
$$

$$\text{(Signorini)}\qquad g_N := W-L-u(L)=g_0-u_n\ge 0,\qquad \lambda\ge 0,\qquad g_N\lambda=0.$$

接触只在端点 $x=L$ 处发生（杆体在 $x<W$），所以 1D 的接触区是一个点。

### 1.2 弱形式与变分不等式

令 $V=\{w\in H^1(0,L):w(0)=0\}$，对 $u,\delta u\in V$ 定义

$$
a(u,\delta u):=\int_0^L EA\,u'\,(\delta u)'\,\mathrm{d}x,\qquad \ell(\delta u):=P\,\delta u(L),
$$

可行集 $K:=\{w\in V:\ g_0-w(L)\ge 0\}$。连续问题是：求 $u\in K$ 使

$$
a(u,\delta u)-a(u,u)\ \ge\ \ell(\delta u)-\ell(u)
\qquad \forall\,\delta u\in V\ \text{使}\ u+\delta u\in K. \tag{VI}
$$

（即对所有可行虚位移 $\delta u$；等价写法是常见的 $a(u,v-u)\ge\ell(v-u)\ \forall v\in K$，其中 $v=u+\delta u$。）

**等价混合形式**：存在 $\lambda\ge0$ 使

$$
a(u,\delta u)-\ell(\delta u)+\lambda\,\delta u(L)=0\quad\forall\,\delta u\in V,\qquad g_0-u(L)\ge0,\quad \lambda\ge0,\quad \lambda\,(g_0-u(L))=0. \tag{M}
$$

> 由 (M) 取 $\delta u$ 集中在端点即可恢复 $a(u,\delta u)-\ell(\delta u)=-\lambda\,\delta u(L)$，即 $t(u)=P-\lambda$（一致）。
> (VI) 与 (M) 等价性：把 (M) 的等式代入 (VI)，注意 $\delta u(L)=v(L)-u(L)\le g_N$ 与 $\lambda\ge0$ 即得 (VI)。

**注**：约束 $g_N\ge0$ 定义在尖端（1D 中"接触面"退化为点），因此 $u$ 的试探空间本来就不必限制在 $K$ 里；把约束写进 $K$ 是变分不等式的写法，下面罚函数/乘子则在 $V$ 上求解再附加条件。

### 1.3 三种非线性（对应综述 §1.1）

1. **边界非线性**：活动/分离状态未知（$g_N\lambda=0$ 的非光滑切换）；
2. 本算例材料线性、几何小变形，故无 2/3 类非线性；后文把 2D 的推广点列在 §8。

---

## 2 空间离散（Galerkin）

### 2.1 网格、基函数、自由度布局

均匀网格 $x_i=ih$，$h=L/n$；线单元 `Seg2`（与 `ansatz::element::seg2::Seg2` 一致）：参考坐标 $\xi\in[-1,1]$，

$$
N_1(\xi)=\tfrac12(1-\xi),\qquad N_2(\xi)=\tfrac12(1+\xi),\qquad
N_1'=\tfrac{-1}{2},\quad N_2'=\tfrac{1}{2},\quad \frac{\partial \xi}{\partial x}=\frac{2}{h}=J^{-1},
$$

故物理梯度 $\nabla_x N_a = \pm \dfrac{1}{h}$（$a=1,2$），积分雅可比 $|J|=\dfrac h2$。

整体基函数是标准的"帽函数" $\phi_i$（$\phi_i(x_j)=\delta_{ij}$），离散位移

$$
u_h(x)=\sum_{i=0}^{n}u_i\,\phi_i(x),\qquad u_0=0\ \text{（强加）}.
$$

自由度布局：节点 $i$ 一个标量自由度，整体编号 $i$；矩阵维数 $n+1$（或消去 $u_0$ 后 $n$）。

### 2.2 单元刚度与组装

单元 $e=[x_i,x_{i+1}]$ 上的双线性形式（精确积分，2 点 Gauss 与解析积分一致）：

$$
k^{(e)}_{ab}=\int_0^h EA\,\frac{\partial N_a}{\partial x}\frac{\partial N_b}{\partial x}\,\mathrm{d}x
=\frac{EA}{h}\begin{bmatrix}1&-1\\-1&1\end{bmatrix},
$$

因为 $N_1'=-1/h$、$N_2'=+1/h$ 且 $\nabla_x N_a = \frac{2}{h}\cdot(\pm\frac12)$（`ansatz` 里由 `derivative_shape` 给出物理梯度，`jacobe` $=h/2$、权重和为 2，故 $EA\cdot(\pm\frac1h)^2\cdot\frac h2\cdot 2=EA/h$）。

按节点装配得（$u_0$ 暂未消去）三对角矩阵

$$
K=\frac{EA}{h}
\begin{bmatrix}
1&-1&&&\\
-1&2&-1&&\\
&\ddots&\ddots&\ddots&\\
&&-1&2&-1\\
&&&-1&1
\end{bmatrix}_{(n+1)\times(n+1)},
$$

各行和为零（刚体平移模态）。消去 $u_0=0$（只保留 $i=1..n$）：$K_f=\frac{EA}{h}\operatorname{tridiag}(2,2,\dots,2,1)$。
以 $n=2$ 为例：

$$
K_f=\frac{EA}{h}\begin{bmatrix}2&-1\\-1&1\end{bmatrix},\qquad h=\frac L2 .
$$

**只存下三角**（`ansatz` 约定，配 `sp_cholesky(Side::Lower)`）；若用乘子形成鞍点系统，需**补全对称**（转置项一起给）并改用 `sp_lu`。

### 2.3 载荷向量与固定端

集中力在节点 $n$：$f=P\,e_n$（`bar::point_load`，点单元 `Poi1`）。

固定端 $u_0=0$ 在程序里用罚函数施加（`bar::point_displacement_penalty`，即只往 $K$ 的 $(0,0)$ 元加 $\alpha_{\text{fix}}$、载荷项为 $\alpha_{\text{fix}}\cdot 0=0$）；这会在解中留下 $u_0\approx -P/(\alpha_{\text{fix}})$ 的 $O(1/\alpha_{\text{fix}})$ 误差——这就是 P0 patch test 与 P1a 里"罚地板"的来源，与接触罚参数无关。理论上本文一律按 $u_0=0$ 强加做分析；数值验证时把容差按 $1/\alpha_{\text{fix}}$ 放松（程序里取 $10^{10}$，闭式对照误差 $\sim10^{-8}$）。

### 2.4 离散间隙、候选集

节点 $i$ 的离散间隙与（单侧）接触力：

$$
g_i(u):=W-x_i-u_i,\qquad \lambda_i=\varepsilon\,\langle -g_i(u)\rangle,\qquad
\text{活动集 } \mathcal A(u)=\{i:\ g_i(u)<0\}=\{i:\ u_i>W-x_i\}.
$$

**1D 只有尖端节点 $n$ 可能进入 $\mathcal A$**：墙在 $x=W>L$，而对 $i<n$ 有 $x_i<L$；只要 $u_i<W-x_i$（线性解 $u_i\le u_n\le W-L+g_{\text{pen}}$）即分离。程序仍遍历所有节点计算 $\mathcal A$，以便 P1b 扩展到多墙/多杆。

离散化后的**有限维互补问题**（把 $\lambda_i$ 视为待定）：

$$
R_u:=K u-f+C^{\mathsf T}\lambda=0,\qquad
c_i(u):=u_i-(W-x_i)\ \le 0,\qquad \lambda\ge0,\qquad c^{\mathsf T}\lambda=0, \tag{DCP}
$$

其中 $C\in\mathbb R^{|\mathcal C|\times (n+1)}$ 是候选集 $\mathcal C$（1D 中 $C=e_n^{\mathsf T}$）的约束行。注意 $c=-g$，与综述的"$g\ge0$ 分离为正"一致。

---

## 3 罚函数法：能量、残差、一致切线（算子／弱形式）

> 本节统一用**算子（双线性型、线性泛函）**书写，不用矩阵—向量记号，与 `ansatz` 的指标/弱形式风格一致。约定：
> $$a(u,\delta u):=\int_0^L EA\,u'(\delta u)'\,\mathrm dx,\qquad \ell(\delta u):=P\,\delta u(L),\qquad \langle x\rangle:=\max(x,0),$$
> 离散空间 $V_h=\operatorname{span}\{\phi_1,\dots,\phi_n\}\subset V$（帽函数 $\phi_i(x_j)=\delta_{ij}$，$u_0=0$ 强加），节点值 $u_i:=u(x_i)$，记 $\bar u_i:=W-x_i$ 为节点 $i$ 到达墙所需的位移，候选集 $\mathcal C=\{1,\dots,n\}$。残差是 $V_h$ 上的线性泛函（即 $V_h$ 的对偶中的元素）：记 $R(u)\in V_h^*$ 表示 $R(u)[\delta u]$ 对一切虚位移 $\delta u\in V_h$。

### 3.1 罚泛函、残差算子

单侧罚泛函 $\Pi_\varepsilon:V_h\to\mathbb R$（只在穿透时产生能量；与综述 §2.2 的 $\tfrac12\varepsilon\langle -g_N\rangle^2$ 一致）：

$$
\Pi_\varepsilon(u)=\tfrac12\,a(u,u)-\ell(u)
+\frac{\varepsilon}{2}\sum_{i\in\mathcal C}\bigl\langle u_i-\bar u_i\bigr\rangle^2
$$

一阶变分（对虚位移 $\delta u\in V_h$ 取变分，用到 $\dfrac{\mathrm d}{\mathrm du}\tfrac12\langle x\rangle^2=\langle x\rangle$）：

$$
R_\varepsilon(u)[\delta u]:=\delta\Pi_\varepsilon(u)[\delta u]
=\underbrace{a(u,\delta u)-\ell(\delta u)}_{\text{杆（体积）项}}
+\sum_{i\in\mathcal C}\varepsilon\bigl\langle u_i-\bar u_i\bigr\rangle\,\delta u(x_i)
\tag{P}
$$

弱形式：求 $u\in V_h$ 使

$$
R_\varepsilon(u)[\delta u]=0\qquad \forall\,\delta u\in V_h .
$$

注意 $\langle x\rangle$ 在 $x=0$ 处不可导，但 $\tfrac12\langle x\rangle^2\in C^1$，所以 (P) 中的残差泛函是连续的；不可导性只出现在下一步的切线上。

把接触项按活动集 $\mathcal A(u)=\{i\in\mathcal C:\ u_i>\bar u_i\}$ 写开，分成双线性型与线性泛函两部分：

$$
R_\varepsilon(u)[\delta u]=\bigl[a(u,\delta u)-\ell(\delta u)\bigr]+\bigl[k_c(u,\delta u)-f_c(\delta u)\bigr],
$$
$$
k_c(u,\delta u):=\varepsilon\sum_{i\in\mathcal A(u)}u_i\,\delta u(x_i),\qquad
f_c(\delta u):=\varepsilon\sum_{i\in\mathcal A(u)}\bar u_i\,\delta u(x_i).
$$

与程序的逐项对应（完全在算子层面）：$a(\cdot,\cdot)$ 由 `bar::stiffness` 组装；$k_c$ 与 $f_c$ 就是“对每个活动节点调用 `point_displacement_penalty(ε, ū_i)`”——它在弱形式里恰好是 $+\varepsilon u_i\,\delta u(x_i)$（进双线性型）与 $-\varepsilon\bar u_i\,\delta u(x_i)$（进线性泛函）两项，不涉及任何矩阵结构。单侧性完全由 $\mathcal A(u)$ 的筛选承担。

### 3.2 一致线性化（切线双线性型）

对 (P) 再作一次变分（线性化）：增量方向记 $\Delta u\in V_h$，虚位移记 $\delta u\in V_h$。由链式法则

$$
\delta R_\varepsilon(u)[\Delta u][\delta u]
=a(\Delta u,\delta u)+\sum_{i\in\mathcal C}\varepsilon\,H\bigl(u_i-\bar u_i\bigr)\,\Delta u(x_i)\,\delta u(x_i),
$$

$$
H(x)=
\begin{cases}1,&x>0,\\ 0,&x<0,\end{cases}
\qquad(\text{Heaviside 广义导数；}x=0\text{ 为不可微点}).
$$

即把 $\sum_{i\in\mathcal C}$ 收敛到活动集上：

$$
\boxed{\ \delta R_\varepsilon(u)[\Delta u][\delta u]
\;=\;\delta^2\Pi_\varepsilon(u)[\Delta u,\delta u]
\;=\;a_\varepsilon(u;\,\Delta u,\,\delta u)
\;:=\;a(\Delta u,\delta u)+\varepsilon\sum_{i\in\mathcal A(u)}\Delta u(x_i)\,\delta u(x_i)\ }
\tag{T}
$$

$a_\varepsilon(u;\cdot,\cdot)$ 是 $V_h\times V_h\to\mathbb R$ 的**对称**双线性型（系数 $\varepsilon$ 只加在活动节点处，形如节点值的秩一项 $\varepsilon\,\gamma_i\otimes\gamma_i$，$\gamma_i(w):=w(x_i)$）。1D 单约束（$\mathcal A=\{n\}$ 或空）时只剩一个节点项：

$$
a_\varepsilon(u;\,\Delta u,\,\delta u)=a(\Delta u,\delta u)+\varepsilon\,H(u(x_n)-\bar u_n)\;\Delta u(x_n)\,\delta u(x_n).
$$

**Newton 迭代（弱形式）**：给定 $u^{(k)}$，求增量 $\Delta u\in V_h$ 使

$$
a_\varepsilon\bigl(u^{(k)};\,\Delta u,\,\delta u\bigr)=-R_\varepsilon\bigl(u^{(k)}\bigr)[\delta u]
\qquad \forall\,\delta u\in V_h,
\qquad
u^{(k+1)}=u^{(k)}+\Delta u .
$$

因为活动集固定时 $H$ 在该分支上为常数、$R_\varepsilon$ 关于 $u$ 仿射（1D 只有一个标量约束），**Newton 在活动集不再变化后一步到达该分支的精确解**；实际的 1–2 次迭代来自活动集切换：$u^{(0)}=0$ 时 $\mathcal A=\varnothing$，第一步解出自由解，若 $u(x_n)>g_0$ 才在第二步把节点 $n$ 激活。这正是程序日志里 `iters = 1`（不接触）／`2`（接触）的来源，可与 §5 的闭式互相核对。

**为什么不能两边罚**：若在 (P) 里去掉 $H(\cdot)$ 的单侧开关、把罚项写成双边 $\tfrac12\varepsilon(u_i-\bar u_i)^2$，则分离态 $u_i<\bar u_i$ 也有非零残差贡献 $+\varepsilon(u_i-\bar u_i)<0$（虚假黏附拉力），$R_\varepsilon=0$ 不再等价于 (M)。**单侧性只能靠活动集／Heaviside 开关**——1D 里立即可测：把 (P) 中的 $\langle\cdot\rangle$ 换成恒等，$P=0.1$（$P<P_{cr}$）的结果立刻错。

### 3.3 罚解的闭式（离散精确解）

1D 线性元能**精确**表示线性解，因此只要活动集是 $\{n\}$，离散解就满足 $u_{h,n}=\dfrac{(P-\lambda_h)L}{EA}$（杆柔度）与 $\lambda_h=\varepsilon(u_{h,n}-g_0)$。联立：

$$
\boxed{\ \lambda_h=\frac{\dfrac{PL}{EA}-g_0}{\dfrac1\varepsilon+\dfrac{L}{EA}}
=\lambda\,\frac{\Pi}{1+\Pi},\qquad
g_{\text{pen}}:=u_{h,n}-g_0=-g_N(u_h)=\frac{\dfrac{PL}{EA}-g_0}{1+\Pi},\qquad
\lambda:=P-P_{cr}=\frac{EA}{L}\Bigl(\frac{PL}{EA}-g_0\Bigr)\ \text{（真接触力）}\ }
$$

其中 $P_{cr}=EA g_0/L$，$\Pi=\varepsilon L/(EA)$。用无量纲形式：

$$
\frac{\lambda_h}{\lambda}=\frac{\Pi}{1+\Pi}\xrightarrow{\Pi\to\infty}1,\qquad
\frac{g_{\text{pen}}}{\lambda\,L/(EA)}=\frac{1}{1+\Pi}\xrightarrow{\Pi\to\infty}0,\qquad
\frac{u_n-g_0}{u_{\text{free}}-g_0}=\frac1{1+\Pi}.
$$

三点结论：

- 穿透 $g_{\text{pen}}\propto 1/\varepsilon$，但**不是** $\lambda/\varepsilon$ 而是被杆柔度 $L/(EA)$ 折减；
- 罚解与真解之误差**只依赖一个无量纲数 $\Pi$**（网格 $n$ 通过 $h$ 不进 $\Pi$——1D 中罚误差与网格无关，这是 1D 特有的）；
- 经典"罚参数取大"两难：$\Pi\to\infty$ 时 $g_{\text{pen}}\to0$，但切线型 $a_\varepsilon$ 的条件数（下节）随之线性增长。

### 3.4 条件数估计（1D，算子／Rayleigh 商写法）

不用矩阵，改用弱形式的 Rayleigh 商：对 $w\in V_h\setminus\{0\}$，

$$
\rho_a(w):=\frac{a(w,w)}{\|w\|^2_{L^2(0,L)}},\qquad
\mu_{\min}(a):=\min_{w\ne0}\rho_a(w),\quad
\mu_{\max}(a):=\max_{w\ne0}\rho_a(w),\quad
\kappa(a):=\frac{\mu_{\max}(a)}{\mu_{\min}(a)} .
$$

**未接触**（纯弹性型 $a$）：

- $\mu_{\min}(a)\to\dfrac{\pi^2EA}{4L^2}$：连续极限里 $-EA\,u''$ 配 $u(0)=0,\ u'(L)=0$ 的最小特征值；
- $\mu_{\max}(a)\approx\dfrac{12EA}{h^2}$：1D 线性元的标准估计（均匀网格上一致质量 $m(\phi_i,\phi_j)=\int\phi_i\phi_j$ 与 $a$ 的广义特征值谱上界 $12EA/h^2$）；
- 故 $\kappa(a)\approx\dfrac{48}{\pi^2}\,n^2\approx4.9\,n^2$。

**加罚后**（$\mathcal A=\{n\}$，即 $H=1$）：切线型是

$$
a_\varepsilon(\cdot,\cdot)=a(\cdot,\cdot)+\varepsilon\,\gamma_n\otimes\gamma_n,\qquad \gamma_n(w):=w(x_n),
$$

其中 $\gamma_n\in V_h^*$ 是节点点值泛函。两个事实：

1. $\mu_{\min}(a_\varepsilon)\ \ge\ \mu_{\min}(a)$（双线性型 $a(w,w)+\varepsilon\,(w(x_n))^2\ge a(w,w)$，单调）；
2. $\mu_{\max}(a_\varepsilon)\ \ge\ \sup_{w\ne0}\dfrac{\varepsilon\,w(x_n)^2}{\|w\|^2}=\varepsilon\,\|\gamma_n\|^2$，而点值泛函范数的平方

$$
\|\gamma_n\|^2=\sup_{w\ne0}\frac{w(x_n)^2}{\|w\|^2_{L^2}}\approx\frac{1}{\sqrt3\,h}
$$

（由一致质量下的离散 Green 函数达到，与连续 1D Green 函数在 $x=L$ 处的值 $1/\sqrt{3}$ 同阶）。

于是罚对条件数的贡献是 $\varepsilon\|\gamma_n\|^2\big/\mu_{\min}(a)\approx\dfrac{4\,\Pi\,n}{\sqrt3\,\pi^2}$，合起来

$$
\kappa(a_\varepsilon)\ \sim\ \max\Bigl(\frac{48}{\pi^2}n^2,\ \frac{4}{\sqrt3\,\pi^2}\,\Pi\,n\Bigr),\qquad \Pi=\frac{\varepsilon L}{EA}.
$$

数值例：$n=10$、$EA=100$、$L=1$、$\varepsilon=10^7$（$\Pi=10^5$）时 $\kappa(a_\varepsilon)\sim 2.3\times10^5$（弹性项只有 $\sim 4.9\times10^2$）。1D 里这无害（三对角、直接分解），2D 里 $\varepsilon$ 与 $EA/h$ 的悬殊才真正破坏线性求解（综述 §2.2）。

### 3.5 罚误差的范数与"罚地板"

接触态下 $e=u-u_h$ 是线性函数：$e(0)=0$，$e(L)=u_n-u_{h,n}=-g_{\text{pen}}$（真解 $u_n=g_0$，而罚解 $u_{h,n}=g_0+g_{\text{pen}}$），故

$$
|e|_{H^1}=\sqrt{\int_0^L EA\,(e')^2\,\mathrm dx}=\sqrt{\frac{EA}{L}}\ g_{\text{pen}},\qquad
\|e\|_{L^2}=\sqrt{\int_0^L e^2\,\mathrm dx}=\frac{g_{\text{pen}}}{\sqrt3},
$$

接触力误差（用 §3.3 的 $\lambda_h=\varepsilon g_{\text{pen}}=\lambda\,\frac{\Pi}{1+\Pi}$）：

$$
\lambda-\lambda_h=\lambda\,\frac{1}{1+\Pi}\ \Bigl(=\frac{\varepsilon g_{\text{pen}}}{\Pi}\Bigr),\qquad
g_{\text{pen}}\ =\ \frac{\lambda\,L/(EA)}{1+\Pi}.
$$

> 量级：相对能量误差 $\sim g_{\text{pen}}/\|u\|$，与 $\Pi$ 成反比；数值见 §5.2。程序表里 $\varepsilon=10^0\ (\Pi=10^{-2})$ 的 $g_{\text{pen}}=2.970\times10^{-3}$ 就是 $\dfrac{3\times10^{-3}}{1.01}$ 的闭式值——精度与参数的权衡曲线到此完全封闭。

---

## 4 乘子法与一致线性化（KKT / 活动集 / 半光滑 Newton）

### 4.1 混合形式与 KKT 矩阵

独立未知量 $x=(u,\lambda)\in\mathbb R^{n+1}\times\mathbb R$（1D 单约束）：把 (DCP) 写为

$$
\begin{aligned}
&\text{平衡:} && K u + C^{\mathsf T}\lambda = f,\\
&\text{可行+互补:} && \lambda\ge0,\quad c(u)=C u-\bar u\le0,\quad \lambda^{\mathsf T} c(u)=0 .
\end{aligned}\tag{KKT}
$$

固定活动集 $\mathcal A=\{n\}$ 时（等式约束 $u_n=g_0$，即 $C u = g_0$，$\bar u=g_0$），线性化得到鞍点系统（$n=2$ 显式）：

$$
\underbrace{\begin{bmatrix}
\dfrac{EA}{h}\!\begin{bmatrix}2&-1\\-1&1\end{bmatrix} & \begin{bmatrix}0\\1\end{bmatrix}\\[2mm]
\begin{bmatrix}0&1\end{bmatrix} & 0
\end{bmatrix}}_{\text{对称、不定}}
\begin{bmatrix}u_1\\u_2\\\lambda\end{bmatrix}
=
\begin{bmatrix}0\\P\\g_0\end{bmatrix},
\qquad \Rightarrow\ \lambda=P-\frac{EA}{L}g_0,\ \ u_n=g_0
$$

一般形式：

$$
\begin{bmatrix}K & C_{\mathcal A}^{\mathsf T}\\ C_{\mathcal A} & 0\end{bmatrix}
\begin{bmatrix}u\\ \lambda_{\mathcal A}\end{bmatrix}
=
\begin{bmatrix}f\\ \bar u_{\mathcal A}\end{bmatrix},
\qquad \lambda_{\mathcal A^c}=0,
$$

- 矩阵对称但**不定**（零对角块），必须 `sp_lu`；`ansatz` 现有 `displacement_lagrangian` 已经采用"全量 triplets + `sp_lu`"的同一模式。
- **奇异性来源**：若两个约束行线性相关（例如两个节点重合、或同一物理约束被写两遍），则 $C_{\mathcal A}$ 降秩 → KKT 奇异；1D 单约束不会遇到，P1b/P4 要专门测。
- **不满足 inf-sup 的离散**（高维、乘子空间选大）会出现压力振荡；1D 标量约束天然满足。

### 4.2 活动集算法（原始—对偶活动集，PDASS）

给定常数 $c>0$（"对偶尺度"，单位是刚度），对当前 $u$ 定义

$$
\mathcal A_k=\{i:\ \lambda_i^{(k)}+c\,c_i(u^{(k)})>0\},
$$

其中 $\lambda_i^{(k)}$ 取上一轮解（初始可取 0）。然后解上面的等式 KKT 子问题得到 $(u^{(k+1)},\lambda^{(k+1)})$，重复至 $\mathcal A$ 不变。
在 1D 单约束时它和 §3.2 的"罚+活动集"迭代步长不同，但**终止解相同**（只是无穿透的精确解）。

**性质**：
- 若活动集两步重复（$\mathcal A_{k+1}=\mathcal A_k$）则解满足全部 KKT 条件——**有限终止**；
- 对 1D 单约束，最多 2–3 次就终止；对多约束（P1b）一般没有保证，可能 **flip-flop**（$\mathcal A$ 两周期循环）——此时需线搜索/阻尼或半光滑 Newton。

### 4.3 半光滑 Newton（Fischer–Burmeister / min 函数）

**互补函数**：$a\ge0,b\ge0,ab=0\iff\varphi(a,b)=0$。两种常用：

$$
\varphi_{\text{FB}}(a,b)=\sqrt{a^2+b^2}-a-b,\qquad
\varphi_{\min}(a,b)=\min(a,b)
\quad(\text{注意 }\min\text{ 的零集要求 }a,b\ge0\text{ 且至少一个为 }0)
$$

取 $(a,b)=\bigl(g_N,\lambda\bigr)$：由 (DCP)，$g_N=-c(u)=\bar u-Cu\ge0$、$\lambda\ge0$，且 $g_N\lambda=0$ 即 $\varphi(-c,\lambda)=0$。平衡式沿用 (KKT)
$Ku+C^{\mathsf T}\lambda=f$（$\lambda$ 为墙对杆的压力，荷载项取加号：$Ku=f-C^{\mathsf T}\lambda$ 的另一种写法只需相应改符号，本文全文用 (KKT) 的加号形式）。

**残差与广义 Jacobian**

$$
\mathcal R(u,\lambda)=
\begin{bmatrix}
K u + C^{\mathsf T}\lambda - f\\[1mm]
\varphi(-c(u),\lambda)
\end{bmatrix}=0,
\qquad
\varphi(-c,\lambda)=\sqrt{c^2+\lambda^2}+c-\lambda \ \ (\text{FB};\ c\le0)
$$

用 $\partial\varphi_{\text{FB}}/\partial a=\frac{a}{\sqrt{a^2+b^2}}-1$，
$\partial\varphi_{\text{FB}}/\partial b=\frac{b}{\sqrt{a^2+b^2}}-1$（$a=-c$）：

$$
J(u,\lambda)=
\begin{bmatrix}
K & C^{\mathsf T}\\[1mm]
-\alpha\, C & \beta
\end{bmatrix},\qquad
\alpha:=\frac{\partial\varphi}{\partial a}=\frac{(-c)}{\sqrt{c^2+\lambda^2}}-1,\qquad
\beta:=\frac{\partial\varphi}{\partial b}=\frac{\lambda}{\sqrt{c^2+\lambda^2}}-1 .
$$

**Newton 步**：$J\,\Delta x=-\mathcal R$。因为在 $(-c,\lambda)\ne(0,0)$ 处 $\varphi_{\text{FB}}$ 光滑、且它是强半光滑函数，**在解邻域内局部二次收敛**（$J$ 非奇异时）；$c=0,\lambda=0$ 的退化点需取次微分。

**与 PDASS 的关系**：对 min 函数 $\varphi_{\min}=\min(-c,\lambda)$ 用广义 Jacobian（$-c<\lambda$ 时取 $(1,0)$，$-c>\lambda$ 时取 $(0,1)$，相等时取凸组合），Newton 步恰好等价于"按 $\lambda+c\,c(u)$ 的符号切活动集"的 PDASS（取 $c=1$ 的尺度），所以两者是同一族算法；FB 版本更光滑，理论收敛阶更好，但在大活动集切换时同样可能振荡。

**1D 单约束的显式 Newton 步**（$C=e_n^{\mathsf T}$，取活动分支 $u_n>\bar u_n$ 即 $-c>0$）：

$$
\begin{bmatrix}
K & e_n\\[1mm]
-\alpha e_n^{\mathsf T} & \beta
\end{bmatrix}
\begin{bmatrix}\Delta u\\ \Delta\lambda\end{bmatrix}
=-\begin{bmatrix}K u+\lambda e_n-f\\ \varphi(g_n,\lambda)\end{bmatrix}
$$

由于 1D 线性问题在固定分支下是仿射的，Newton 在有限步内到达精确解（可用来检验实现：**数值 Jacobian 用有限差分对照**，见 §6.3）。

### 4.4 Nitsche（一致弱形式）备注

想在"不加乘子、不留穿透"之间取折中，可用 Nitsche 型弱形式。1D 里可构造**一致**的形式如下（非对称变体，验证见下）：

$$
\mathcal F(u;\delta u):=a(u,\delta u)-\ell(\delta u)+\Bigl\langle P-t(u)+\gamma\bigl(u_n-g_0\bigr)\Bigr\rangle\,\delta u(L)=0\qquad\forall\,\delta u\in V, \tag{N}
$$

其中 $\gamma>0$ 为 Nitsche 参数（量纲同刚度），$t(u)=EA\,u'(L)$，$\langle\cdot\rangle$ 为单侧投影。验证两个分支的**一致性**：

- 活动精确解：$u_n=g_0$，$t(u^*)=P-\lambda$ → 括号 $=P-(P-\lambda)+0=\lambda\ge0$ → $\mathcal F=a-\ell+\lambda\,\delta u(L)=0$ ✓；
- 分离精确解：$u_n<g_0$，$t(u^*)=P$ → 括号 $=\gamma(u_n-g_0)<0$ → $\langle\cdot\rangle=0$ → $\mathcal F=a-\ell=0$ ✓。

（对照：把 $\langle\cdot\rangle$ 去掉就是强制 $u_n=g_0$ 的 Dirichlet Nitsche；若把括号项换成能量 $\tfrac12\gamma\langle u_n-g_0\rangle^2$ 的变分，就是罚函数——Nitsche 的关键区别是用**端部轴力 $t(u)$** 做一致性修正，因此不需要 $\gamma\to\infty$ 也能一致。）

非对称形式 (N) 的切线含 $-\delta t(u)\,\delta u(L)$ 项（端部导数），不关于 $(\Delta u,\delta u)$ 对称；**对称变体**需要再加伴随一致性项（见 Chouly–Hild 2013 / Chouly–Hild–Lleras–Renard 关于摩擦 Nitsche 的工作），其 2D 实现留到 P1c/P4。1D 的用途是先在闭式可手算的环境里把"一致 vs 不一致"看清，再决定要不要进 `ansatz`。

### 4.5 一致切线的数值校验（FD）

实现中每个方法都应做：取增量方向 $\Delta u\in V_h$、逐一取虚位移 $\delta u=\phi_j$（帽函数基），比对

$$
\delta R_\varepsilon(u)[\Delta u][\delta u]
\;\approx\;
\frac{R_\varepsilon\bigl(u+\eta\,\Delta u\bigr)[\delta u]
      -R_\varepsilon\bigl(u-\eta\,\Delta u\bigr)[\delta u]}{2\eta},
\qquad \eta=10^{-6}\max(1,\|u\|).
$$

在光滑分支（活动集固定、不跨 $u_i=\bar u_i$）逐个 $\delta u=\phi_j$ 比对，要求相对误差 $<10^{-6}$。跨 kink 时用**单边**差分（$u_i>\bar u_i$ 一侧）。
半光滑 Jacobian 同理，在 $g\cdot\lambda$ 的两种分支分别验。

---

## 5 解、误差与实跑核对

### 5.1 连续解

$$
P\le P_{cr}:=\frac{EA g_0}{L}:\quad \lambda=0,\quad u(x)=\frac{Px}{EA},\quad u_n=\frac{PL}{EA}\ (\,\le g_0);\qquad
$$

$$
P>P_{cr}:\quad u_n=g_0,\quad u(x)=\frac{g_0}{L}x,\quad \lambda=P-\frac{EA g_0}{L}>0 .
$$

### 5.2 离散罚解

见 §3.3。把实跑参数代进去（$L=1,EA=100,n=10,g_0=0.002\Rightarrow P_{cr}=0.2$）：

| $P$ | $PL/(EA)-g_0$ | $\Pi=\varepsilon L/EA$ | $g_{\text{pen}}$（闭式） | $\lambda_h$（闭式） |
|---|---|---|---|---|
| 0.1 | $-0.001$ | — | 0（分离） | 0 |
| 0.2 | $0$ | $10^4$ | 0 | 0 |
| 0.5 | $3\times10^{-3}$ | $10^4$ | $3.0\times10^{-7}$ | 0.29997 |
| 0.5 | $3\times10^{-3}$ | $10^{-2}$ | $2.9703\times10^{-3}$ | 0.0029703 |

与程序输出（`p1a_bar_wall_penalty` 日志）逐位一致；罚扫 $\varepsilon=10^0..10^7$ 的相对误差 $\sim10^{-8}$，残余来自固定端罚 $\alpha_{\text{fix}}=10^{10}$。

### 5.3 一致性/收敛阶（1D）

- **插值误差为零**：精确解是线性的，$u_h$ 用线性单元精确表示；网格加密不改变罚误差（$n$ 只进网格规模与 $\kappa(a)$，不进 $\Pi$），这与 2D 里"网格加密降低离散误差、不降低罚误差"形成对比。
- **罚误差**：$|u-u_h|_{H^1}=\sqrt{EA/L}\,g_{\text{pen}}=\sqrt{EA/L}\ \dfrac{\lambda\,L/(EA)}{1+\Pi}\sim\sqrt{EA/L}\ (\lambda L/(EA))\,\Pi^{-1}$。
- **乘子解**：穿透为 0（机器精度），但 KKT 系统不定且奇异风险如 §4.1。

### 5.4 1D 的"常见错法"清单（都能用上面的算式一手验证）

| 错法 | 现象 | 根因 |
|---|---|---|
| 双边罚代替单侧 | $P<P_{cr}$ 时出现虚假拉力 | 没有 $H(\cdot)$ / 活动集 |
| 直接用自由解 | $P>P_{cr}$ 时 $u_n>g_0$，穿透 $3\times10^{-3}$ | 没建约束 |
| 活动集用 $u_i>\bar u_i$ 而不是 $g_i<0$ 的等价式 | 符号写反 → 全部节点"活动" | 符号约定（分离为正） |
| 活动集按"上一轮残差"判 | 停止在错的集合 | 必须用 $g(u^{(k)})<0$ |
| KKT 只给下三角 | `sp_lu` 解出垃圾/报错 | 鞍点需全量（对称补齐） |
| 固定端罚 $\alpha$ 太小 | 收敛阶/精度停在地板 | 罚误差与接触无关，需单独控制 |

---

## 6 从 1D 到 2D：需要替换的部件（对应 plan §3）

| 1D（本算例） | 2D（P1 之后） | 新增工作 |
|---|---|---|
| 标量间隙 $g_i=W-x_i-u_i$ | 投影间隙 $g_N(\mathbf x)=\min_{\mathbf y\in\Gamma_m}\|\mathbf x-\mathbf y\|$ 带符号 | 最近点投影 `src/contact/kinematics.rs` |
| 法向是常数 $+x$ | 法向 $\mathbf n(\xi)$ 随主面参数变化 | 投影导数 $\partial\mathbf n/\partial u$ 进切线 |
| 候选集 = 全部节点 | 候选对（从节点 → 主面片）由粗搜筛 | `spatial::SpatialIndex`（后续 BVH） |
| 约束行 $C=e_n^{\mathsf T}$ | $C_{a(j+bp)}=\int_{\Gamma_c} N_a^s N_b^m\,\mathrm d\Gamma$（NTS/Mortar） | 界面求积、重叠分段 |
| $\lambda\,\delta u(L)$ | $\int_{\Gamma_c}\lambda_N\,\delta u_N\,\mathrm d\Gamma$ | 界面质量/对偶乘子空间 |
| 活动集：点的开闭 | 接触片/积分点的开闭；压力可能振荡 | patch test、压力质量指标 |
| 无摩擦 | Coulomb 锥 $\|t_T\|\le\mu\lambda_N$ + 返回映射 | P3：`friction.rs`，切线非对称 |

1D 的**算法骨架不变**：残差泛函 $R(u)[\delta u]=a(u,\delta u)-\ell(\delta u)+\sum_i\lambda_i(u)\,\delta u(x_i)$，线性化 $\delta R(u)[\Delta u][\delta u]$，活动集/半光滑 Newton 的外层逻辑相同。1D 不覆盖的恰是"$\partial$ 投影/法向/界面求积"那一列——这解释了为什么把 1D 做完就可以毫无浪费地进 2D。

---

## 7 参考文献

1. Wohlmuth, B. *Variationally consistent discretization schemes and numerical algorithms for contact problems*. Acta Numerica 20 (2011).
2. Wriggers, P. *Computational Contact Mechanics*, 2nd ed., Springer, 2006（罚/乘子/增广拉格朗日与一致线性化）。
3. Laursen, T. A. *Computational Contact and Impact Mechanics*, Springer, 2002.
4. Chouly, F., Hild, P. *A Nitsche-based method for unilateral contact problems: numerical analysis*. SIAM J. Numer. Anal. 51(2) (2013).
5. Chouly, F., Hild, P., Renard, Y. *Symmetric and non-symmetric variants of Nitsche's method for contact problems in elasticity*. J. Comput. Appl. Math. (2017)（对称/非对称变体、参数选择）。
6. Johnson, K. L. *Contact Mechanics*, CUP, 1985（Hertz 与 Cattaneo–Mindlin，P1/P3 的解析基准）。
7. Popp, A., Gee, M., Wall, W. A. *A finite deformation mortar contact formulation using a primal–dual active set strategy*. IJNME 79 (2009)（PDASS 的半光滑 Newton 解释）。
8. Hintermüller, M., Ito, K., Kunisch, K. *The primal-dual active set strategy as a semismooth Newton method*. SIAM J. Optim. 13 (2002).
9. Fischer, A. *A special Newton-type optimization method*. Optimization 24 (1992)（Fischer–Burmeister 函数）。
