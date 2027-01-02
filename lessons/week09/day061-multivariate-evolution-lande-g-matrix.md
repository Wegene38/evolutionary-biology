# Day 061 · 多变量进化：Lande 方程与 G 矩阵

> **部分** 第三部分 表型进化与适应 ｜ **周次** 第 9 周 数量遗传学 ｜ **发布日期** 2027-01-02 ｜ **建议用时** 约 150 分钟（讲义 40′ · 主读／主看 75′ · 练习 35′）
> **主读** Coop 讲义第 9 章 *The Response of Multiple Traits to Selection*；McGlothlin et al.（2018）*Adaptive radiation along a deeply conserved genetic line of least resistance in* Anolis *lizards*
> **关键词** Lande equation · multivariate breeder's equation · G matrix · selection gradient · genetic correlation · correlated response · genetic constraint · evolvability · conditional evolvability · genetic lines of least resistance · divergence matrix · stability of G

## 学习目标

完成本讲后，应能够：

1. 推导多变量育种者方程 $\Delta\bar{\mathbf z} = \mathbf G\mathbf P^{-1}\mathbf S = \mathbf G\boldsymbol\beta$，区分选择差向量与选择梯度向量；
2. 由遗传相关计算相关响应，并解释为什么一个性状的响应可以与它的选择差方向相反；
3. 用 G 矩阵的特征分解、可进化性与条件可进化性描述遗传约束，解释"遗传最小阻力线"；
4. 说明漂变与选择造成的群体分化与 G 矩阵的关系，以及 G 矩阵的稳定性对长期预测的意义；
5. 评述 McGlothlin et al.（2018）在安乐蜥适应辐射中对遗传最小阻力线的检验。

---

## 1 Lande 方程

### 1.1 性状为什么要一起看

Day 060 的育种者方程一次只处理一个性状。但性状之间常常相关：体型大的个体，四肢往往也长。Day 007 的复盘题把"选择作用于体型、肢长随之改变"列为岛屿蜥蜴肢长变化的一种替代解释。性状之间的遗传相关有两个来源：同一位点同时影响多个性状的多效性（Day 020），以及分别影响不同性状的位点之间的连锁不平衡（Day 024）。前者随基因本身传递；后者会被重组逐渐打散，除非选择、迁移或群体结构不断重新产生它。

设有 $k$ 个性状，表型向量 $\mathbf z = \mathbf A + \mathbf e$，其中 $\mathbf A$ 为育种值向量，$\mathbf e$ 为其余偏差（包括环境偏差与非加性遗传效应），二者不相关。**G 矩阵**（G matrix）即加性遗传方差–协方差矩阵：对角元素 $G_{jj}$ 为性状 $j$ 的加性方差，非对角元素 $G_{jl}$ 为性状 $j$ 与 $l$ 的育种值之间的协方差。**遗传相关**（genetic correlation）定义为 $r_A = G_{jl}/\sqrt{G_{jj}G_{ll}}$。同样定义表型方差–协方差矩阵，即 **P 矩阵**（P matrix），以及偏差的协方差矩阵 $\mathbf E$，于是 $\mathbf P = \mathbf G + \mathbf E$。

### 1.2 推导

记选择前群体的均值向量为 $\boldsymbol\mu$，个体的相对适合度为 $w$，$E[w] = 1$。由 Robertson–Price 恒等式（Day 060），选择差向量为 $\mathbf S = \mathrm{Cov}(w, \mathbf z)$。若 $\mathbf A$ 与 $\mathbf z$ 服从联合多元正态分布，育种值对表型的回归是线性的；由于 $\mathrm{Cov}(\mathbf A, \mathbf z) = \mathbf G$，

$$E[\mathbf A \mid \mathbf z] = \mathbf G\mathbf P^{-1}(\mathbf z - \boldsymbol\mu).$$

这是 Day 058 中育种值对表型的回归（斜率为 $h^2$）的多变量形式。子代的平均育种值等于按后代数加权的亲本平均育种值；环境不变时，子代均值的变化等于平均育种值的变化，因此

$$\Delta\bar{\mathbf z} = \mathbf G\mathbf P^{-1}\mathbf S = \mathbf G\boldsymbol\beta, \qquad \boldsymbol\beta = \mathbf P^{-1}\mathbf S.$$

这是 Lande（1979）给出的多变量育种者方程，通常称为 **Lande 方程**（Lande equation）。只有一个性状时，$\mathbf G\mathbf P^{-1} = V_A/V_P = h^2$，回到 $R = h^2 S$。向量 $\boldsymbol\beta$ 称为**选择梯度**（selection gradient）：它的分量是相对适合度对各性状的偏回归系数，度量其余性状保持不变时作用于该性状的直接选择。$\mathbf S = \mathbf P\boldsymbol\beta$ 则还包含通过表型相关传递的间接效应：一个不受直接选择的性状，只要与受选择的性状表型相关，选择差就不为零。如何在自然群体中估计 $\boldsymbol\beta$，是 Day 062 的主题。

Lande（1979）还表明，若表型服从多元正态分布、适合度不依赖于频率，则 $\boldsymbol\beta = \nabla\ln\bar W$，即平均适合度 $\bar W$ 的对数对各性状均值的梯度。于是 Lande 方程有一个几何解释：$\boldsymbol\beta$ 指向平均适合度上升最快的方向，G 矩阵把这个方向旋转并缩放，得到实际的进化方向。Wright 的适应度景观将在 Day 065 讨论。

### 1.3 相关响应

表 1 用两个性状说明。两性状的表型方差都是 1，遗传力都是 0.5，遗传相关 $r_A = 0.8$，偏差之间的相关为 0.2（$\mathbf G$ 的对角元素为 0.5、非对角元素为 0.4；$\mathbf E$ 的对角元素为 0.5、非对角元素为 0.1）。

**表 1** 一代选择的响应（代码验算，程序见第 2.4 节）

| 选择梯度 $\boldsymbol\beta$ | 选择差 $\mathbf S$ | 逐性状预测 $h^2 S$ | Lande 方程 $\mathbf G\boldsymbol\beta$ | 响应与 $\boldsymbol\beta$ 的夹角 |
|---|---|---|---|---|
| (0.3, 0) | (0.30, 0.15) | (0.150, 0.075) | (0.15, 0.12) | 38.7° |
| (0.3, 0.3) | (0.45, 0.45) | (0.225, 0.225) | (0.27, 0.27) | 0° |
| (0.3, −0.3) | (0.15, −0.15) | (0.075, −0.075) | (0.03, −0.03) | 0° |

第一行只对性状 1 施加直接选择。性状 2 没有受到直接选择，选择差却为 0.15；它的响应 0.12 比逐个性状套用育种者方程得到的 0.075 大 60%，全部来自与性状 1 的遗传相关，响应的方向也偏离选择梯度 38.7°。第二行的选择方向与遗传相关一致，响应比逐性状预测大 20%。第三行的选择要求两个性状向相反方向变化，与强的正遗传相关相抗，响应只有逐性状预测的 40%。

若适合度只取决于性状 $x$，$\boldsymbol\beta$ 只有 $x$ 分量不为零，$\beta_x = S_x/P_{xx}$（练习 1）。性状 $y$ 的**相关响应**（correlated response）为

$$CR_y = G_{xy}\beta_x = i\,h_x h_y r_A\,\sigma_{P_y},$$

其中 $i = S_x/\sqrt{P_{xx}}$ 为选择强度，$h_x$、$h_y$ 为两性状遗传力的平方根，$\sigma_{P_y}$ 为性状 $y$ 的表型标准差。与直接选择 $y$ 的响应 $i h_y^2\sigma_{P_y}$ 相比，二者之比为 $r_A h_x/h_y$。因此，若 $y$ 的遗传力低或难以测量，而 $x$ 的遗传力高且与 $y$ 有强的遗传相关，选择 $x$ 反而更有效（练习 3）。当遗传相关与偏差相关方向相反时，一个性状的响应甚至可以与它的选择差方向相反（练习 2）。

## 2 G 矩阵的几何

### 2.1 可进化性与遗传约束

G 矩阵是对称半正定矩阵，可以分解为 $\mathbf G = \sum_k \lambda_k \mathbf g_k\mathbf g_k^{\top}$，其中特征值 $\lambda_1 \ge \lambda_2 \ge \dots \ge 0$，$\mathbf g_k$ 为对应的单位特征向量。$\mathbf g_{\max} = \mathbf g_1$ 是加性方差最大的性状组合。表 1 中 G 矩阵的特征值为 0.9 与 0.1：$\mathbf g_{\max} \propto (1, 1)$，占全部加性方差的 90%；$\mathbf g_{\min} \propto (1, -1)$，只占 10%。这解释了表 1 第二、三行的差别。

对沿单位向量 $\mathbf u$ 的选择，Hansen & Houle（2008）定义了两个度量。可进化性（evolvability）$e(\mathbf u) = \mathbf u^{\top}\mathbf G\mathbf u$ 是响应在选择方向上的投影，推广了 Day 058 中单个性状的可进化性；比较不同性状时，需要先统一尺度，例如 Day 058 的均值标准化。**条件可进化性**（conditional evolvability）$c(\mathbf u) = (\mathbf u^{\top}\mathbf G^{-1}\mathbf u)^{-1}$ 是其余方向上的性状组合被稳定选择保持不变时，沿 $\mathbf u$ 的可进化性。沿性状 1 的轴，$e = 0.50$，$c = 0.18$：性状 1 本身有充足的加性方差，但若要求性状 2 保持不变，可用的方差只剩 $1 - r_A^2$，即 36%。沿 $\mathbf g_{\max}$ 与 $\mathbf g_{\min}$，$e = c$，分别为 0.9 与 0.1。若某个特征值为零，沿对应方向的选择不能产生任何响应；特征值很小，响应就很慢。这种限制称为**遗传约束**（genetic constraint）。

Walsh & Blows（2009）强调，逐个检查遗传力与两两遗传相关，可能看不出这种约束：每个性状都有可观的加性方差，受选择的多变量方向上却可能几乎没有。Blows et al.（2004）在 *Drosophila serrata* 中提供了一个例子：雄性的表皮碳氢化合物各自都有可观的加性遗传方差，但 G 矩阵的主要方向与性选择适合度曲面的方向显著不同。不过，遗传协方差并不总是减慢适应。Agrawal & Stinchcombe（2009）用文献数据比较了观测的 G 矩阵与把协方差全部设为零时适合度上升的速率，没有发现协方差总体上约束适应的趋势：有些情形约束很强，有些情形协方差反而加快了适应，许多情形影响很小。

### 2.2 遗传最小阻力线

若 G 矩阵在分化过程中大致稳定，选择推动的分化应偏向 $\mathbf g_{\max}$。Schluter（1996）把 $\mathbf g_{\max}$ 称为**遗传最小阻力线**（genetic lines of least resistance），并比较了群体或物种间分化的主轴与 $\mathbf g_{\max}$ 的方向。这项研究以三刺鱼为主要研究系统，结论是物种间的形态分化至少在四百万年内偏向 $\mathbf g_{\max}$，尽管有证据表明分化是由自然选择造成的；Schluter 据此认为，适应性分化主要沿遗传最小阻力线发生。

表 2 用 Lande 方程演示这一效应。设适合度曲面为高斯函数 $W(\mathbf z) = \exp[-\lVert\mathbf z - \boldsymbol\theta\rVert^2/(2\omega^2)]$，其中 $\boldsymbol\theta$ 为最优表型，$\omega^2$ 度量稳定选择的宽度，这里取 10。表型服从正态分布时，$\boldsymbol\beta = (\mathbf P + \omega^2\mathbf I)^{-1}(\boldsymbol\theta - \bar{\mathbf z})$，$\mathbf I$ 为单位矩阵。令最优值从原点沿三个方向移动 2 个表型标准差，保持 G 矩阵不变，逐代迭代 Lande 方程。

**表 2** 向新最优值的逼近（$\omega^2 = 10$，G 矩阵不变；代码验算）

| 最优值移动的方向 | 第 0 代响应与 $\boldsymbol\beta$ 的夹角 | 走完 50% 距离的代数 | 走完 90% 距离的代数 | 第 25 代均值 | 第 100 代均值 |
|---|---|---|---|---|---|
| $\mathbf g_{\max}$ | 0° | 9 | 29 | (1.23, 1.23) | (1.41, 1.41) |
| 性状 1 的轴 | 40.7° | 37 | 205 | (1.08, 0.66) | (1.62, 0.38) |
| $\mathbf g_{\min}$ | 0° | 73 | 241 | (0.30, −0.30) | (0.87, −0.87) |

沿 $\mathbf g_{\max}$ 与 $\mathbf g_{\min}$ 移动时，响应始终指向最优值，但速度相差约 8 倍。本例中 $\mathbf G$ 与 $\mathbf E$ 的特征向量相同，每代缩小的剩余距离比例为 $\lambda_k/(\lambda_{P,k} + \omega^2)$，其中 $\lambda_{P,k}$ 为 $\mathbf P$ 的对应特征值：沿 $\mathbf g_{\max}$ 为 $0.9/11.5 = 0.078$，沿 $\mathbf g_{\min}$ 为 $0.1/10.5 = 0.0095$。最优值沿性状 1 的轴移动时，响应起初偏离选择梯度 40.7°，偏向 $\mathbf g_{\max}$。性状 2 的最优值没有改变，它却先被带离最优值，第 30 代时达到 0.66，之后才沿 $\mathbf g_{\min}$ 缓慢回落；走完 90% 的距离需要 205 代，接近沿 $\mathbf g_{\min}$ 所需的 241 代。只要 G 矩阵满秩，群体最终仍会到达最优值：G 矩阵改变的是路径与速度，而不是终点。若最优值不断移动，路径上的偏向就可能长期保留在物种之间的差异中。

### 2.3 漂变也沿 G 矩阵分化

由 Day 060 第 2.2 节，漂变使单个性状的重复系均值之间产生方差 $tV_A/N_e$。同样的推理用于多个性状：$t$ 代后各群体均值之间的协方差矩阵，即**分化矩阵**（divergence matrix）$\mathbf D$，期望为 $t\mathbf G/N_e$。漂变造成的分化与 G 矩阵成比例，同样偏向 $\mathbf g_{\max}$。因此，分化主轴与 $\mathbf g_{\max}$ 对齐，本身不能区分选择与漂变；还需要检验分化的幅度是否超出漂变所能产生的范围（练习 5），或者分化是否与生态环境相对应。

突变同样有方向性。**突变方差–协方差矩阵**（mutational variance–covariance matrix，M 矩阵）描述每代新突变引入的加性方差与协方差（单个性状的突变方差见 Day 060）。Houle et al.（2017）利用五万多个果蝇科昆虫翅的精确测量数据，发现突变产生的变异、群体中现存的遗传变异与过去四千万年间翅形的进化速率之间，存在出乎意料的强正相关。

### 2.4 模拟

下面的程序计算表 1 与表 2，并用个体模拟检验第 2.2–2.3 节的预测。模拟采用无穷小模型（Day 057）：子代育种值等于双亲育种值的平均，加上协方差矩阵为 $\mathbf G/2$ 的孟德尔分离偏差。每代 500 个个体，亲本按适合度的比例随机抽取；每种情形重复 200 次，运行 100 代。

```python
import numpy as np

G = np.array([[0.5, 0.4], [0.4, 0.5]])      # additive genetic (co)variance matrix
E = np.array([[0.5, 0.1], [0.1, 0.5]])      # environmental (co)variance matrix
P = G + E
lam, vec = np.linalg.eigh(G)                # eigenvalues in ascending order
gmin, gmax = vec[:, 0] * np.sign(vec[0, 0]), vec[:, 1] * np.sign(vec[0, 1])
unit = lambda v: np.asarray(v, float) / np.linalg.norm(v)
angle = lambda u, v: np.degrees(np.arccos(np.clip(unit(u) @ unit(v), -1, 1)))
axis_angle = lambda u, v: min(angle(u, v), 180 - angle(u, v))    # eigenvectors have arbitrary sign
print(f"eigenvalues of G {lam[::-1]}, g_max {gmax.round(3)}, g_min {gmin.round(3)}")

print("Table 1: one generation of selection")
for b in ([0.3, 0], [0, 0.3], [0.3, 0.3], [0.3, -0.3]):
    b = np.array(b, float); S, R, u = P @ b, G @ b, unit(b)
    print(f"  beta {b}  S {S.round(3)}  h2*S {(np.diag(G) / np.diag(P) * S).round(3)}  R {R.round(3)}"
          f"  angle(beta,R) {angle(b, R):.1f}  e {u @ G @ u:.2f}  c {1 / (u @ np.linalg.inv(G) @ u):.2f}")

w2 = 10.0                                   # Gaussian fitness surface exp(-|z - theta|^2 / (2 w2))
def lande(theta, gens, Gm):                 # beta = (P + w2 I)^-1 (theta - zbar), response G beta
    z, path = np.zeros(2), [np.zeros(2)]
    for t in range(gens):
        z = z + Gm @ np.linalg.inv(Gm + E + w2 * np.eye(2)) @ (theta - z); path.append(z)
    return np.array(path)

print("Table 2: approach to an optimum at distance 2, w2 = 10, constant G")
for name, d in (("g_max", gmax), ("trait 1 axis", np.array([1.0, 0.0])), ("g_min", gmin)):
    theta = 2 * d; path = lande(theta, 3000, G)
    left = np.linalg.norm(theta - path, axis=1) / 2
    beta0 = np.linalg.inv(P + w2 * np.eye(2)) @ theta
    print(f"  {name:12s} angle(beta, R) at t = 0 {angle(beta0, G @ beta0):5.1f}  generations to 50% {np.argmax(left <= 0.5)}"
          f"  to 90% {np.argmax(left <= 0.1)}  at t = 25 {path[25].round(2)}, t = 100 {path[100].round(2)}"
          f"  largest trait 2 value {path[:, 1].max():.2f} at t = {np.argmax(path[:, 1])}")

Gs = G.copy()                               # Bulmer equilibrium under Gaussian selection (infinitesimal model)
for k in range(200):
    Gs = G - Gs @ np.linalg.inv(Gs + E + w2 * np.eye(2)) @ Gs
print(f"equilibrium G under selection {Gs.round(4).tolist()}, eigenvalues {np.linalg.eigvalsh(Gs)[::-1].round(4)}")

rng = np.random.default_rng(2027)
N, reps, T = 500, 200, 100
def ibm(theta):                             # infinitesimal model: offspring A = midparent A + segregation N(0, G/2)
    A = rng.multivariate_normal([0, 0], G, (reps, N)); mean = [A.mean(axis=1)]
    for t in range(T):
        z = A + rng.multivariate_normal([0, 0], E, (reps, N))
        w = np.ones((reps, N)) if theta is None else np.exp(-((z - theta) ** 2).sum(axis=2) / (2 * w2))
        cw = np.cumsum(w, axis=1); cw = cw / cw[:, -1:] + np.arange(reps)[:, None]
        u = rng.random((reps, 2 * N)) + np.arange(reps)[:, None]
        par = np.minimum(np.searchsorted(cw.ravel(), u.ravel()).reshape(reps, 2 * N) - N * np.arange(reps)[:, None], N - 1)
        mid = (np.take_along_axis(A, par[:, :N, None], 1) + np.take_along_axis(A, par[:, N:, None], 1)) / 2
        A = mid + rng.multivariate_normal([0, 0], G / 2, (reps, N)); mean.append(A.mean(axis=1))
    return np.array(mean), A

print(f"Table 3: individual-based simulation, N = {N}, {reps} replicates, {T} generations")
mean, A = ibm(None)
D = np.cov(mean[T].T)
print(f"  drift: among-replicate covariance D = {D.round(4).tolist()}, expected T G / N = {(T * G / N).round(4).tolist()}")
print(f"  angle(d_max, g_max) {axis_angle(np.linalg.eigh(D)[1][:, 1], gmax):.1f}, D eigenvalue ratio {np.divide(*np.linalg.eigvalsh(D)[::-1]):.1f} (G: {lam[1] / lam[0]:.1f})")
theta = np.array([2.0, 0.0])
mean, A = ibm(theta)
pG, pGs = lande(theta, T, G), lande(theta, T, Gs)
for t in (5, 10, 25, 50, 100):
    m = mean[t].mean(axis=0); sd = mean[t].std(axis=0, ddof=1)
    print(f"  selection t = {t:3d}: simulated {m.round(3)} (SD {sd.round(3)})  predicted, G {pG[t].round(3)}  equilibrium G {pGs[t].round(3)}")
print(f"  within-population G at t = {T}: {np.mean([np.cov(a.T) for a in A], axis=0).round(3).tolist()}")
```

**表 3** 个体模拟与 Lande 方程的比较（每代 500 个个体，200 次重复；代码验算）

| 情形 | 统计量 | 模拟 | 预测：初始 G 矩阵 | 预测：选择下的平衡 G 矩阵 |
|---|---|---|---|---|
| 只有漂变，第 100 代 | 分化矩阵 $(D_{11}, D_{12}, D_{22})$ | (0.086, 0.076, 0.105) | (0.100, 0.080, 0.100) | — |
| 只有漂变，第 100 代 | $\mathbf D$ 的主轴与 $\mathbf g_{\max}$ 的夹角 | 3.5° | 0° | — |
| 向最优值 (2, 0) 选择 | 第 10 代均值 | (0.625, 0.446) | (0.649, 0.466) | (0.623, 0.443) |
| 向最优值 (2, 0) 选择 | 第 25 代均值 | (1.067, 0.640) | (1.082, 0.657) | (1.062, 0.640) |
| 向最优值 (2, 0) 选择 | 第 100 代均值 | (1.613, 0.380) | (1.616, 0.384) | (1.612, 0.387) |

只有漂变时，100 代后的分化矩阵与 $t\mathbf G/N_e$ 相符：$\mathbf D$ 的主轴与 $\mathbf g_{\max}$ 只差 3.5°，两个特征值之比为 9.2（G 矩阵为 9.0）；各元素与预测相差不到 15%，与 200 次重复的抽样误差相当（方差估计的相对标准误约为 $\sqrt{2/199}$，即 10%）。向最优值选择时，模拟的均值轨迹与 Lande 方程的预测基本一致，但用初始 G 矩阵预测的前期响应稍快。原因是 Bulmer 效应（Day 057）：稳定选择每代缩小被选亲本育种值的方差，G 矩阵在几代之内降到一个平衡值，沿 $\mathbf g_{\max}$ 的特征值从 0.90 降到 0.84，沿 $\mathbf g_{\min}$ 几乎不变（从 0.100 降到 0.099）；第 100 代模拟群体内部的 G 矩阵与这一平衡值一致。改用平衡 G 矩阵预测，各代均值与模拟的差别不超过 0.007，远小于重复系之间约 0.1 的标准差。

### 2.5 G 矩阵的稳定性

用 Lande 方程解释长期分化，前提是 G 矩阵在分化期间大致不变。表 3 已经显示，选择会通过 Bulmer 效应改变 G 矩阵；持续的选择还会改变等位基因频率（Day 060）。只有漂变时，G 矩阵的各元素期望按 $[1 - 1/(2N_e)]^t$ 同比例缩小，形状不变，但每个小群体中的 G 矩阵都会随机偏离这一期望。突变与迁移又不断补充变异。G 矩阵究竟有多稳定，是需要比较研究回答的经验问题；Arnold et al.（2008）综述了这方面的实证、解析与模拟研究。

## 3 案例研究：安乐蜥适应辐射中的遗传最小阻力线

**问题** Schluter（1996）所说的偏向能持续多久？G 矩阵本身也会进化，那么在一个延续数千万年的适应辐射中，分化的方向是否仍然反映 G 矩阵的结构？西印度群岛的安乐蜥（*Anolis*）在不同岛屿上独立演化出相同的生态形态，为检验这一问题提供了机会。

**方法** McGlothlin et al.（2018）在共同的实验室环境中研究了七种西印度群岛安乐蜥。这些物种分属树干–树冠型、树干–地面型与草丛–灌木型三种**生态形态**（ecomorph），这三种生态形态在三个岛屿上独立起源。作者用动物模型（Day 059）估计每个物种一组骨骼性状的 G 矩阵，再在去除体型影响的形态空间中，把各物种的 G 矩阵与物种间分化的主轴 $\mathbf d_1$，以及所有物种共有的遗传方差最大的轴 $\mathbf h_1$ 进行比较。

**结果** 形态进化的主轴与所有物种共有的一条遗传方差主轴高度一致，尽管这些物种已分离 2000 万至 4000 万年。每个物种的 $\mathbf g_{\max}$ 都比随机预期更接近 $\mathbf d_1$，也与 $\mathbf h_1$ 一致。G 矩阵本身发生了进化，但其变化最大的方向同样与这条遗传最小阻力线一致，因此对齐的信号得以保留。作者据此认为，遗传约束留下印记的时间尺度，可能远长于以往的认识。

**意义** 第一，这项研究把 Schluter（1996）所说的"至少四百万年"延伸到了数千万年。第二，对齐有几种并不互斥的解释：G 矩阵约束了分化的方向；长期的选择塑造了 G 矩阵，使遗传方差集中在反复受到选择的方向；漂变造成的分化本身也与 G 矩阵成比例（第 2.3 节）。同一组生态形态在不同岛屿上重复出现，提示分化有适应意义（平行与趋同见 Day 069），单凭漂变难以解释；但要区分"G 矩阵约束分化"与"选择塑造 G 矩阵"，需要知道分化开始时 G 矩阵的样子，而比较研究只能看到今天的 G 矩阵。第三，G 矩阵变化最大的方向与分化方向一致，说明 G 矩阵并非不变，但它的主要结构可以在很长时间内保持（第 2.5 节）。第四，这与 Houle et al.（2017）在果蝇翅上的发现方向一致：突变与现存遗传变异的结构，能在很长的时间尺度上预测分化的速率。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 9 章 The Response of Multiple Traits to Selection](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/09%3A_The_Response_of_Multiple_Traits_to_Selection) | 多变量育种者方程与相关响应，与第 1 节对照，约 40 分钟 |
| 精读 | McGlothlin et al.（2018）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6121822) | 七种安乐蜥的 G 矩阵与物种间分化；第 3 节的案例研究，约 35 分钟 |
| 选读 | Arnold et al.（2008）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3229175) | G 矩阵的稳定性与演化；第 2.5 节 |
| 选读 | Agrawal & Stinchcombe（2009）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2679087) | 遗传协方差对适应速率的影响；第 2.1 节 |
| 选读 | Hansen & Houle（2008）：[作者主页全文](https://www.bio.fsu.edu/~dhoule/Publications/HansenHoule08Corrected.pdf) | 可进化性、条件可进化性与约束的度量；练习 4 |

## 思考与练习

1. **（推导）** (a) 设 $\mathbf A$ 与 $\mathbf z = \mathbf A + \mathbf e$ 服从联合多元正态分布，$\mathbf A$ 与 $\mathbf e$ 不相关，并以群体均值为原点度量 $\mathbf A$。证明 $E[\mathbf A \mid \mathbf z] = \mathbf G\mathbf P^{-1}(\mathbf z - \boldsymbol\mu)$，并由此推导 $\Delta\bar{\mathbf z} = \mathbf G\mathbf P^{-1}\mathbf S$。(b) 说明只有一个性状时它回到育种者方程。(c) 若适合度只取决于性状 $x$，证明 $\boldsymbol\beta$ 只有 $x$ 分量不为零，并推导相关响应 $CR_y = i\,h_x h_y r_A\,\sigma_{P_y}$。
2. **（计算）** 两个性状的 $\mathbf G$ 对角元素为 0.4、非对角元素为 −0.2，$\mathbf E$ 对角元素为 0.6、非对角元素为 0.5。(a) 求表型相关、遗传相关与偏差之间的相关。(b) 设 $\boldsymbol\beta = (0.3, 0)$，求 $\mathbf S$、逐性状预测 $h^2 S$ 与 Lande 方程给出的响应。(c) 若性状 2 也受到直接的正向选择，$\boldsymbol\beta = (0.3, 0.1)$，重复 (b)。(d) 解释性状 2 的结果。
3. **（计算）** 目标性状 $y$ 的遗传力为 0.1，表型标准差为 10；辅助性状 $x$ 的遗传力为 0.5，二者的遗传相关为 0.6；两种方案都保留 20% 的个体（$i = 1.4$）。(a) 求直接选择 $y$ 的响应。(b) 求选择 $x$ 时 $y$ 的相关响应。(c) 遗传相关至少多大，间接选择才优于直接选择？(d) 除遗传力外，还有哪些实际因素可能使间接选择更有利？
4. **（计算）** 用表 1 的 $\mathbf G$。(a) 求特征值、特征向量与 $\mathbf g_{\max}$ 所占的加性方差比例。(b) 对单位向量 $\mathbf u$ 分别取性状 1 的轴、$\mathbf g_{\max}$、$\mathbf g_{\min}$ 与 $(2, 1)$ 方向，求 $e(\mathbf u)$、$c(\mathbf u)$ 及二者之比，以及 $\boldsymbol\beta \propto \mathbf u$ 时响应与选择梯度的夹角。(c) 证明两个性状时，性状 1 的条件可进化性等于 $G_{11}(1 - r_A^2)$。(d) 证明 $e(\mathbf u)$ 在所有方向上的平均等于特征值的平均。
5. **（计算）** 两个群体在 $t = 2000$ 代前由同一祖先群体分开，各自的 $N_e = 1000$，G 矩阵与表 1 相同且保持不变（单位为群体内的表型标准差）。(a) 只有漂变时，两群体均值之差 $\mathbf d$ 的协方差矩阵是多少？(b) 对 $\mathbf d = (2.0, -1.0)$ 与 $\mathbf d = (2.0, 1.0)$，分别计算 $Q = \mathbf d^{\top}\mathrm{Var}(\mathbf d)^{-1}\mathbf d$，并与自由度为 2 的 $\chi^2$ 分布比较；再对每个性状单独检验。(c) 两个 $\mathbf d$ 在性状 1 上的分化相同，为什么结论不同？(d) 这一检验依赖哪些假设？
6. **（文献评论）** 阅读 McGlothlin et al.（2018），结合第 2–3 节回答：(a) 作者比较了哪几个方向？"$\mathbf g_{\max}$ 比随机预期更接近 $\mathbf d_1$"应如何检验？(b) 列出对齐的三种解释，并说明研究中哪些证据与每种解释有关。(c) 为什么 G 矩阵进化了，对齐的信号仍然保留？(d) 设计一项研究，区分"G 矩阵约束分化"与"选择塑造 G 矩阵"。

<details><summary>答案要点</summary>

1. (a) 联合正态时，$E[\mathbf A \mid \mathbf z] = E[\mathbf A] + \mathrm{Cov}(\mathbf A, \mathbf z)\,\mathrm{Var}(\mathbf z)^{-1}(\mathbf z - \boldsymbol\mu)$，其中 $E[\mathbf A] = \mathbf 0$，$\mathrm{Cov}(\mathbf A, \mathbf z) = \mathrm{Cov}(\mathbf A, \mathbf A + \mathbf e) = \mathbf G$，$\mathrm{Var}(\mathbf z) = \mathbf P$。按后代数加权的亲本平均育种值为 $E[w\mathbf A] = E\{w\,E[\mathbf A \mid \mathbf z]\} = \mathbf G\mathbf P^{-1}E[w(\mathbf z - \boldsymbol\mu)] = \mathbf G\mathbf P^{-1}\mathbf S$，最后一步用了 $E[w] = 1$；子代平均育种值与之相等，环境不变时它就是 $\Delta\bar{\mathbf z}$。(b) $k = 1$ 时 $\mathbf G\mathbf P^{-1} = V_A/V_P = h^2$。(c) 若 $w$ 只是 $x$ 的函数，由于正态下 $E[y \mid x] = \mu_y + (P_{xy}/P_{xx})(x - \mu_x)$，有 $S_y = E\{w\,(E[y \mid x] - \mu_y)\} = (P_{xy}/P_{xx})S_x$，所以 $\mathbf S = \mathbf P\,(S_x/P_{xx}, 0, \dots, 0)^{\top}$，即 $\boldsymbol\beta = (S_x/P_{xx}, 0, \dots, 0)^{\top}$。于是 $CR_y = G_{xy}S_x/P_{xx}$；代入 $S_x = i\sigma_{P_x}$ 与 $G_{xy} = r_A\sigma_{A_x}\sigma_{A_y}$（$\sigma_{A_x}$、$\sigma_{A_y}$ 为加性标准差），得 $CR_y = i\,r_A\sigma_{A_x}\sigma_{A_y}/\sigma_{P_x} = i\,h_x h_y r_A\,\sigma_{P_y}$。
2. (a) $\mathbf P$ 的对角元素为 1.0、非对角元素为 0.3：表型相关 0.3，遗传相关 −0.5，偏差之间的相关 $0.5/0.6 = 0.83$（代码验算）。(b) $\mathbf S = (0.30, 0.09)$，逐性状预测 $(0.120, 0.036)$，Lande 方程 $\mathbf G\boldsymbol\beta = (0.12, -0.06)$（代码验算；以 $w \propto \exp(\boldsymbol\beta^{\top}\mathbf z)$ 对 200 万个个体做蒙特卡罗模拟，得到 $\mathbf S = (0.300, 0.091)$，$\mathrm{Cov}(w, \mathbf A) = (0.120, -0.059)$）。(c) $\mathbf S = (0.33, 0.19)$，逐性状预测 $(0.132, 0.076)$，Lande 方程 $(0.10, -0.02)$（代码验算）。(d) 偏差之间的强正相关使性状 1 大的个体性状 2 往往也大，因此性状 2 有正的选择差；但两性状的育种值负相关，选择性状 1 会使性状 2 的育种值下降。在 (c) 中，对性状 2 的直接选择贡献 $0.4 \times 0.1 = 0.04$，来自性状 1 的相关效应为 $-0.2 \times 0.3 = -0.06$，后者占优。逐个性状套用育种者方程，会得到方向错误的预测。
3. (a) $R_y = 1.4 \times 0.1 \times 10 = 1.40$。(b) $CR_y = 1.4 \times \sqrt{0.5} \times \sqrt{0.1} \times 0.6 \times 10 = 1.88$，是直接选择的 1.34 倍（代码验算）。(c) $r_A > h_y/h_x = \sqrt{0.1/0.5} = 0.447$（代码验算）。(d) 例如：$x$ 可以更早测量，从而缩短世代间隔（Day 060）；可以在两个性别中测量；测量便宜，可以测量更多个体，从而提高选择强度；测量不需要杀死个体。
4. (a) 特征值为 0.9 与 0.1；$\mathbf g_{\max} = (1, 1)/\sqrt 2$，占 90%；$\mathbf g_{\min} = (1, -1)/\sqrt 2$（代码验算）。(b) 性状 1 的轴：$e = 0.50$，$c = 0.18$，比值 0.36，夹角 38.7°；$\mathbf g_{\max}$：$e = c = 0.90$，比值 1，夹角 0°；$\mathbf g_{\min}$：$e = c = 0.10$，比值 1，夹角 0°；$(2, 1)$ 方向：$e = 0.82$，$c = 0.50$，比值 0.61，夹角 16.3°（代码验算）。沿特征向量选择时响应不偏转，条件可进化性与可进化性相等；偏离特征向量时，遗传协方差既使响应偏转，也使条件可进化性低于可进化性。(c) $(\mathbf G^{-1})_{11} = G_{22}/(G_{11}G_{22} - G_{12}^2)$，所以 $c = G_{11} - G_{12}^2/G_{22} = G_{11}(1 - r_A^2) = 0.5 \times 0.36 = 0.18$。(d) 若 $\mathbf u$ 在单位球面上均匀分布，$E[\mathbf u\mathbf u^{\top}] = \mathbf I/k$，故 $E[e(\mathbf u)] = \mathrm{tr}(\mathbf G)/k$，即特征值的平均，本例为 0.5（代码验算）。
5. (a) 每个群体均值的协方差矩阵为 $t\mathbf G/N_e$，两群体独立，故 $\mathrm{Var}(\mathbf d) = 2t\mathbf G/N_e = 4\mathbf G$，对角元素为 2.0，非对角元素为 1.6。(b) $\mathbf d = (2.0, -1.0)$：$Q = 11.39$，$p = 0.0034$；$\mathbf d = (2.0, 1.0)$：$Q = 2.50$，$p = 0.29$。单独检验时，两种情形的 $z$ 值都是 1.41 与 ±0.71，双侧 $p$ 分别为 0.16 与 0.48，都不显著（代码验算）。(c) 把 $\mathbf d$ 投影到特征向量上，$Q = \sum_k (\mathbf d^{\top}\mathbf g_k)^2/(4\lambda_k)$。$(2.0, -1.0)$ 沿 $\mathbf g_{\min}$ 的分量为 $3/\sqrt 2$，贡献 $4.5/0.4 = 11.25$；漂变几乎不在这个方向上产生分化，所以这样的差异很难用漂变解释。$(2.0, 1.0)$ 沿两个特征向量的贡献各为 1.25，其中沿 $\mathbf g_{\max}$ 的分量虽大，却正落在漂变最容易产生分化的方向上。(d) G 矩阵在分化期间不变且在两个群体中相同；$N_e$ 与 $t$ 已知；性状为加性遗传，环境对两个群体均值的影响相同，或已在共同环境中测量；分化只来自原有变异，不考虑新突变的贡献。
6. (a) 物种间分化的主轴 $\mathbf d_1$、各物种的 $\mathbf g_{\max}$，以及所有物种共有的遗传方差主轴 $\mathbf h_1$。检验时可以计算向量之间的夹角，与随机方向之间夹角的零分布比较，并用 G 矩阵估计值的抽样分布（例如贝叶斯后验样本）考虑估计误差。(b) G 矩阵约束分化：分化主轴与 G 矩阵的主轴一致，而且这种一致跨越多个物种与数千万年。选择塑造 G 矩阵：G 矩阵变化最大的方向与分化方向一致，这也可能是选择同时改变了均值与 G 矩阵的结果。漂变：$\mathbf D$ 与 G 矩阵成比例本身是漂变的预期，但同一组生态形态在不同岛屿上独立重复出现，提示分化由选择驱动。(c) 因为 G 矩阵变化最大的方向本身与这条遗传最小阻力线一致，G 矩阵的变化主要是沿同一条轴的方差增减，而不是主轴的旋转。(d) 例如：用实验进化，在 G 矩阵已知的群体中施加与 $\mathbf g_{\max}$ 成不同夹角的选择，观察响应与 G 矩阵的变化；估计 M 矩阵，检验突变输入是否已经偏向同一方向（Houle et al. 2017）；比较亲缘关系很近的物种，看 G 矩阵的变化是先于还是伴随均值的分化；测量自然选择梯度（Day 062），比较 $\boldsymbol\beta$ 与 $\mathbf g_{\max}$ 的方向。

</details>

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| Lande 方程 | Lande equation (multivariate breeder's equation) | 多个性状一代选择的响应等于 G 矩阵与选择梯度向量之积；只有一个性状时回到育种者方程 |
| G 矩阵 | G matrix (additive genetic variance–covariance matrix) | 由各性状的加性遗传方差（对角元素）与性状间的加性遗传协方差（非对角元素）组成的矩阵 |
| P 矩阵 | P matrix (phenotypic variance–covariance matrix) | 由各性状的表型方差与性状间的表型协方差组成的矩阵 |
| 遗传相关 | genetic correlation | 两个性状育种值之间的相关系数，来自多效性与连锁不平衡 |
| 选择梯度 | selection gradient | 相对适合度对各性状的偏回归系数组成的向量，度量保持其余性状不变时的直接选择 |
| 相关响应 | correlated response | 一个性状由于与受选择的性状遗传相关而发生的进化变化 |
| 遗传约束 | genetic constraint | 某些性状组合方向上的加性遗传方差很少或为零，使该方向上的选择只产生很小的响应或不产生响应 |
| 条件可进化性 | conditional evolvability | 其余性状组合被稳定选择保持不变时，沿某一方向的可进化性 |
| 遗传最小阻力线 | genetic lines of least resistance | G 矩阵中加性遗传方差最大的方向；若 G 矩阵稳定，选择推动的分化倾向于沿此方向发生 |
| 分化矩阵 | divergence matrix (D matrix) | 群体或物种均值之间的方差–协方差矩阵；只有漂变时其期望与 G 矩阵成比例 |
| 突变方差–协方差矩阵 | mutational variance–covariance matrix (M matrix) | 每代新突变引入的加性遗传方差与协方差组成的矩阵 |
| 生态形态 | ecomorph | 栖息于相似微生境、形态与行为相似的一组物种；安乐蜥的同一生态形态在不同岛屿上独立起源 |

## 参考文献

- Agrawal, A. F., & Stinchcombe, J. R. (2009). How much do genetic covariances alter the rate of adaptation? *Proceedings of the Royal Society B: Biological Sciences, 276*, 1183–1191. https://doi.org/10.1098/rspb.2008.1671 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2679087)］
- Arnold, S. J., Bürger, R., Hohenlohe, P. A., Ajie, B. C., & Jones, A. G. (2008). Understanding the evolution and stability of the G-matrix. *Evolution, 62*(10), 2451–2461. https://doi.org/10.1111/j.1558-5646.2008.00472.x ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3229175)］
- Blows, M. W., Chenoweth, S. F., & Hine, E. (2004). Orientation of the genetic variance–covariance matrix and the fitness surface for multiple male sexually selected traits. *The American Naturalist, 163*(3), 329–340. https://doi.org/10.1086/381941
- Hansen, T. F., & Houle, D. (2008). Measuring and comparing evolvability and constraint in multivariate characters. *Journal of Evolutionary Biology, 21*(5), 1201–1219. https://doi.org/10.1111/j.1420-9101.2008.01573.x ［[作者主页全文](https://www.bio.fsu.edu/~dhoule/Publications/HansenHoule08Corrected.pdf)］
- Houle, D., Bolstad, G. H., van der Linde, K., & Hansen, T. F. (2017). Mutation predicts 40 million years of fly wing evolution. *Nature, 548*(7668), 447–450. https://doi.org/10.1038/nature23473
- Lande, R. (1979). Quantitative genetic analysis of multivariate evolution, applied to brain:body size allometry. *Evolution, 33*(1, Part 2), 402–416. https://doi.org/10.1111/j.1558-5646.1979.tb04694.x
- McGlothlin, J. W., Kobiela, M. E., Wright, H. V., Mahler, D. L., Kolbe, J. J., Losos, J. B., & Brodie, E. D., III. (2018). Adaptive radiation along a deeply conserved genetic line of least resistance in *Anolis* lizards. *Evolution Letters, 2*(4), 310–322. https://doi.org/10.1002/evl3.72 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6121822)］
- Schluter, D. (1996). Adaptive radiation along genetic lines of least resistance. *Evolution, 50*(5), 1766–1774.（DOI 未核实）
- Walsh, B., & Blows, M. W. (2009). Abundant genetic variation + strong selection = multivariate genetic constraints: A geometric view of adaptation. *Annual Review of Ecology, Evolution, and Systematics, 40*, 41–59. https://doi.org/10.1146/annurev.ecolsys.110308.120232

**网络资源**（访问日期 2027-01-02）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 9 The response of multiple traits to selection. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/09%3A_The_Response_of_Multiple_Traits_to_Selection

---

**上一讲** [Day 060 · 育种者方程与选择响应](day060-breeders-equation-selection-response.md) ｜ **下一讲** Day 062 · 自然界中的选择测量
