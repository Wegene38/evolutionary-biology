# Day 029 · 遗传漂变：Wright–Fisher 与 Moran 模型

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 5 周 遗传漂变与有效群体大小 ｜ **发布日期** 2026-12-01 ｜ **建议用时** 约 110 分钟（讲义 40′ · 主读／主看 45′ · 练习 25′）
> **主读** Coop 讲义第 4 章 *Genetic Drift and Neutral Diversity*；Felsenstein《Theoretical Evolutionary Genetics》VI.4 节；Yale EEB 122 第 4 讲 *Neutral Evolution: Genetic Drift*
> **关键词** genetic drift · Wright–Fisher model · binomial sampling · Markov chain · transition matrix · absorbing state · martingale · eigenvalue · Moran model · overlapping generations · offspring-number variance · diffusion approximation · Kolmogorov forward equation

## 学习目标

完成本讲后，应能够：

1. 说明遗传漂变的来源与基本性质，区分漂变与选择对等位基因频率的不同作用；
2. 写出 Wright–Fisher 模型的假设与二项抽样的转移概率，推导频率每代变化的均值与方差；
3. 把漂变表述为有吸收态的马尔可夫链，理解频率的鞅性质、吸收的必然性以及转移矩阵特征值的含义；
4. 建立 Moran 模型，说明它的漂变为何比同样大小的 Wright–Fisher 群体快一倍，并用后代数的方差加以解释；
5. 说明扩散近似的基本思想与时间尺度，并用 Buri（1956）的果蝇实验检验模型的预测。

---

## 1 有限群体中的随机抽样

第 4 周的模型都假定群体无限大，因此在没有选择、突变与迁移时，等位基因频率保持不变（Day 022）。真实群体是有限的。每一代的基因拷贝都只是上一代基因库中的一个有限样本：哪些个体留下后代、留下多少，杂合子把两个等位基因中的哪一个传给某个后代，都带有偶然性。由此引起的等位基因频率的随机变化称为**遗传漂变**（genetic drift）。Coop 讲义指出了漂变的两个来源：一是某个等位基因的拷贝可能偶然地被多传或少传到下一代；二是在有性群体中，孟德尔分离使杂合子在每个位点上只随机传递两个等位基因中的一个（Coop, ch. 4）。

漂变有四个基本性质。第一，它没有方向：在中性时，频率上升与下降在期望上相互抵消。第二，它的强度取决于群体大小：群体越小，每代的随机变化越大。第三，它最终导致固定或丢失：在没有新变异输入时，任何多态都不能无限期地维持。第四，它对基因组中所有位点都起作用，而选择只作用于影响适合度的位点及其邻近区域；因此，漂变塑造了全基因组中性变异的背景格局，检测选择正是要寻找偏离这一背景的位点（Day 071–075）。

漂变作用于所有等位基因，但对中性等位基因的影响最大（Coop, ch. 4）；它与选择的相互作用将在 Day 032 讨论。Yale EEB 122 第 4 讲把漂变放在"中性进化"的框架中：并非所有进化都由自然选择造成，许多遗传变化并不表现在表型上，它们的命运由随机过程决定，这也是分子钟的基础（Stearns 2009；Day 050）。

本讲先建立两个基本的随机模型，即世代不重叠的 Wright–Fisher 模型与世代重叠的 Moran 模型，然后说明为什么在大群体中二者都可以近似为同一个扩散过程。

---

## 2 Wright–Fisher 模型

这一模型以 Fisher 与 Wright 的名字命名（Fisher 1930；Wright 1931）。Wright（1931）在《孟德尔群体中的进化》中用它分析了有限群体中变异的丢失与等位基因频率的分布。模型的假设是：

1. 群体由 $N$ 个二倍体个体组成，大小恒定；
2. 世代不重叠，每一代全部由上一代产生；
3. 下一代的 $2N$ 个基因拷贝从上一代的基因库中有放回地随机抽取，相当于配子随机结合；
4. 没有选择、突变与迁移。

用 $X_t$ 表示第 $t$ 代中等位基因 $A$ 的拷贝数，$p_t = X_t/2N$ 为其频率。给定 $X_t = i$，下一代的拷贝数服从二项分布：

$$\Pr(X_{t+1} = j \mid X_t = i) = \binom{2N}{j}\left(\frac{i}{2N}\right)^{j}\left(1 - \frac{i}{2N}\right)^{2N - j}, \qquad j = 0, 1, \ldots, 2N.$$

由二项分布的均值与方差立即得到频率变化的两个矩：

$$E[p_{t+1} \mid p_t] = p_t, \qquad \mathrm{Var}(p_{t+1} \mid p_t) = \frac{p_t(1 - p_t)}{2N}.$$

第一个式子说明漂变没有方向；第二个式子说明每代变化的方差与 $2N$ 成反比，并在中间频率时最大。例如 $p = 0.5$ 时，$N = 50$ 的群体每代频率变化的标准差为 0.05，$N = 5000$ 时为 0.005。稀有等位基因的情形不同：它的拷贝数近似服从均值为 $i$ 的泊松分布，相对波动很大。一个以单拷贝出现的新突变，在下一代就丢失的概率为 $(1 - 1/2N)^{2N} \approx e^{-1} \approx 0.37$，几乎与群体大小无关（练习 1）。因此，即使在很大的群体中，新突变的命运在最初几代也主要由漂变决定（Day 032）。

对单倍体群体，只需把 $2N$ 换成个体数 $N$。更一般地，公式中的 $2N$ 应理解为该位点上基因拷贝的数目。不同遗传系统的拷贝数不同：在雌雄数目相等的群体中，X 连锁位点的拷贝数是常染色体位点的 3/4，母系遗传的线粒体位点只有约 1/4，漂变也相应更强。

二项抽样还有一种等价的表述：下一代的每个基因拷贝独立地、等概率地从上一代的 $2N$ 个拷贝中"挑选"一个作为亲本。两个拷贝在上一代挑中同一个亲本的概率为 $1/2N$。这种向过去追溯的视角是溯祖理论的出发点（Day 043）。

---

## 3 有吸收态的马尔可夫链

由于 $X_{t+1}$ 的分布只取决于 $X_t$，而与更早的历史无关，$X_0, X_1, X_2, \ldots$ 构成一个**马尔可夫链**（Markov chain）。上式给出的 $(2N + 1) \times (2N + 1)$ 矩阵 $\mathbf{P} = (P_{ij})$ 称为**转移矩阵**（transition matrix）。把第 $t$ 代各状态的概率写成行向量 $\boldsymbol{\pi}_t$，则 $\boldsymbol{\pi}_t = \boldsymbol{\pi}_0 \mathbf{P}^{t}$：只要知道初始状态，就可以算出任意世代频率的完整分布（Felsenstein, VI.4 节）。这一马尔可夫链有三个基本性质。

**吸收态.** 状态 $0$ 与 $2N$ 一旦进入就不再离开，称为**吸收态**（absorbing state），分别对应 $A$ 的丢失与**固定**（fixation）。其余状态都是暂留的：从任一中间状态 $i$ 出发，一代之内直接到达 $0$ 的概率为 $(1 - i/2N)^{2N} > 0$。由马尔可夫链的一般理论，群体以概率 1 最终被吸收。换言之，在没有突变与迁移时，任何中性多态终将消失；自然群体中的变异必须由突变、迁移等新变异的输入来维持（Day 033、Day 036）。

**鞅性质.** 由 $E[p_{t+1} \mid p_t] = p_t$ 可知，频率是一个**鞅**（martingale），逐代取期望得 $E[p_t] = p_0$。在大量重复群体中，平均频率保持在初始值，而每个群体各自随机地走向 0 或 1。两者结合起来意味着，最终固定的概率等于初始频率 $p_0$（Day 030）。漂变不改变频率的期望，却改变频率的分布：重复群体之间频率的方差逐代累积（练习 2），直到全部群体被吸收时达到 $p_0(1 - p_0)$。

**特征值.** 漂变的长期速率由转移矩阵的特征值决定。二项分布的 $k$ 阶降阶乘矩为

$$E\left[X_{t+1}(X_{t+1} - 1)\cdots(X_{t+1} - k + 1) \mid X_t = i\right] = 2N(2N - 1)\cdots(2N - k + 1)\left(\frac{i}{2N}\right)^{k}.$$

因此，$\mathbf{P}$ 把状态的任一 $k$ 次多项式映为一个 $k$ 次多项式，并使其最高次项的系数乘以

$$\lambda_k = \frac{2N(2N - 1)\cdots(2N - k + 1)}{(2N)^{k}} = \prod_{j=1}^{k-1}\left(1 - \frac{j}{2N}\right), \qquad k = 0, 1, \ldots, 2N.$$

在多项式构成的基下，$\mathbf{P}$ 是三角矩阵，$\lambda_0, \ldots, \lambda_{2N}$ 就是它的全部特征值（练习 3）。$\lambda_0 = \lambda_1 = 1$ 对应两个吸收态；其余特征值中最大的是 $\lambda_2 = 1 - 1/2N$，它决定了暂留部分衰减的速度。当 $t$ 较大时，群体仍处于多态的概率按 $(1 - 1/2N)^{t} \approx e^{-t/2N}$ 下降，大约每 $2N \ln 2 \approx 1.4N$ 代减半。Day 030 将看到，$\lambda_2$ 也是杂合度每代保留的比例。

---

## 4 Moran 模型：世代重叠

Wright–Fisher 模型假定世代不重叠，这适合一年生植物等生物，却不适合持续繁殖、世代交错的生物。Moran（1958）提出了一个世代重叠的模型。考虑由 $M$ 个基因拷贝组成的群体（例如 $M$ 个单倍体个体）：每一步随机选一个个体繁殖、一个个体死亡，新生个体取代死亡个体，群体大小保持不变。这里采用常见的约定，即繁殖者与死亡者独立地、等概率地选取；文献中的具体约定略有不同，但在大群体中差别可以忽略。

在 Moran 模型中，$A$ 的拷贝数 $i$ 每步至多改变 1：

$$\Pr(i \to i + 1) = \Pr(i \to i - 1) = \frac{i}{M}\cdot\frac{M - i}{M},$$

其余情况下保持不变。这是一个生灭链，转移矩阵是三对角的。每步频率变化的期望为 0，方差为 $2p(1 - p)/M^{2}$。每个个体每步死亡的概率为 $1/M$，平均寿命为 $M$ 步，因此 $M$ 步大致相当于一代。一代之中方差累积为

$$\mathrm{Var}(\Delta p) \approx M \cdot \frac{2p(1 - p)}{M^{2}} = \frac{2p(1 - p)}{M},$$

是拷贝数同为 $M$ 的 Wright–Fisher 群体的两倍。换言之，Moran 群体的漂变相当于大小减半的 Wright–Fisher 群体（练习 4）。

差别的根源在于后代数的方差。在 Wright–Fisher 模型中，一个基因拷贝在下一代的拷贝数服从二项分布 $\mathrm{Bin}(M, 1/M)$，均值为 1，方差约为 1。在 Moran 模型中，一个个体在死亡之前每步繁殖与死亡的机会相等，它一生的后代数近似服从成功概率为 $1/2$ 的几何分布，均值仍为 1，方差约为 2。一般地，漂变的强度大致与后代数的方差成正比，与群体大小成反比。这正是有效群体大小的核心思想：决定漂变速率的不只是个体的数目，还有繁殖成功的变异程度（Day 031）。

Moran 模型每步只改变一个拷贝，许多量因此可以精确求出，例如它的特征值（练习 4）和有选择时的固定概率（Day 032）。这种可解性使它成为理论研究中常用的模型。

---

## 5 扩散近似：不同模型的共同极限

当群体很大时，频率每代只改变约 $1/\sqrt{2N}$ 量级的量。许多微小而独立的随机变化累积起来，可以像布朗运动一样用连续的**扩散过程**来近似。一个扩散过程由单位时间内变化的均值与方差刻画；对中性的 Wright–Fisher 模型，二者分别为 $0$ 与 $p(1 - p)/2N$。

关键的一步是改变时间的单位。令 $\tau = t/2N$，即以 $2N$ 代为一个时间单位，单位时间内的方差就变成 $p(1 - p)$，与 $N$ 无关。这意味着，大小不同的群体中漂变的"形状"相同，群体大小只决定时钟走得多快：$N = 100$ 的群体在 20 代中经历的漂变，$N = 1000$ 的群体需要 200 代。Moran 模型以 $M/2$ 代为时间单位时收敛到同一个极限。微观机制不同的模型在宏观上共享一个极限，这正是可以用一个数，即有效群体大小，来概括漂变强度的理由（Day 031）。

设 $\phi(p, t)$ 为大量重复群体中第 $t$ 代频率在 $p$ 附近的概率密度。中性漂变的扩散极限满足 Kolmogorov 前向方程：

$$\frac{\partial \phi(p, t)}{\partial t} = \frac{1}{4N}\,\frac{\partial^{2}}{\partial p^{2}}\Big[p(1 - p)\,\phi(p, t)\Big].$$

这一思路有很长的历史。Fisher（1922）最早提出了等位基因频率的概率分布，并写出了一个早期的扩散方程，但其中有一处技术性错误（Charlesworth 2022）；Feller（1951）把这一极限作为扩散过程加以严格表述，即今天所说的 Wright–Fisher 扩散；Kimura（1955）求得了两等位基因情形下这一方程的精确解。

方程的解给出了一幅清晰的图景。从初始频率 $p_0$ 出发，频率的分布逐渐向两侧摊开；经过与 $2N$ 同一量级的代数，内部的分布变得近似均匀，越来越多的概率集中到 0 与 1 两端；此后内部的分布大致保持形状，整体按每代约 $1/2N$ 的比例缩小。由扩散近似可以得到，$t$ 较大时群体仍处于多态的概率约为

$$\Pr(0 < p_t < 1) \approx 6p_0(1 - p_0)\,e^{-t/2N}.$$

在有限群体中这一近似有小的修正；以 $2N = 200$、$p_0 = 0.5$ 的精确计算检验，长期的相对误差约为 1%（代码验算）。

扩散方法的威力在于，选择、突变与迁移都可以作为均值项加入同一框架，从而得到固定概率（Day 032）、平均吸收时间（Day 030）与平稳分布（Day 033）等结果。它的前提是群体足够大、各种力量足够弱，使每代的变化都很小。对极小的群体，或少数个体就能产生群体中很大一部分后代的情形，应回到离散模型。

---

## 6 案例研究：Buri（1956）的果蝇实验

**问题** 小的实验群体中的漂变是否符合理论模型的预测？

**方法** Buri（1956）在黑腹果蝇中使用 brown 位点上的两个等位基因 bw75 与 bw，并把它们视为选择中性。在常被引用的一组实验中，他建立了 107 个重复群体，每个群体由 16 只 bw75/bw 杂合子奠基，bw75 的初始频率为 0.5；此后每代从后代中随机选取 8 只雌蝇与 8 只雄蝇繁殖下一代，共持续 19 代。

**结果** 各群体的 bw75 频率逐代分散。到第 19 代，bw75 在 28 个群体中固定、在 30 个群体中丢失，合计 58 个群体已失去这一位点上的多态。杂合子的频率稳定下降，而且比 $N = 16$ 的理想群体下降得更快。Buri 由群体间频率方差估计的平均有效大小，在两组实验中分别为 9.0 与 11.5，只有实际个体数的 56% 与 72%。

**意义** 首先，实验再现了 Wright–Fisher 模型的定性预测：频率随机分散，群体被吸收到两端；固定与丢失的群体数接近相等，与中性时固定概率等于初始频率 0.5 的预测一致（练习 5）。其次，按 $N = 16$ 计算，Wright–Fisher 模型预期到第 19 代只有约 23% 的群体被吸收；若取 $N_e = 9$（接近 Buri 对其中一组实验的估计），约为 53%，与观察到的 $58/107 \approx 54\%$ 相近（代码验算）。真实群体中，个体留下的后代数并不像模型假设的那样均匀，漂变因而比个体数所暗示的更强，这正是 Day 031 引入有效群体大小的动机。最后，Buri 依靠上百个重复群体才"看到"了漂变造成的分布；在自然界中通常只能观察一个群体，只能借助基因组中许多位点的变异格局来推断漂变的作用（Day 033、Day 043）。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 4 章 Genetic Drift and Neutral Diversity](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/04%3A_Genetic_Drift_and_Neutral_Diversity) | 引言与"漂变导致杂合度丢失"一节，约 25 分钟 |
| 必读 | Felsenstein，[*Theoretical Evolutionary Genetics*](https://felsenst.github.io/pgbook/pgbook.html) | 第 VI 章 Finite Population Size 的 VI.4 节 Genetic drift: the Wright–Fisher model（单倍体、二倍体、马尔可夫过程、特征值与特征向量），约 20 分钟 |
| 必看 | [Yale EEB 122](https://oyc.yale.edu/ecology-and-evolutionary-biology/eeb-122) 第 4 讲 *Neutral Evolution: Genetic Drift* | 约 45 分钟 |
| 工具 | Felsenstein：[PopG](https://felsenst.github.io/popg/popg.html) | 单位点、两等位基因的教学用模拟程序；可设 16 个个体、初始频率 0.5，模拟多个重复群体，与 Buri 的实验对照 |
| 精读 | Wright（1931）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1201091/) | 有限群体中变异的丢失与基因频率分布的部分 |
| 选读 | Kimura（1955）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC528040) | 漂变扩散方程的精确解 |
| 选读 | Charlesworth（2022）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8893247) | Fisher（1922）的历史地位，包括最早的扩散方程 |

---

## 思考与练习

1. **（计算）** 一个 Wright–Fisher 群体有 $N = 50$ 个二倍体个体，等位基因 $A$ 的频率为 $p = 0.3$。(a) 求下一代频率的期望与标准差。(b) 求 $A$ 在下一代就丢失的概率。(c) 一个新突变以单拷贝出现，它在下一代丢失的概率是多少？若 $N = 5000$ 呢？这说明了什么？
2. **（推导）** 用全方差公式 $\mathrm{Var}(p_2) = E[\mathrm{Var}(p_2 \mid p_1)] + \mathrm{Var}(E[p_2 \mid p_1])$，证明重复群体之间频率的方差在两代后为 $p_0(1 - p_0)\left[1 - (1 - 1/2N)^{2}\right]$。按 Buri 实验的设定（$2N = 32$，$p_0 = 0.5$）计算第 1、2 代的方差与标准差；若 $2N_e = 18$ 呢？
3. **（推导与计算）** (a) 写出 $2N = 10$ 时 Wright–Fisher 转移矩阵的全部特征值，并用代码验证。(b) 长期而言，群体仍处于多态的概率每代乘以多少？约多少代减半？(c) 为什么 $\lambda_0 = \lambda_1 = 1$？
4. **（计算）** 一个 Moran 群体有 $M = 100$ 个拷贝。(a) 计算从 $p = 0.5$ 出发经过一代（$M$ 步）后频率的方差，并与 $2N = 100$ 的 Wright–Fisher 群体比较。(b) 证明 Moran 转移矩阵的特征值为 $1 - k(k - 1)/M^{2}$，并计算 $\lambda_2$ 在一代（$M$ 步）内的累积值。(c) 若 $N = 100$ 的 Wright–Fisher 群体在 20 代中经历一定程度的漂变，同样程度的漂变在 $N = 1000$ 的 Wright–Fisher 群体中需要多少代？在 $M = 200$ 的 Moran 群体中呢？
5. **（文献评论）** 关于 Buri（1956）的实验：(a) 在 58 个已被吸收的群体中，28 个固定、30 个丢失。若 bw75 是中性的，这一结果是否与预期一致？(b) 为什么估计的有效大小（9.0 与 11.5）小于每代繁殖的 16 只果蝇？列出可能的原因。(c) 若 bw75 受到微弱的选择，结果会有什么不同？要区分漂变与弱选择，还需要什么样的数据？

<details>
<summary>答案要点</summary>

1. (a) 期望为 0.3；标准差为 $\sqrt{0.3 \times 0.7/100} \approx 0.046$。(b) $0.7^{100} \approx 3.2 \times 10^{-16}$，实际上不可能。(c) $(1 - 1/100)^{100} \approx 0.366$；$N = 5000$ 时为 $(1 - 1/10{,}000)^{10{,}000} \approx 0.368$，都接近 $e^{-1}$（代码验算）。新突变的拷贝数近似服从均值为 1 的泊松分布，无论群体多大，它都有约 37% 的概率在第一代就丢失。因此，稀有等位基因的命运主要由漂变决定，即使它是有利的（Day 032）。
2. 第一代：$\mathrm{Var}(p_1) = p_0 q_0/2N$，其中 $q_0 = 1 - p_0$。第二代：$E[\mathrm{Var}(p_2 \mid p_1)] = E[p_1(1 - p_1)]/2N$，而 $E[p_1(1 - p_1)] = p_0 - E[p_1^{2}] = p_0 - p_0^{2} - p_0 q_0/2N = p_0 q_0(1 - 1/2N)$；又 $\mathrm{Var}(E[p_2 \mid p_1]) = \mathrm{Var}(p_1)$。两项相加得 $p_0 q_0\left[(1 - 1/2N)/2N + 1/2N\right] = p_0 q_0\left[1 - (1 - 1/2N)^{2}\right]$。$2N = 32$ 时，第 1、2 代的方差为 0.0078 与 0.0154，标准差为 0.088 与 0.124；$2N_e = 18$ 时，方差为 0.0139 与 0.0270，标准差为 0.118 与 0.164（与转移矩阵的精确计算一致）。Day 030 将把这一结果推广到任意代数，Buri 正是利用群体间方差的增长来估计有效大小的。
3. (a) 1、1、0.9、0.72、0.504、0.3024、0.1512、0.06048、0.018144、0.003629、0.000363（数值计算与公式一致）。(b) 乘以 $\lambda_2 = 0.9$；减半约需 $\ln 2/(-\ln 0.9) \approx 6.6$ 代，近似式 $2N \ln 2$ 给出约 6.9 代。(c) 常数函数与拷贝数 $i$ 都在转移下保持不变：前者因为每行概率之和为 1，后者因为 $E[X_{t+1} \mid X_t = i] = i$，即鞅性质。两个吸收态对应两个独立的平稳分布，因此特征值 1 是二重的。
4. (a) 每步方差为 $2pq/M^{2}$，一代约为 $2pq/M = 0.005$（精确计算为 0.00495），是 $2N = 100$ 的 Wright–Fisher 群体（0.0025）的两倍。(b) 对 $f(i) = i^{k}$，一步后的条件期望为 $f(i) + \frac{i(M - i)}{M^{2}}\left[(i + 1)^{k} + (i - 1)^{k} - 2i^{k}\right]$；方括号内的最高次项为 $k(k - 1)i^{k-2}$，乘以 $-i^{2}/M^{2}$ 后得到 $i^{k}$ 的系数 $-k(k - 1)/M^{2}$，所以特征值为 $1 - k(k - 1)/M^{2}$。$\lambda_2 = 1 - 2/M^{2} = 0.9998$，一代内累积为 $0.9998^{100} \approx 0.980$，接近 $2N = 50$ 的 Wright–Fisher 群体（0.98），而不是 $2N = 100$ 的群体（0.99）（代码验算）。(c) 漂变的时间尺度与 $2N$ 成正比：$N = 1000$ 时需要 200 代。$M = 200$ 的 Moran 群体以 $M/2 = 100$ 代为时间单位，而 $N = 100$ 的 Wright–Fisher 群体以 200 代为单位，故只需 10 代。
5. (a) 一致。中性时固定概率等于初始频率 0.5，已被吸收的群体应大致对半分为固定与丢失；28 对 30 的双侧精确二项检验 $P \approx 0.90$（代码验算）。被吸收的群体数也提供了信息：按 $N = 16$ 预期约 25 个，按 $N_e = 9$ 预期约 57 个，观察值为 58 个。(b) 可能的原因包括：亲本之间留下的后代数差异大于模型假设的近似泊松的变异，部分亲本没有留下后代；雄蝇之间的交配成功差异；所研究的等位基因或与之连锁的位点受到选择；取样与基因型判读的误差。(c) 若 bw75 受到选择，群体的平均频率会系统地朝一个方向移动，固定与丢失的数目不再对称，频率的分布也会偏向一侧。要区分二者，需要以已知的初始频率建立大量重复群体，并比较平均频率的变化与漂变所能解释的方差；或者用多个中性标记位点独立估计有效大小，再检验目标位点是否偏离这一背景。后者正是基因组扫描检测选择的思路（Day 075）。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 遗传漂变 | genetic drift | 有限群体中由配子或个体的随机抽样引起的等位基因频率的随机变化 |
| Wright–Fisher 模型 | Wright–Fisher model | 世代不重叠、每代从上一代基因库中有放回地随机抽取全部基因拷贝的理想化有限群体模型 |
| Moran 模型 | Moran model | 世代重叠的有限群体模型，每一步随机选一个个体繁殖、一个个体死亡 |
| 马尔可夫链 | Markov chain | 下一状态的概率分布只取决于当前状态、而与更早历史无关的随机过程 |
| 转移矩阵 | transition matrix | 列出马尔可夫链从每个状态一步转到每个状态的概率的矩阵 |
| 吸收态 | absorbing state | 一旦进入就不再离开的状态；没有突变时等位基因的固定与丢失即为吸收态 |
| 固定 | fixation | 某一等位基因的频率达到 1，群体在该位点上不再有变异 |
| 鞅 | martingale | 下一步的条件期望等于当前值的随机过程；中性漂变下的等位基因频率即为一例 |
| 扩散近似 | diffusion approximation | 在大群体中把频率的离散随机变化近似为连续扩散过程的方法，时间以 2N 代为单位 |

---

## 参考文献

- Buri, P. (1956). Gene frequency in small populations of mutant *Drosophila*. *Evolution, 10*(4), 367–402.（DOI 未核实）
- Charlesworth, B. (2022). Fisher's historic 1922 paper *On the dominance ratio*. *Genetics, 220*(3), iyac006. https://doi.org/10.1093/genetics/iyac006 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8893247)］
- Feller, W. (1951). Diffusion processes in genetics. In *Proceedings of the Second Berkeley Symposium on Mathematical Statistics and Probability* (pp. 227–246). University of California Press.（DOI 未核实）
- Fisher, R. A. (1922). On the dominance ratio. *Proceedings of the Royal Society of Edinburgh, 42*, 321–341. https://doi.org/10.1017/S0370164600023993
- Fisher, R. A. (1930). *The genetical theory of natural selection*. Clarendon Press.
- Kimura, M. (1955). Solution of a process of random genetic drift with a continuous model. *Proceedings of the National Academy of Sciences of the United States of America, 41*(3), 144–150. https://doi.org/10.1073/pnas.41.3.144 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC528040)］
- Moran, P. A. P. (1958). Random processes in genetics. *Mathematical Proceedings of the Cambridge Philosophical Society, 54*(1), 60–71. https://doi.org/10.1017/S0305004100033193
- Wright, S. (1931). Evolution in Mendelian populations. *Genetics, 16*(2), 97–159. https://doi.org/10.1093/genetics/16.2.97 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1201091/)］

**网络资源**（访问日期 2026-12-01）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 4 Genetic drift and neutral diversity. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/04%3A_Genetic_Drift_and_Neutral_Diversity
- Felsenstein, J. (n.d.). *Theoretical evolutionary genetics*. https://felsenst.github.io/pgbook/pgbook.html
- Felsenstein, J. (n.d.). *PopG genetic simulation program* [Computer software]. https://felsenst.github.io/popg/popg.html
- Stearns, S. C. (2009). *EEB 122: Principles of evolution, ecology and behavior* [Video lectures]. Open Yale Courses. https://oyc.yale.edu/ecology-and-evolutionary-biology/eeb-122

---

**上一讲** [Day 028 · 第 4 周复盘：群体遗传学基础](../week04/day028-week04-review.md) ｜ **下一讲** [Day 030 · 杂合度丢失、固定概率与固定时间](day030-heterozygosity-fixation-probability-time.md)
