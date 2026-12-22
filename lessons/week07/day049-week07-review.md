# Day 049 · 第 7 周复盘：溯祖理论

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 7 周 ｜ **发布日期** 2026-12-21 ｜ **建议用时** 约 90 分钟
> **本周讲次** Day 043 至 Day 048
> **精读文献** Rosenberg 与 Nordborg（2002）

## 1 本周知识结构

```mermaid
flowchart TD
  W5["第 5 周：遗传漂变与有效群体大小"] --> A["Kingman 溯祖<br/>Day 043"]
  A --> B["基因树、TMRCA 与 θ 的估计量<br/>Day 044"]
  B --> C["人口历史与位点频谱<br/>Day 045"]
  A --> D["结构化溯祖与不完全谱系分选<br/>Day 046"]
  W6["第 6 周：迁移、群体结构与近交"] --> D
  A --> E["带重组的溯祖：ARG 与树序列<br/>Day 047"]
  B --> F["用 msprime 模拟溯祖<br/>Day 048"]
  C --> F
  E --> F
  C --> G["第 8 周：中性理论、近中性理论与连锁选择"]
  E --> G
```

本周把群体遗传学的视角从"等位基因频率如何向前变化"转为"样本的谱系如何向过去汇合"，内容可以分为三层。第一层是**基本过程**：在中性条件下，谱系与突变可以分开处理，Kingman 溯祖给出谱系的分布，突变再按泊松过程落在枝上（Day 043）。第二层是**谱系的形状与统计量**：TMRCA、总枝长、分离位点数、成对差异与位点频谱都是谱系的函数；人口史、群体结构与物种分化改变谱系的时间尺度或形状，从而改变这些统计量的期望与方差（Day 044–046）。第三层是**沿基因组的许多谱系**：重组使每个位置都有一棵局部树，ARG 与树序列把这些相互关联的树组织起来（Day 047）；溯祖模拟则把各种模型变成可以计算的零分布（Day 048）。贯穿全周的结论是：一组数据只是进化历史的一次实现，谱系本身是随机的，单个位点的谱系方差很大，关于群体参数的信息主要来自许多近似独立的谱系。第 8 周将在这一框架上加入选择。

---

## 2 核心结论

1. 以 $2N_e$ 代为单位，$k$ 条谱系以速率 $\binom{k}{2}$ 合并，等待时间相互独立且服从指数分布，合并的谱系对随机选取（Kingman 1982a, 1982b）；两条序列的成对差异因而服从几何分布。一大类可交换的繁殖模型收敛到同一过程，繁殖方式只改变时间尺度，即溯祖有效大小（Kingman 1982b；Möhle 1998）；样本与有效大小相当，或后代数分布极度偏斜而出现多重合并时，这一近似失效（Eldon & Wakeley 2006）。"线粒体夏娃"的存在是数学上的必然，并不说明瓶颈，其年代也只是一个位点上谱系的一次实现（Cann et al. 1987）（Day 043）。
2. $\mathrm{E}[T_{\mathrm{MRCA}}] = 2(1 - 1/n)$，其中一半以上来自最后两条谱系；样本的 MRCA 与群体的 MRCA 相同的概率为 $(n-1)/(n+1)$。总枝长只按 $\ln n$ 增长。$\hat\theta_W$ 与 $\hat\theta_\pi$ 都无偏，但方差中都有与序列长度无关的谱系部分（Watterson 1975；Tajima 1983）；对不重组的区段，加长序列与增加样本都难以降低这一部分，测定多个独立位点的效果要好得多（Pluzhnikov & Donnelly 1996；Felsenstein 2006）。两种估计量对测序错误与确认偏倚的敏感程度不同（Day 044）。
3. 中性恒定群体中 $\mathrm{E}[\xi_i] = \theta/i$（Fu 1995），$S$ 与 $\hat\theta_\pi$ 都是频谱的加权和。群体大小的变化相当于时间变换：扩张使基因树趋于星状、单例过多（Slatkin & Hudson 1991），衰退与瓶颈使中频变异过多。频谱适合比较少数参数化的模型（Gutenkunst et al. 2009），但不同的历史可以给出相同的频谱（Myers et al. 2008），选择与群体结构也会改变频谱。PSMC 由一个二倍体基因组估计成对溯祖速率的倒数（Li & Durbin 2011），结果须以突变率与世代时间标定，在有结构的群体中不能直接读作群体大小（Mazet et al. 2016）（Day 045）。
4. 结构化溯祖中，只有同一亚群体的谱系能够合并，谱系按反向迁移率移动（Notohara 1990）。岛屿模型中亚群体内的平均溯祖时间与迁移率无关（Strobeck 1987）；亚群体很多时，谱系先经历散布期，再在有效大小约为 $ND(1 + 1/M)$ 的收集期中合并（Wakeley 1999）；取样方案不同，同一个群体会呈现不同的频谱与"人口史"（练习 4）。分化的群体之间，基因的分化平均比群体的分化早 $2N_A$ 代；三个物种时，基因树与物种树一致的概率为 $1 - \tfrac{2}{3}e^{-T}$，不完全谱系分选（ILS）取决于内部枝长与祖先有效大小之比（Pamilo & Nei 1988）。人、黑猩猩与大猩猩之间约三成基因组的谱系与物种树不同（Scally et al. 2012）（Day 046）。
5. 带重组的溯祖中，每个位置的局部树都是 Kingman 树，重组改变的是不同位置之间的关系（Hudson 1983）。两个位点溯祖时间的相关系数为 $(R + 18)/(R^{2} + 13R + 18)$，大致按 $1/R$ 缓慢衰减，一段序列能提供的独立谱系因而有限。落在局部树上的重组事件平均有 $R\,a_n$ 次，其中只有一部分改变局部树，能由数据检出的更少（Hudson & Kaplan 1985）。树序列紧凑地表示沿基因组变化的局部树，使模拟与计算可以扩展到极大的样本（Kelleher et al. 2016；Ralph et al. 2020）；ARGweaver、Relate 与 tsinfer 在不同的近似下由数据推断这些谱系（Rasmussen et al. 2014；Speidel et al. 2019；Kelleher et al. 2019）（Day 047）。
6. 溯祖模拟先生成谱系，再撒上突变（Baumdicker et al. 2022）；倍性、`population_size` 的默认值与按长度归一化是常见的错误来源。在恒定群体中，模拟再现了 Day 044–045 的期望与方差；不重组的 20 kb 区段上，$\hat\theta_\pi$ 方差的约 87% 来自谱系，只有重组能降低这一部分。Tajima's D（Tajima 1989）的零分布依赖样本大小、重组与人口史：以 ±1.96 为临界值偏保守，忽视重组同样偏保守，瓶颈则可以使 D 偏正或偏负，取决于瓶颈距今的时间（Day 048）。
7. 本周的统计量都是谱系的函数，各自读取谱系的不同部分（表 2）。同一个统计量可以来自不同形状的谱系：亚群体内取样与随机交配群体的 $\hat\theta_\pi$ 期望相同，频谱与 D 的分布却不同（练习 4）；同一种谱系形状也可以由人口史、结构或选择产生（练习 2、练习 3）。因此，推断要建立在谱系的随机性之上，而不是把一棵估计出来的树当作历史本身（Rosenberg & Nordborg 2002；第 5 节）。

---

## 3 公式与模型速查

**表 1** 本周的公式与模型（时间以 $2N$ 代为单位，除非另行说明）

| 模型或公式 | 表达式 | 主要假设 | 出处 |
|---|---|---|---|
| 两条谱系的溯祖时间 | $\Pr(T_2 > t) = e^{-t}$，$\mathrm{E}[T_2] = 2N_e$ 代 | 二倍体 Wright–Fisher 模型，$N$ 大 | Day 043 |
| $k$ 条谱系的等待时间 | $T_k \sim \mathrm{Exp}\bigl(\binom{k}{2}\bigr)$，合并的谱系对随机选取 | $k^{2}$ 远小于 $2N$；无多重合并 | Day 043 |
| 可交换模型的时间尺度 | $c_M = \sigma^{2}/(M - 1)$，时间单位为 $1/c_M$ 代 | Cannings 模型；三条谱系同时合并的概率可以忽略 | Day 043 |
| 成对差异的分布 | $\Pr(S = j) = \frac{1}{1 + \theta}\bigl(\frac{\theta}{1 + \theta}\bigr)^{j}$ | 无限位点，区段内不重组 | Day 043 |
| TMRCA | $\mathrm{E}[T_{\mathrm{MRCA}}] = 2(1 - 1/n)$；样本与群体的 MRCA 相同的概率为 $(n-1)/(n+1)$ | 恒定群体 | Day 044 |
| 总枝长 | $\mathrm{E}[L_n] = 2a_n$，$\mathrm{Var}(L_n) = 4b_n$；$a_n = \sum_{i=1}^{n-1} 1/i$，$b_n = \sum_{i=1}^{n-1} 1/i^{2}$ | 同上 | Day 044 |
| 分离位点数 | $\mathrm{E}[S] = \theta a_n$，$\mathrm{Var}(S) = \theta a_n + \theta^{2}b_n$ | 无限位点，区段内不重组 | Day 044 |
| Watterson 估计量 | $\hat\theta_W = S/a_n$，$\mathrm{Var}(\hat\theta_W) = \theta/a_n + \theta^{2}b_n/a_n^{2}$ | 同上 | Day 044 |
| Tajima 估计量 | $\hat\theta_\pi = \binom{n}{2}^{-1}\sum_{i<j} d_{ij}$，$\mathrm{Var}(\hat\theta_\pi) = \frac{(n+1)\theta}{3(n-1)} + \frac{2(n^{2}+n+3)\theta^{2}}{9n(n-1)}$ | 同上 | Day 044 |
| 位点频谱 | $\mathrm{E}[\xi_i] = \theta/i$；$\hat\theta_\pi = \binom{n}{2}^{-1}\sum_i i(n-i)\xi_i$ | 中性恒定群体；祖先状态已知 | Day 045 |
| 群体大小变化 | $\Lambda(t) = \int_0^{t} ds/\lambda(s)$，$\Pr(T_2 > t) = e^{-\Lambda(t)}$ | 大小的变化是确定性的 | Day 045 |
| Tajima's D | $D = (\hat\theta_\pi - \hat\theta_W)/\sqrt{e_1 S + e_2 S(S - 1)}$ | 零分布依赖 $n$、重组与人口史 | Day 044、Day 048 |
| 结构化溯祖 | 亚群体 $i$ 内合并速率 $\binom{k_i}{2}/c_i$，每条谱系迁往 $j$ 的速率 $2Nm_{ij}$ | 反向迁移率；不同亚群体的谱系不能直接合并 | Day 046 |
| 岛屿模型的成对溯祖时间 | $\mathrm{E}[T_W] = D$，$\mathrm{E}[T_B] = D + (D-1)/M$ | $D$ 个大小相同的亚群体，$M = 4Nm$ | Day 046 |
| 散布期与收集期 | 散布期后谱系数的期望 $\sum_{j=0}^{n-1} M/(M+j)$；收集期 $N_e \approx ND(1 + 1/M)$ | 亚群体数远大于样本数 | Day 046 |
| 隔离模型 | $\mathrm{E}[T_B] = \tau + 2N_A$（以代计）；$d_a = d_{XY} - (\pi_X + \pi_Y)/2$ | 分裂之后没有基因流 | Day 046 |
| 不完全谱系分选 | $P_{\mathrm{con}} = 1 - \tfrac{2}{3}e^{-T}$，$T = (t_2 - t_1)/2N$ | 每个物种一条谱系；中性；无基因流 | Day 046 |
| 两个位点的相关 | $\mathrm{Corr}(T_A, T_B) = (R + 18)/(R^{2} + 13R + 18)$ | 两条序列，$R = 4Nr$ | Day 047 |
| 局部树上的重组事件 | $\mathrm{E}[B] = R\,a_n$ | 带重组的溯祖 | Day 047 |
| 重组事件数的下界 | $R_M$：四配子检验不相容的区间中互不重叠者的最大数目 | 无限位点，无重复突变 | Day 047 |
| msprime 的参数换算 | $\theta = 4N\mu L$，$\rho = 4NrL$；单倍型数为二倍体个体数的 2 倍 | `sim_ancestry` 默认二倍体、时间以代计，须设定 `population_size` | Day 048 |

表 2 按读取的谱系信息比较本周的统计量与方法；它们读取同一组谱系的不同侧面，结论应当相互印证。

**表 2** 本周的统计量与方法读取谱系的哪一部分

| 统计量或方法 | 读取的谱系信息 | 主要混淆因素 | 出处 |
|---|---|---|---|
| $\hat\theta_\pi$ | 成对溯祖时间的平均；偏重较深的枝 | 平衡选择；群体结构；较早的群体大小 | Day 044 |
| $\hat\theta_W$ | 总枝长；对末端枝与近期谱系敏感 | 测序错误；确认偏倚；近期扩张；负选择 | Day 044 |
| 位点频谱与单例比例 | 各频率类别的枝长 | 祖先状态误判；测序错误；选择；结构 | Day 045 |
| Tajima's D | 内部枝与末端枝的相对长度 | 人口史与选择都能产生；零分布依赖 $n$ 与 $\rho$ | Day 045、Day 048 |
| PSMC 与 IICR | 沿基因组的成对溯祖时间的分布 | 群体结构；突变率与世代时间的标定；近期与远古分辨率低 | Day 045 |
| $d_{XY}$、$F_{ST}$ 与净分化 | 群体间与群体内的成对溯祖时间 | 祖先多态性；同一数值可来自不同的历史 | Day 046（Day 036–037） |
| 基因树拓扑的频率 | 物种树内部枝的溯祖长度 $T$ | 基因流；选择；基因树估计的误差 | Day 046 |
| 局部树、ARG 与树序列 | 沿基因组变化的全部谱系 | 推断的不确定性；多数重组事件不可检出 | Day 047 |
| 模拟的零分布 | 指定模型下统计量的完整分布 | 模型设定（$N$、$\mu$、$r$、人口史、选择）的误差；蒙特卡罗误差 | Day 048 |

---

## 4 综合练习

练习 4 用到的模拟结果见表 3（msprime 1.4.5，参数见练习 4）。

**表 3** 岛屿模型中三种取样方案的模拟结果（每种 2 万次重复，各取 10 条序列）

| 取样方案 | $\hat\theta_\pi$ 均值 | $\hat\theta_W$ 均值 | D 的均值（标准差） | 单例比例 | $\xi_5/\xi_1$ | D 被拒绝的比例（低侧，高侧） |
|---|---|---|---|---|---|---|
| 随机交配，$N = 10^{4}$ | 9.96 | 9.99 | −0.09（0.89） | 0.354 | 0.20 | 2.5%，2.5% |
| 同一亚群体取 10 条 | 10.06 | 9.54 | 0.17（1.33） | 0.232 | 0.36 | 11.4%，14.7% |
| 每个亚群体各取 1 条 | 18.99 | 19.09 | −0.12（0.86） | 0.367 | 0.19 | 2.2%，1.9% |

临界值取随机交配群体模拟所得 D 的 2.5% 与 97.5% 分位数（−1.73 与 1.63）；单例比例与 $\xi_5/\xi_1$ 按全部重复的位点数合计；同一亚群体取样时有 2.0% 的重复没有分离位点，不计入 D。

1. **（计算）** 一个不重组区段中的谱系与多样性。某二倍体物种 $N_e = 10^{4}$，每代每碱基对的突变率 $\mu = 1.25 \times 10^{-8}$。一段 4 kb、区段内不发生重组的序列，取 $n = 30$ 条。(a) 求 θ，以及 TMRCA 的期望与标准差（以代计）。最后两条谱系的等待时间平均占 TMRCA 的多少？样本的 MRCA 就是群体 MRCA 的概率是多少？(b) 求 $\mathrm{E}[S]$ 与 $\mathrm{Var}(S)$，并把方差分为突变部分与谱系部分。样本中没有一个分离位点的概率是多少？（提示：$kT_k$ 服从速率为 $(k-1)/2$ 的指数分布。）(c) 只比较其中两条序列，二者完全相同的概率是多少？(d) 求 $\hat\theta_W$ 的变异系数。若以若干个这样的独立区段上 $\hat\theta_W$ 的平均值估计 θ，要使变异系数不超过 0.1，每个区段测 30 条与测 10 条序列时，各需要多少个区段、共测多少条序列？只测一个区段而把样本增加到 1000 条呢？
2. **（计算与解读）** 位点频谱与 Tajima's D。6 个二倍体个体（$n = 12$）的一段不重组区段，以外类群确定祖先状态后，衍生等位基因出现 1–11 次的位点数依次为 25、5、2、1、1、1、0、1、0、0、0。(a) 求 $S$、$\hat\theta_W$、$\hat\theta_\pi$ 与 Tajima's D（$n = 12$ 时 $e_1 \approx 0.02080$，$e_2 \approx 0.004888$）。(b) 单例占分离位点的比例是多少？中性恒定群体中的期望是多少？写出折叠频谱。若没有外类群，(a) 中的哪些量仍能计算？(c) 若其中 5 个单例是测序错误，(a) 的结果如何变化？(d) 在 $\theta = 10$、不重组的恒定群体中模拟 10 万次，D 的 2.5% 分位数为 −1.78，$D \le -1.28$ 的比例为 9.8%。这一区段的频谱能否说明偏离中性？单例比例约为期望的两倍，D 为什么并不显著？(e) 列出能产生这种频谱的过程，并说明如何区分。
3. **（推导与计算）** 扩张之后的两种"记忆"。以 $2N_A$ 代为时间单位，设群体在 $\tau$ 个单位以前由 $N_A$ 扩张为 $\nu N_A$，此后保持不变，即 $t < \tau$ 时 $\lambda(t) = \nu$，$t \ge \tau$ 时 $\lambda(t) = 1$。(a) 由时间变换（Day 045）推导 $\mathrm{E}[T_2] = \nu(1 - e^{-\tau/\nu}) + e^{-\tau/\nu}$，并说明 $\mathrm{E}[\hat\theta_\pi]/\theta_A = \mathrm{E}[T_2]$，其中 $\theta_A = 4N_A\mu$。(b) 取 $\nu = 10$，分别求 $\tau$ 为 0.01、0.1、1、10 时的 $\mathrm{E}[\hat\theta_\pi]/\theta_A$。$N_A = 10^{4}$ 时，这些 $\tau$ 各相当于多少代？(c) 用 Day 045 第 1.2 节的公式或 Day 048 的程序，计算 $n = 20$ 时的 $\mathrm{E}[\hat\theta_W]/\theta_A$ 与单例比例，并说明 $\hat\theta_\pi$ 与 $\hat\theta_W$ 期望之比如何随 $\tau$ 变化。(d) 结合 Day 048 表 3，说明人口史留在频谱中的信号为什么会随时间先增强、后消退；这对"D 为负说明群体扩张"的推理有什么限制？
4. **（计算与模拟解读）** 群体结构与取样方案。岛屿模型有 $D = 10$ 个亚群体，每个亚群体 $N = 1000$ 个二倍体个体，每条谱系每代以总概率 $m = 2.5 \times 10^{-4}$ 来自其他亚群体（$M = 4Nm = 1$）；一段 10 kb 的不重组区段，$\mu = 2.5 \times 10^{-8}$，即每个亚群体的 $\theta = 4N\mu L = 1$。表 3 比较了三种情形：大小为 $ND = 10^{4}$ 的随机交配群体；10 条序列都取自同一亚群体；每个亚群体各取 1 条。(a) 写出三种情形下 $\mathrm{E}[\hat\theta_\pi]$ 的理论值，并与表 3 比较。(b) 按 Day 046 的散布期公式，同一亚群体中的 10 条谱系平均约剩多少条进入收集期？据此解释第二种取样的单例比例为什么较低、$\xi_5/\xi_1$ 为什么较高。(c) 第二种取样的 D 均值为正，两侧被拒绝的比例却都远高于 2.5%。低侧为什么也会被拒绝？（提示：考虑只有一条谱系很早迁出的情形。）(d) 对第二种取样中的一个个体做 PSMC，会看到怎样的"人口史"？(e) 若要估计整个物种的 θ 并检验中性，应当怎样取样？
5. **（计算）** 基因树、物种树与分化时间。三个物种的物种树为 ((A, B), C)：A 与 B 在 100 万年前分化，二者的祖先与 C 在 140 万年前分化；世代时间为 2 年，A–B 祖先与三者祖先的有效大小都是 $10^{5}$（常染色体），每个物种取一条序列。(a) 求内部枝长 $T$，以及基因树与物种树一致、两种不一致拓扑各自的概率。(b) 求 A 与 B 两条谱系的平均溯祖时间（以年计）。若用 A 与 B 之间的平均序列差异除以 $2\mu$ 估计二者的分化时间，会得到多少？(c) 在拓扑为 ((A, C), B) 的位点上，A 与 C 的平均溯祖时间是多少？为什么不一致的基因树中，第一次合并都早于 140 万年？(d) 设线粒体谱系每代的合并速率是常染色体的 4 倍（Day 043），线粒体基因树与物种树不一致的概率是多少？若线粒体基因树与物种树一致，能否说明核基因组中很少有不完全谱系分选？(e) 10 个相互独立的核位点全部与物种树一致的概率是多少？
6. **（计算）** 重组与独立的谱系。(a) 按 Day 047 的换算（每碱基对 $R = 4 \times 10^{-4}$），求相距 1.25 kb、5 kb 与 50 kb 的两个位点成对溯祖时间的相关系数。(b) Day 047 给出：$R = 10$ 与 $R = 100$ 的区段上，两条序列沿区段平均的溯祖时间 $\bar T$ 的方差约为 0.39 与 0.087。它们各相当于多少个独立位点？(c) Day 048 中，$n = 20$、20 kb 的区段在 $\rho = 10$ 时，$\hat\theta_\pi$ 与 $\hat\theta_W$ 的谱系方差分别降为不重组时的 0.35 与 0.39。与 (b) 比较并解释。(d) 同一设定下，落在局部树上的重组事件平均有多少次？用 msprime 模拟 1 万次，平均每个区段有 30.1 棵局部树。有多大比例的事件改变了局部树？其余的事件为什么看不到？
7. **（模拟解读）** 用模拟检验一个区段。某研究在一段 20 kb 的区段（$n = 20$，$\hat\theta_W \approx 10$）得到 $D = -1.55$。按 Day 048 的设定（$N = 10^{4}$，$\mu = r = 1.25 \times 10^{-8}$，即 $\theta = \rho = 10$）各模拟 10 万次：不重组时 $D \le -1.55$ 的比例为 4.3%，$\rho = 10$ 时为 1.1%。(a) 在两种零模型下分别作双侧 5% 的检验，结论是什么？哪一个零模型更合适？以 ±1.96 为临界值呢？(b) 若只模拟 1000 次，$p \approx 0.011$ 的蒙特卡罗标准误约为多少？(c) 全基因组各区段 D 的均值约为 −0.5。用恒定群体的零模型扫描 1000 个这样的区段，会有什么问题？应当怎样建立零模型？(d) 即使在合适的人口模型下拒绝了中性，还需要排除哪些解释，才能把这一区段列为受选择的候选区段？
8. **（研究设计）** 你获得了某种鸟类一个群体中 20 个个体的高覆盖度全基因组数据、一个近缘物种的外类群基因组，以及这一物种的重组图谱，目标是推断群体的人口史，并找出可能受选择的区域。(a) 设计分析流程，说明每一步用到本周的哪些结果、依赖哪些假设。(b) PSMC 曲线显示约 5 万年前有一次"瓶颈"，全基因组的 D 为负。列出至少三种能同时产生这两个结果的历史或过程，并说明区分它们的证据。(c) 若用 Relate 或 tsinfer 推断树序列，再统计各区段局部树的形状，需要注意什么？

<details>
<summary>答案要点</summary>

1. (a) $\theta = 4N_e\mu L = 2$。$\mathrm{E}[T_{\mathrm{MRCA}}] = 2(1 - 1/30) \approx 1.933$ 个溯祖单位，约 38,700 代；标准差 $\sqrt{\sum_{k=2}^{30}[2/(k(k-1))]^{2}} \approx 1.077$ 个单位，约 21,500 代（代码验算）。最后两条谱系的等待时间期望为 1 个单位，约占 52%。样本的 MRCA 就是群体 MRCA 的概率为 $29/31 \approx 0.935$（Day 044）。(b) $a_{30} \approx 3.962$，$b_{30} \approx 1.611$；$\mathrm{E}[S] = \theta a_{30} \approx 7.92$，$\mathrm{Var}(S) \approx 7.92 + 6.44 = 14.37$，突变部分约占 55%。由 $S \mid L_n \sim \mathrm{Poisson}(\theta L_n/2)$ 与各 $kT_k$ 相互独立，$\Pr(S = 0) = \prod_{k=2}^{n}\mathrm{E}[e^{-\theta kT_k/2}] = \prod_{j=1}^{n-1} j/(j + \theta)$；$\theta = 2$ 时等于 $2/[n(n+1)] \approx 0.0022$（代码验算）。(c) $1/(1 + \theta) = 1/3$（Day 043 的几何分布）：整个区段的 θ 为 2，随机的两条序列仍有三分之一的机会完全相同。(d) $\mathrm{Var}(\hat\theta_W) \approx 0.915$，变异系数约 0.48。$k$ 个独立区段平均后变异系数为 $0.478/\sqrt{k}$，需要 23 个区段，共 690 条序列；每个区段测 10 条时，单个区段的变异系数约为 0.61，需要 37 个区段，共 370 条序列；只测一个区段、样本增至 1000 条时，变异系数仍约为 0.31（代码验算）。把测序量分配给更多的独立位点，比增加样本有效得多（Day 044 第 4.2 节；Pluzhnikov & Donnelly 1996）。
2. (a) $S = 36$，$a_{12} \approx 3.020$，$\hat\theta_W \approx 11.92$；$\sum_i i(12 - i)\xi_i = 564$，$\hat\theta_\pi = 564/66 \approx 8.55$；分母 $\sqrt{e_1 S + e_2 S(S - 1)} \approx 2.63$，$D \approx -1.28$（代码验算）。(b) 单例比例为 $25/36 \approx 0.69$，中性期望为 $1/a_{12} \approx 0.33$。折叠频谱 $\eta_1, \ldots, \eta_6$ 依次为 25、5、2、2、1、1。$i(n - i)$ 关于 $i$ 与 $n - i$ 对称，$S$、$\hat\theta_\pi$ 与 D 都只依赖折叠频谱，不需要外类群；需要祖先状态的是区分低频与高频衍生等位基因的统计量（Day 074）。(c) $S = 31$，$\hat\theta_W \approx 10.27$，$\hat\theta_\pi \approx 7.71$，$D \approx -1.12$，单例比例约为 0.65（代码验算）。5 个错误使 $\hat\theta_W$ 偏高约 16%，$\hat\theta_\pi$ 只偏高约 11%，D 更负（Day 044 第 6 节）。(d) 不能。单侧 $p \approx 0.098$，双侧约为 0.2；以 ±1.96 为临界值更保守，这次模拟中只有 1.8% 的中性区段被拒绝（代码验算）。单个不重组区段的谱系方差很大，同样的单例比例完全可能出自一棵末端枝偶然较长的中性谱系（Day 044、Day 048）。单个短区段的检验功效很低，更有力的做法是汇总许多独立区段，或在全基因组的频谱上比较人口模型（Day 045）。(e) 群体扩张（Day 045）；负选择使有害突变停留在低频，近期的选择性清除使连锁区段的频谱偏向稀有变异（第 8 周）；测序错误（Day 044）；后代数分布极度偏斜时的多重合并（Day 043）。人口史作用于整个基因组，选择只作用于特定位点及其连锁区域（Day 045 第 2.2 节），繁殖方式造成的多重合并同样作用于整个基因组；比较同义与非同义位点、功能元件附近与远处的频谱，有助于把选择与全基因组的过程区分开；测序错误可以通过提高覆盖度、验证单例或比较不同的测序批次来检查。
3. (a) 合并的风险率为 $1/\lambda(t)$，$\Pr(T_2 > t) = e^{-\Lambda(t)}$，$\mathrm{E}[T_2] = \int_0^\infty e^{-\Lambda(t)}\,dt$。$t < \tau$ 时 $\Lambda(t) = t/\nu$，这一段积分为 $\nu(1 - e^{-\tau/\nu})$；$t \ge \tau$ 时 $\Lambda(t) = \tau/\nu + (t - \tau)$，积分为 $e^{-\tau/\nu}$。由 $\mathrm{E}[\hat\theta_\pi] = 2\mu\,\mathrm{E}[T_2]$（$T_2$ 以代计）即得。(b) 依次约为 1.009、1.090、1.856 与 6.689，$\tau \to \infty$ 时趋于 10；分别相当于 200、2000、2 万与 20 万代（代码验算）。(c) $\mathrm{E}[\hat\theta_W]/\theta_A$ 依次约为 1.025、1.242、2.785 与 7.463，单例比例依次约为 0.30、0.41、0.57 与 0.36（恒定群体为 0.28），$\hat\theta_\pi$ 与 $\hat\theta_W$ 期望之比依次约为 0.98、0.88、0.67 与 0.90；$\tau = 100$ 时两者都约为 10.0，比值恢复为 1.00。每种情形各 2 万次 msprime 模拟的结果与之相符，差异都在 1.5 个标准误以内（代码验算）。(d) 扩张之后，新的突变首先落在近期的末端枝上，$\hat\theta_W$ 与单例比例先上升；$\hat\theta_\pi$ 偏重较深的枝，要等较深的谱系也落入扩张之后才赶上来。$\tau$ 远大于新群体的时间尺度 $\nu$ 时，两者都趋于 $\nu\theta_A$，频谱恢复中性的形状。瓶颈同理：近期的瓶颈使 D 偏正，较早的瓶颈之后，恢复期积累的稀有变异使 D 偏负，更久远时信号消失（Day 048 表 3）。因此，D 的符号与大小取决于事件的时间：D 为负不能直接推出扩张，更不能确定扩张的时间；D 接近 0 也不能说明群体大小恒定。
4. (a) 随机交配群体：$\mathrm{E}[T_2] = 2ND$ 代，以 $2N$ 代为单位等于 $D = 10$，故 $\mathrm{E}[\hat\theta_\pi] = 10$。同一亚群体：$\mathrm{E}[T_W] = D = 10$，与迁移率无关（Strobeck 1987），期望也是 10。每个亚群体各取 1 条：$\mathrm{E}[T_B] = D + (D-1)/M = 19$。模拟值 9.96、10.06 与 18.99 都与之相符。前两种情形的 $\hat\theta_\pi$ 期望相同，谱系的形状却不同。(b) $\sum_{j=0}^{9} 1/(1 + j) \approx 2.93$ 条（$M = 1$；$D$ 只有 10，这只是粗略的近似）。散布期中的本地合并在近期迅速发生，剩下约 3 条祖先谱系，再在有效大小约为 $ND(1 + 1/M) = 2 \times 10^{4}$ 的收集期中缓慢合并（Wakeley 1999）。每条祖先谱系带着一簇样本，这些长枝上的突变表现为中频变异，于是单例比例低于随机交配群体（0.23 对 0.35），$\xi_5/\xi_1$ 高于中性期望 0.2，与 Day 045 中群体衰退的频谱相似（Day 046 第 1.3 节）。(c) 散布期的结局本身是随机的。若全部谱系在任何一条迁出之前就已在本地合并，样本谱系近似于一个小群体中的 Kingman 树，分离位点很少；若只有一条谱系很早迁出，它要在收集期中等很久才与其余谱系合并，形成一条很长的末端枝，带来大量单例，D 很负；若样本分成两三簇，D 很正。谱系形状的方差增大，D 的分布向两侧变宽（标准差 1.33 对 0.89），以随机交配群体为零模型的检验在两侧都产生大量假阳性（表 3）。(d) 同一亚群体中两条谱系的溯祖速率在近期较高，远古时较低（先要在收集期中相遇），IICR 向过去上升；PSMC 会把它读作群体在近期缩小，而模型中各亚群体的大小始终不变（Mazet et al. 2016；Day 045 第 4.2 节）。(e) 应尽量分散取样，每个亚群体取少量个体：这时样本谱系近似于有效大小为 $N_e$ 的 Kingman 溯祖，D 的零分布与随机交配群体接近（表 3 第三行）。若关心某个局部群体，则应先用第 6 周的方法描述结构，再在包含结构的模型下模拟零分布（Day 048）。
5. (a) 间隔 40 万年即 20 万代，$T = 200000/(2 \times 10^{5}) = 1$；一致的概率为 $1 - \tfrac{2}{3}e^{-1} \approx 0.755$，两种不一致拓扑各约 0.123（Day 046）。另有 $\tfrac{1}{3}e^{-1} \approx 0.123$ 的概率拓扑一致，但 a 与 b 在三者的祖先中才合并。(b) 两条谱系在 50 万代以前不能合并，此后每代以 $1/(2N)$ 的概率合并；在三者的祖先中，第三条谱系不改变 a 与 b 这一对谱系的合并速率，因此平均溯祖时间为 $500000 + 2N = 70$ 万代，即 140 万年。由序列差异估计的"分化时间"约为 140 万年，比 A 与 B 的物种分化早 40%，恰好等于 C 分出的时间（Day 046 第 2.1 节）。(c) 不一致的拓扑只能产生于 a 与 b 在 A–B 祖先中没有合并的情形，第一次合并必然发生在三者的祖先中，即早于 140 万年（Day 046 第 3.1 节）。三条谱系第一次合并的等待时间平均为 $2N/3$ 代，与哪一对合并无关，因此 A 与 C 的平均溯祖时间为 $700000 + 66667 \approx 76.7$ 万代，约 153 万年。用 msprime 模拟 2 万次，三种拓扑的频率为 0.756、0.125 与 0.119，a 与 b 的平均溯祖时间约为 69.9 万代，不一致位点上 a 与 c 的平均溯祖时间约为 76.6 万代（代码验算）。(d) $T_{\mathrm{mt}} = 4$，不一致的概率为 $\tfrac{2}{3}e^{-4} \approx 0.012$。线粒体的有效大小较小，谱系分选快得多（Day 046 第 3.2 节），但它只是一个位点：它与物种树一致只说明这一个位点的谱系，在同样的物种树下，约四分之一的核位点仍会与物种树不一致。(e) $0.755^{10} \approx 0.060$，至少一个位点不一致的概率约为 0.94（代码验算）。
6. (a) $R$ 依次为 0.5、2 与 20，相关系数约为 0.75、0.42 与 0.056（代码验算）。(b) 单个位点上 $T$ 的方差为 1，$k$ 个独立位点平均值的方差为 $1/k$，因此分别相当于约 2.6 与 11.5 个独立位点。$R$ 增加 10 倍，独立位点数只增加约 4.5 倍，因为相关系数大致按 $1/R$ 缓慢衰减（Day 047 第 1.2 节）。(c) 两者都与 $R = 10$ 时两条序列的 0.39 相近：重组把一段序列分为若干部分独立的局部树，谱系方差随之下降，下降的程度由沿序列的谱系相关决定；突变方差由突变数决定，与重组无关（Day 048 第 2.3 节）。(d) $\mathrm{E}[B] = R\,a_{20} = 10 \times 3.548 \approx 35.5$。30.1 棵局部树意味着平均有 29.1 次改变，约占 82%（代码验算），与 Day 047 表 2 的比例（146/177，约 0.82）相近。其余的事件把剪下的子树接回原来的枝上，两侧的局部树完全相同（Day 047 第 1.3 节）。能由数据检出的事件更少：$R_M$ 只计数四配子检验中互不重叠的不相容区间（Day 047 第 2.2 节）。
7. (a) 不重组的零模型下双侧 $p \approx 0.086$，不显著；$\rho = 10$ 的零模型下 $p \approx 0.021$，在 5% 水平上显著（代码验算）。这一区段有重组，后者更合适：忽视重组会高估谱系方差，使检验偏保守（Day 048 第 2.3 节）。以 ±1.96 为临界值不能拒绝，这一临界值本身就偏保守（Day 048）。(b) 模拟 $K$ 次时标准误为 $\sqrt{p(1-p)/K}$；$K = 1000$ 时为 $\sqrt{0.011 \times 0.989/1000} \approx 0.0033$，约为 $p$ 的 30%；10 万次时约为 0.00033。尾部概率越小，所需的重复越多。(c) 全基因组的 D 偏负，提示人口史（例如扩张）或广泛的连锁选择。以恒定群体为零模型，负的 D 会被系统地判为显著，候选区段中充满假阳性（练习 3）。即使全部区段都是中性的，按双侧 5% 的水平也预期约有 50 个被拒绝，还需要校正多重检验。较好的做法是先由全基因组数据拟合人口史，再在拟合的模型下按各区段的重组率模拟零分布；或者把各区段与全基因组的经验分布比较，只把极端的离群区段作为候选（Day 045、Day 048）。(d) 测序错误与比对问题造成的单例过多（练习 2）；局部突变率或重组率的异常；群体结构与取样（练习 4）；背景选择等连锁选择的普遍影响（第 8 周）。此外还需要独立的证据，例如功能注释、在其他群体中的重复与其他中性检验（Day 074）。
8. (a) 一个合理的流程是：质量控制，过滤覆盖度异常与重复区域，用外类群确定祖先状态（Day 044 第 6 节、Day 045）；用第 6 周的方法检查样本中的结构与近亲，因为结构与取样会改变频谱与 IICR（练习 4）；按区段计算 $\hat\theta_\pi$、$\hat\theta_W$ 与 D，并汇总全基因组的频谱；用 PSMC 推断成对溯祖速率随时间的变化，结果以突变率与世代时间标定（Day 045）；在频谱上比较少数参数化的人口模型（Gutenkunst et al. 2009），结果对模型设定敏感，不应过度解读细节（Myers et al. 2008）；在拟合的人口模型下，按重组图谱用 msprime 模拟各区段的零分布，并先在有解析结果的情形下核对模拟（Day 048）；最后比较观察值与零分布，校正多重检验，并用其他证据检验候选区段（练习 7）。(b) 其一，群体真实地收缩、而后扩张；其二，群体总大小不变，但存在群体结构，或迁移率随时间变化，IICR 呈现虚假的瓶颈（Mazet et al. 2016）；其三，连锁选择使全基因组的频谱偏向稀有变异（第 8 周）；此外，多重合并也会产生过多的单例（Day 043）。可以比较来自不同地点的个体的 PSMC 曲线，用多个群体的联合频谱或隔离–迁移模型检验结构（Day 046）；比较高重组与低重组区段、功能元件附近与远处的频谱，因为连锁选择的影响随这些因素变化，人口史则不随之变化；并检查整个频谱的形状是否与所拟合的人口模型相符。(c) 推断的局部树是统计估计，拓扑与时间都有误差，误差的大小随样本数、标记密度与方法的近似而变（Day 047 第 4 节）。把它们当作已知的谱系，正是 Rosenberg 与 Nordborg（2002）批评的"先估计一棵树、再据此讲述历史"在全基因组时代的翻版。应当先在模拟数据上评估推断的误差（用 msprime 模拟、推断、再与真实谱系比较），并尽量使用能表达不确定性的输出，例如 ARGweaver 的后验样本（Rasmussen et al. 2014）。

</details>

---

## 5 文献精读：Rosenberg 与 Nordborg（2002）

**出处与背景.** 本文是发表于 *Nature Reviews Genetics* 第 3 卷的综述。溯祖理论建立于 1980 年代初（Kingman 1982a；Hudson 1983）；到本文发表时，基因分型技术的进步使多态数据越来越多地用于推断迁移与选择等群体过程（Rosenberg & Nordborg 2002）。

**研究问题.** 多态数据反映的是一段独特、复杂、不可重复的进化历史，传统的分析方法没有考虑这一点。溯祖这一随机过程如何为多态数据的分析提供统一的统计框架？谱系的随机性对数据分析意味着什么（Rosenberg & Nordborg 2002）？

**方法.** 作者从中性条件下"样本谱系随机挑选亲本"的直观描述出发介绍标准溯祖，再讨论突变、重组以及影响谱系的各种因素。图 2 用同一个模型（样本大小为 10 的标准溯祖）生成了多棵随机基因树，树与树之间的差异完全来自偶然；图 3 用带重组的标准溯祖模拟了一个由 6 条单倍型组成的样本（Rosenberg & Nordborg 2002）。

**主要结果.**
- 遗传多态来自未知基因谱系的枝上发生的突变，分析多态数据因而需要谱系模型；谱系与突变各有随机变异，数据分析必须同时纳入这两种变异来源（Rosenberg & Nordborg 2002）。
- 即使模型与参数完全相同，进化过程的不同实现也会产生差异很大的基因树（图 2）；一组数据只是其中的一次实现。
- 有些因素只改变溯祖的速率，另一些还改变基因树的形状（Rosenberg & Nordborg 2002）；前者如繁殖方式的差异（Day 043），后者如扩张、衰退与群体结构（Day 045–046）。
- 重组可以方便地纳入谱系框架（Rosenberg & Nordborg 2002）；有重组时，序列的不同区段有不同的谱系（Day 047）。
- 系统发育分析与溯祖分析都使用树，但二者有根本的区别：系统发育方法估计的是物种之间的系统树，溯祖则把谱系当作随机变量。作者批评了先由序列估计一棵树、再据此讲述群体历史的常见做法（Rosenberg & Nordborg 2002）。

**评价.**
- *贡献*：第一，它用很短的篇幅概括了本周反复出现的主题：数据是一次实现，谱系方差不能靠增加样本消除（Day 044 表 1；Day 048；练习 1）。第二，它区分了"树"在系统发育学与群体遗传学中的不同角色：一个位点的基因树既不等于群体的历史，也不一定等于物种树（Day 046；练习 5）。第三，它把谱系的随机性纳入统计推断的框架；Felsenstein（1992）表明，利用整棵基因树的估计远比基于分离位点数或成对差异的估计有效，谱系未知时，这部分信息只能在谱系的分布上推断。
- *局限*：第一，本文发表于全基因组测序普及之前；PSMC（Li & Durbin 2011）、树序列（Kelleher et al. 2016）与大规模的谱系推断（Speidel et al. 2019；Kelleher et al. 2019）都在其后出现，"沿基因组的许多谱系"如今已可以由数据估计（Day 047）。第二，在谱系的分布上积分的计算量很大，实践中常改用汇总统计量与模拟（Day 048）或 SMC 一类近似（Day 045、Day 047），代价是损失信息或引入模型误差。
- *后续*：Day 045–048 的内容可以看作这一框架此后的发展：由单个基因组读出人口史（Li & Durbin 2011），由数十万个基因组推断树序列（Kelleher et al. 2019），以及把模拟变成检验统计量的常规工具（Baumdicker et al. 2022）。

**讨论题.**
1. 作者强调多态数据反映的是不可重复的历史。结合 Day 044 表 1 与练习 1，说明为什么增加样本不能弥补这一点，而增加独立位点可以。
2. 若只有一个不重组的位点（例如线粒体），应当如何报告 TMRCA 或分化时间的不确定性（图 2；Day 043 第 5 节）？
3. 先估计一棵基因树、再据此讲述群体历史，问题出在哪里？由全基因组推断的树序列是否仍有同样的问题？
4. 把本周遇到的因素（繁殖方式、扩张、瓶颈、群体结构、重组）按"只改变溯祖速率"与"还改变基因树形状"归类，并说明各自对频谱与 D 的影响。重组属于哪一类？

---

## 6 自测清单

- [ ] 我能由 Wright–Fisher 模型推导两条与 $k$ 条谱系的溯祖时间，并说明 Kingman 溯祖的适用条件与失效情形。
- [ ] 我能计算 TMRCA、总枝长、分离位点数以及两种 θ 估计量的期望与方差，并区分突变方差与谱系方差。
- [ ] 我能由位点频谱计算 $S$、$\hat\theta_W$、$\hat\theta_\pi$ 与 Tajima's D，并列出使频谱偏离中性期望的原因。
- [ ] 我能用时间变换计算群体大小变化下的成对溯祖时间，说明人口史的频谱信号如何随时间变化，并解读 PSMC 的结果。
- [ ] 我能写出结构化溯祖的事件速率，说明取样方案如何改变频谱与表观的人口史，并计算三个物种时 ILS 的概率。
- [ ] 我能计算两个位点溯祖时间的相关系数与局部树上的重组事件数，并说明 ARG 推断的局限。
- [ ] 我能用 msprime 正确设定参数，模拟零分布，并判断模拟与理论之差是否超出蒙特卡罗误差。
- [ ] 我能说明 Rosenberg 与 Nordborg（2002）为什么把谱系当作随机变量，并据此评价对单个位点基因树的解读。

---

## 参考文献

- Baumdicker, F., Bisschop, G., Goldstein, D., Gower, G., Ragsdale, A. P., Tsambos, G., Zhu, S., Eldon, B., Ellerman, E. C., Galloway, J. G., Gladstein, A. L., Gorjanc, G., Guo, B., Jeffery, B., Kretzschmar, W. W., Lohse, K., Matschiner, M., Nelson, D., Pope, N. S., … Kelleher, J. (2022). Efficient ancestry and mutation simulation with msprime 1.0. *Genetics, 220*(3), iyab229. https://doi.org/10.1093/genetics/iyab229 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9176297)］
- Cann, R. L., Stoneking, M., & Wilson, A. C. (1987). Mitochondrial DNA and human evolution. *Nature, 325*(6099), 31–36. https://doi.org/10.1038/325031a0
- Eldon, B., & Wakeley, J. (2006). Coalescent processes when the distribution of offspring number among individuals is highly skewed. *Genetics, 172*(4), 2621–2633. https://doi.org/10.1534/genetics.105.052175 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1456405)］
- Felsenstein, J. (1992). Estimating effective population size from samples of sequences: Inefficiency of pairwise and segregating sites as compared to phylogenetic estimates. *Genetical Research, 59*(2), 139–147. https://doi.org/10.1017/S0016672300030354 ［[作者主页全文](https://felsenst.github.io/papers/ne/ne.pdf)］
- Felsenstein, J. (2006). Accuracy of coalescent likelihood estimates: Do we need more sites, more sequences, or more loci? *Molecular Biology and Evolution, 23*(3), 691–700. https://doi.org/10.1093/molbev/msj079 ［[作者主页全文](https://felsenst.github.io/papers/coalpower/coalpower.pdf)］
- Fu, Y.-X. (1995). Statistical properties of segregating sites. *Theoretical Population Biology, 48*(2), 172–197. https://doi.org/10.1006/tpbi.1995.1025
- Gutenkunst, R. N., Hernandez, R. D., Williamson, S. H., & Bustamante, C. D. (2009). Inferring the joint demographic history of multiple populations from multidimensional SNP frequency data. *PLoS Genetics, 5*(10), e1000695. https://doi.org/10.1371/journal.pgen.1000695 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2760211)］
- Hudson, R. R. (1983). Properties of a neutral allele model with intragenic recombination. *Theoretical Population Biology, 23*(2), 183–201. https://doi.org/10.1016/0040-5809(83)90013-8
- Hudson, R. R., & Kaplan, N. L. (1985). Statistical properties of the number of recombination events in the history of a sample of DNA sequences. *Genetics, 111*(1), 147–164. https://doi.org/10.1093/genetics/111.1.147 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1202594)］
- Kelleher, J., Etheridge, A. M., & McVean, G. (2016). Efficient coalescent simulation and genealogical analysis for large sample sizes. *PLoS Computational Biology, 12*(5), e1004842. https://doi.org/10.1371/journal.pcbi.1004842 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4856371)］
- Kelleher, J., Wong, Y., Wohns, A. W., Fadil, C., Albers, P. K., & McVean, G. (2019). Inferring whole-genome histories in large population datasets. *Nature Genetics, 51*(9), 1330–1338. https://doi.org/10.1038/s41588-019-0483-y ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6726478)］
- Kingman, J. F. C. (1982a). The coalescent. *Stochastic Processes and their Applications, 13*(3), 235–248. https://doi.org/10.1016/0304-4149(82)90011-4 ［[Elsevier 开放存档全文](https://doi.org/10.1016/0304-4149%2882%2990011-4)］
- Kingman, J. F. C. (1982b). On the genealogy of large populations. *Journal of Applied Probability, 19A*, 27–43. https://doi.org/10.1017/S0021900200034446
- Li, H., & Durbin, R. (2011). Inference of human population history from individual whole-genome sequences. *Nature, 475*(7357), 493–496. https://doi.org/10.1038/nature10231 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3154645)］
- Mazet, O., Rodríguez, W., Grusea, S., Boitard, S., & Chikhi, L. (2016). On the importance of being structured: Instantaneous coalescence rates and human evolution—lessons for ancestral population size inference? *Heredity, 116*(4), 362–371. https://doi.org/10.1038/hdy.2015.104 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4806692)］
- Möhle, M. (1998). Robustness results for the coalescent. *Journal of Applied Probability, 35*(2), 438–447. https://doi.org/10.1239/jap/1032192859
- Myers, S., Fefferman, C., & Patterson, N. (2008). Can one learn history from the allelic spectrum? *Theoretical Population Biology, 73*(3), 342–348. https://doi.org/10.1016/j.tpb.2008.01.001
- Notohara, M. (1990). The coalescent and the genealogical process in geographically structured population. *Journal of Mathematical Biology, 29*(1), 59–75. https://doi.org/10.1007/BF00173909
- Pamilo, P., & Nei, M. (1988). Relationships between gene trees and species trees. *Molecular Biology and Evolution, 5*(5), 568–583. https://doi.org/10.1093/oxfordjournals.molbev.a040517
- Pluzhnikov, A., & Donnelly, P. (1996). Optimal sequencing strategies for surveying molecular genetic diversity. *Genetics, 144*(3), 1247–1262. https://doi.org/10.1093/genetics/144.3.1247 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1207616)］
- Ralph, P., Thornton, K., & Kelleher, J. (2020). Efficiently summarizing relationships in large samples: A general duality between statistics of genealogies and genomes. *Genetics, 215*(3), 779–797. https://doi.org/10.1534/genetics.120.303253 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7337078)］
- Rasmussen, M. D., Hubisz, M. J., Gronau, I., & Siepel, A. (2014). Genome-wide inference of ancestral recombination graphs. *PLoS Genetics, 10*(5), e1004342. https://doi.org/10.1371/journal.pgen.1004342 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4022496)］
- Rosenberg, N. A., & Nordborg, M. (2002). Genealogical trees, coalescent theory and the analysis of genetic polymorphisms. *Nature Reviews Genetics, 3*(5), 380–390. https://doi.org/10.1038/nrg795 ［[作者实验室全文](https://rosenberglab.stanford.edu/papers/coalnrg.pdf)］
- Scally, A., Dutheil, J. Y., Hillier, L. W., Jordan, G. E., Goodhead, I., Herrero, J., Hobolth, A., Lappalainen, T., Mailund, T., Marques-Bonet, T., McCarthy, S., Montgomery, S. H., Schwalie, P. C., Tang, Y. A., Ward, M. C., Xue, Y., Yngvadottir, B., Alkan, C., Andersen, L. N., … Durbin, R. (2012). Insights into hominid evolution from the gorilla genome sequence. *Nature, 483*(7388), 169–175. https://doi.org/10.1038/nature10842 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3303130)］
- Slatkin, M., & Hudson, R. R. (1991). Pairwise comparisons of mitochondrial DNA sequences in stable and exponentially growing populations. *Genetics, 129*(2), 555–562. https://doi.org/10.1093/genetics/129.2.555 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1204643)］
- Speidel, L., Forest, M., Shi, S., & Myers, S. R. (2019). A method for genome-wide genealogy estimation for thousands of samples. *Nature Genetics, 51*(9), 1321–1329. https://doi.org/10.1038/s41588-019-0484-x ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7610517)］
- Strobeck, C. (1987). Average number of nucleotide differences in a sample from a single subpopulation: A test for population subdivision. *Genetics, 117*(1), 149–153. https://doi.org/10.1093/genetics/117.1.149 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1203183)］
- Tajima, F. (1983). Evolutionary relationship of DNA sequences in finite populations. *Genetics, 105*(2), 437–460. https://doi.org/10.1093/genetics/105.2.437 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1202167)］
- Tajima, F. (1989). Statistical method for testing the neutral mutation hypothesis by DNA polymorphism. *Genetics, 123*(3), 585–595. https://doi.org/10.1093/genetics/123.3.585 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1203831)］
- Wakeley, J. (1999). Nonequilibrium migration in human history. *Genetics, 153*(4), 1863–1871. https://doi.org/10.1093/genetics/153.4.1863
- Watterson, G. A. (1975). On the number of segregating sites in genetical models without recombination. *Theoretical Population Biology, 7*(2), 256–276. https://doi.org/10.1016/0040-5809(75)90020-9

本周其余文献见 Day 043–048 各讲的参考文献，汇总于 [references.bib](../../references.bib)。

---

**下周预告** 第 8 周 · 中性理论、近中性理论与连锁选择（[Day 050：中性理论与分子钟](../week08/day050-neutral-theory-molecular-clock.md)）
