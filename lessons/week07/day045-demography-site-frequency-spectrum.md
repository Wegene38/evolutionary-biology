# Day 045 · 溯祖 III：人口历史与位点频谱（SFS）

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 7 周 溯祖理论 ｜ **发布日期** 2026-12-17 ｜ **建议用时** 约 120 分钟（讲义 45′ · 主读 40′ · 练习 35′）
> **主读** SPG 第 7 章 Schiffels & Wang（2020）*MSMC and MSMC2: The Multiple Sequentially Markovian Coalescent*；Coop 讲义第 4 章 *Genetic Drift and Neutral Diversity*（溯祖与中性多样性部分）
> **关键词** site frequency spectrum (SFS) · derived allele · folded SFS · polarization error · variable population size · time change · star-like genealogy · population expansion · bottleneck · joint SFS · diffusion approximation · composite likelihood · identifiability · sequentially Markovian coalescent (SMC) · PSMC · inverse instantaneous coalescence rate (IICR)

## 学习目标

完成本讲后，应能够：

1. 定义展开与折叠的位点频谱，推导中性恒定群体中 $\mathrm{E}[\xi_i] = \theta/i$，并把分离位点数与 $\hat\theta_\pi$ 写成频谱的加权和；
2. 用时间变换描述群体大小变化时的溯祖过程，判断扩张、衰退与瓶颈如何改变基因树的形状、位点频谱以及 $\hat\theta_W$ 与 $\hat\theta_\pi$ 的关系；
3. 说明 ∂a∂i 一类基于位点频谱的人口史推断方法的原理，以及位点频谱在可辨识性与精度上的根本局限；
4. 说明 PSMC 如何由单个二倍体基因组推断有效群体大小的历史，并评价其时间分辨率、标定参数与群体结构造成的混淆。

---

## 1 位点频谱

### 1.1 定义

在无限位点模型下，每个分离位点只有两种状态：突变发生之前的祖先等位基因，与突变产生的**衍生等位基因**（derived allele）。设样本含 $n$ 条序列，记 $\xi_i$ 为衍生等位基因恰好出现在 $i$ 条序列中的分离位点数，$i = 1, \ldots, n-1$。向量 $(\xi_1, \ldots, \xi_{n-1})$ 称为**位点频谱**（site frequency spectrum, SFS），其中 $\xi_1$ 就是 Day 044 讨论的单例位点数。

判断哪一个等位基因是衍生的，需要借助外类群（Day 012）：通常把与近缘物种相同的等位基因视为祖先状态。这一步并不总是可靠。若外类群的谱系在该位点也发生过突变，祖先状态就会被判反，原本频率为 $i$ 的位点被计入 $n - i$。这类**定向错误**（polarization error）对高频衍生等位基因的影响最大（练习 2）。无法确定祖先状态时，只能使用**折叠频谱**（folded SFS），即按次要等位基因的频率计数：$\eta_i = \xi_i + \xi_{n-i}$（$i < n/2$）；$n$ 为偶数时 $\eta_{n/2} = \xi_{n/2}$。

Day 044 的两个统计量都是频谱的线性函数：

$$S = \sum_{i=1}^{n-1}\xi_i, \qquad \hat\theta_\pi = \binom{n}{2}^{-1}\sum_{i=1}^{n-1} i(n-i)\,\xi_i .$$

频谱舍弃了位点沿基因组的排列与连锁信息，但它易于从大样本中计算，在许多模型下又能写出期望，因此是推断人口史最常用的汇总统计量之一。Day 074 的多种中性检验，本质上也是在比较对频谱的不同加权。

### 1.2 中性恒定群体中的期望

Fu（1995）推导了频谱各分量的均值与方差，其中最基本的结果是

$$\mathrm{E}[\xi_i] = \frac{\theta}{i}, \qquad i = 1, \ldots, n-1 .$$

这可以由 Day 044 的谱系推理得到。在 $k$ 条谱系并存的阶段（长度 $T_k$），每条谱系都有若干个样本后代，发生在它上面的突变在样本中的频率就等于它的后代数。在 Kingman 溯祖下，$k$ 条谱系的后代数在把 $n$ 分成 $k$ 个正整数之和的全部 $\binom{n-1}{k-1}$ 种方式中均匀分布（Day 044 练习 2 中 Pólya 坛子的推广），因此指定的一条谱系恰有 $i$ 个后代的概率为 $\binom{n-i-1}{k-2}\big/\binom{n-1}{k-1}$。突变在每条谱系上以速率 $\theta/2$ 发生，于是

$$\mathrm{E}[\xi_i] = \frac{\theta}{2}\sum_{k=2}^{n} k\,\mathrm{E}[T_k]\,\binom{n-i-1}{k-2}\binom{n-1}{k-1}^{-1} .$$

代入 $\mathrm{E}[T_k] = 2/[k(k-1)]$ 并利用组合恒等式求和，即得 $\theta/i$（练习 1）。群体大小变化时，随机配对的规则不变（第 2.1 节），上式依然成立，只需代入相应的 $\mathrm{E}[T_k]$；第 2.2 节的数值就是这样算出的。

$\theta/i$ 有几个直接推论。第一，单例位点数的期望恰为 θ，与样本大小无关。第二，频率为 $i$ 的位点占全部分离位点的比例为 $(1/i)/a_n$：$n = 10$ 时单例约占 35%，$n = 20$ 时约占 28%。第三，对 $\theta/i$ 求和与加权，分别得到 Day 044 的 $\mathrm{E}[S] = \theta a_n$ 与 $\mathrm{E}[\hat\theta_\pi] = \theta$。从扩散近似（Day 029）的角度看，同一结果对应于群体中衍生等位基因频率的期望密度 $\theta/x$：对二项抽样积分，$\int_0^1 (\theta/x)\binom{n}{i}x^{i}(1-x)^{n-i}\,dx = \theta/i$。第 3 节的 ∂a∂i 正是沿着这条路线，先由扩散方程求出群体中的频率分布，再换算为样本的期望频谱。

---

## 2 群体大小变化时的溯祖

### 2.1 时间变换

设 $t$ 为向过去计的时间，以参考大小 $N_A$ 的 $2N_A$ 代为单位，$\lambda(t) = N(t)/N_A$ 为 $t$ 时刻的相对群体大小。群体越小，谱系合并得越快：$k$ 条谱系在 $t$ 时刻的合并速率为 $\binom{k}{2}/\lambda(t)$。定义累积的合并强度

$$\Lambda(t) = \int_0^{t}\frac{ds}{\lambda(s)},$$

以 $\Lambda$ 计时，谱系就服从标准的 Kingman 溯祖；Griffiths 与 Tavaré（1994）在这一框架下建立了群体大小按给定方式变化时的抽样理论。由此有两个推论。第一，群体大小的变化只拉伸或压缩各段等待时间，拓扑的分布与恒定群体相同，树形的差异全部来自枝长。第二，两条谱系在 $t$ 之前仍未合并的概率为 $\Pr(T > t) = e^{-\Lambda(t)}$，它们在 $t$ 时刻的合并风险率为 $1/\lambda(t)$。也就是说，成对溯祖时间的分布完整地记录了群体大小的历史，第 4 节的 PSMC 正是利用这一点。

多样性因此反映过去，而不是现在。$\mathrm{E}[\hat\theta_\pi] = \theta\,\mathrm{E}[T]$，其中 $\theta = 4N_A\mu$，$T$ 为成对溯祖时间。设群体原为 $N_A$，在距今 $\tau$ 时扩张为 $10N_A$ 并保持至今。$\tau = 0.1$ 时 $\mathrm{E}[T] = 1.09$，多样性只比扩张前高 9%；即使 $\tau = 20$，$\mathrm{E}[T]$ 也只有 8.78，仍未达到新的平衡值 10（练习 3）。多样性要经过以新的 $2N$ 代计的数个时间单位才能追上群体大小的变化，这与 Day 031 中"长期有效大小接近各代大小的调和平均"是同一现象的两种表述。

### 2.2 扩张、衰退与瓶颈

表 1 比较了四种人口史下的期望值，数值由第 1.2 节的公式计算，并经模拟验证。

**表 1** 不同人口史下两种估计量的期望与单例比例（$n = 20$，$\theta = 4N_A\mu$；时间以 $2N_A$ 代为单位，向过去计）

| 情景 | 群体大小的历史 | $\mathrm{E}[\hat\theta_W]/\theta$ | $\mathrm{E}[\hat\theta_\pi]/\theta$ | $\hat\theta_\pi$ 与 $\hat\theta_W$ 期望之比 | 单例占分离位点的比例 |
|---|---|---|---|---|---|
| 恒定 | 始终为 $N_A$ | 1.000 | 1.000 | 1.00 | 0.28 |
| 扩张 | 0–0.1 为 $10N_A$，更早为 $N_A$ | 1.242 | 1.090 | 0.88 | 0.41 |
| 衰退 | 0–0.1 为 $0.1N_A$，更早为 $N_A$ | 0.354 | 0.431 | 1.22 | 0.13 |
| 瓶颈 | 0.05–0.06 为 $0.02N_A$，其余时间为 $N_A$ | 0.572 | 0.633 | 1.11 | 0.24 |

**扩张。** 近期群体很大，谱系在近期几乎不合并，各谱系都带着一段长度约等于扩张时间的末端枝进入祖先群体，再在那里合并。基因树因此趋于"星状"：末端枝长，内部枝相对较短。Slatkin 与 Hudson（1991）指出，在快速指数增长的群体中，大多数溯祖事件集中在一个较窄的时间范围内，基因树接近星状，成对差异数的分布接近泊松分布。末端枝上的突变都是单例，于是单例过多，$\hat\theta_W$ 大于 $\hat\theta_\pi$，Tajima's D 的期望为负。$n = 10$ 时，这一扩张几乎只改变了单例（期望由 θ 增至 $1.43\theta$）与二例位点，其余频率类别几乎不变（练习 4）。Keinan 与 Clark（2012）认为，人类近期的爆发式增长造成了稀有变异的过剩。

**衰退。** 近期群体很小，谱系在近期迅速合并，只剩少数谱系进入较大的祖先群体，在那里缓慢合并，留下很长的内部枝。内部枝上的突变出现在中等频率，于是单例不足、中频变异过多，$\hat\theta_\pi$ 大于 $\hat\theta_W$，Tajima's D 的期望为正。

**瓶颈。** 一次短暂而严重的瓶颈，相当于在某个时刻把一部分谱系捆在一起：在瓶颈中合并的谱系变成数目较少的祖先谱系，随后又像衰退情景那样在祖先群体中缓慢合并。其效应取决于瓶颈的强度与距今时间。表 1 中的瓶颈使多样性下降约 40%，频谱偏向中频。Day 031 曾指出瓶颈更明显地减少稀有等位基因，这里从谱系的角度看到了同一结果。

需要强调的是，频谱的这些偏离并非人口史所独有：负选择与选择性清除同样会使稀有变异过多，平衡选择则使中频变异过多。区分两者的常用逻辑是，人口史作用于整个基因组，而选择只作用于特定位点及其连锁区域（Day 074）。

---

## 3 由位点频谱推断人口史

### 3.1 ∂a∂i

既然不同的人口史产生不同的期望频谱，就可以反过来由观测频谱估计人口史参数。Gutenkunst 等（2009）提出的 ∂a∂i 是这类方法的代表。它处理至多三个群体的**联合位点频谱**（joint SFS），即按每个位点在各群体样本中的衍生等位基因计数构成的多维数组。给定一个人口模型（群体大小的变化、群体的分化与合并、迁移），∂a∂i 数值求解 Wright–Fisher 模型的扩散近似，得到群体中等位基因频率的联合分布，再换算为样本的期望频谱。连锁的位点并不独立，而它仍把各位点当作独立来计算**复合似然**（composite likelihood），以最大化复合似然估计参数，并用考虑连锁的自助法估计参数的不确定性。

作者把这一方法用于环境基因组计划的重测序数据：4 个群体（约鲁巴人、欧洲裔、汉族与墨西哥裔）68 人的约 5 Mb 非编码 DNA。他们估计西非群体与欧亚群体约在 14 万年前分化（95% 置信区间为 4 万–27 万年），欧洲与东亚群体约在 2.3 万年前分化（95% 置信区间为 1.7 万–4.3 万年），后者明显晚于考古证据显示的现代人进入欧洲的时间。作者认为，前一个年代比以往的估计更早，部分是因为模型纳入了迁移。区间之宽说明，即使有数十人的数据，频谱对分化时间的约束仍然有限。

### 3.2 频谱能告诉我们多少

基于频谱的推断有根本的局限。Myers、Fefferman 与 Patterson（2008）以"能否听出鼓的形状"作类比，提出这样的问题：若群体频谱完全已知，能否唯一确定过去的群体大小？他们构造了明确的例子，给出否定的回答：不同的群体大小历史可以产生完全相同的频谱。Bhaskar 与 Song（2014）指出，这类反例中的大小函数在生物学上并不现实；若把历史限定为段数有限的分段常数或分段指数函数，只要样本足够大，模型就是可辨识的，他们还给出了所需样本大小的界。可辨识却不等于能够准确估计。Terhorst 与 Song（2015）推导了任何基于频谱的估计量所能达到的精度下界，表明推断的精度存在根本的极限，对经历过瓶颈的群体尤其如此。

因此，较为一致的看法是：频谱适合检验与比较少数几个参数化的人口模型，但结果对模型的设定很敏感，不能指望由它读出任意细节的历史。负选择、背景选择与群体结构都会改变频谱，若不加考虑，就可能被误读为群体大小的变化。

---

## 4 PSMC：从一个基因组读出人口史

### 4.1 原理

一个二倍体个体携带两份基因组拷贝。由于重组，沿着染色体，这两份拷贝的谱系每隔一段就会改变，各段有各自的成对溯祖时间：溯祖时间长的区段，两份拷贝之间积累的突变多，杂合位点密；溯祖时间短的区段，杂合位点稀。一个基因组因而包含大量近似独立的成对溯祖时间，而由第 2.1 节，它们的分布由 $\lambda(t)$ 决定。

Li 与 Durbin（2011）提出的**成对序贯马尔可夫溯祖**（pairwise sequentially Markovian coalescent, PSMC）把这一想法做成了可计算的模型。它以 McVean 与 Cardin（2005）提出的**序贯马尔可夫溯祖**（SMC）为基础：SMC 排除了祖先物质没有重叠的谱系之间的合并，使沿染色体依次生成的局部谱系构成一个马尔可夫过程。于是，可以把各段的溯祖时间（离散为若干时间区间）作为隐马尔可夫模型的隐状态，把杂合与纯合作为观测，在群体大小随时间分段恒定的假定下估计 $\lambda(t)$。

PSMC 的结果以 $2N_0$ 代为时间单位、以 $N_0$ 为大小单位，其中 $N_0$ 由 $\theta_0 = 4N_0\mu$ 确定，因此换算为年份与个体数必须假定突变率 μ 与世代时间 $g$。Li 与 Durbin 采用每代每位点 $2.5 \times 10^{-8}$ 的中性突变率与 25 年的世代时间。后来由测序直接测得的人类突变率约为此前估计的一半，Scally 与 Durbin（2012）讨论了这对人类演化年代的含义：突变率减半，推断的年代就加倍，有效群体大小也随之加倍（练习 5）。

成对溯祖时间很短或很长的区段在基因组中所占比例很小，因此 PSMC 对很近与很远的过去分辨率都很差（练习 6）。Schiffels 与 Durbin（2014）指出，这类方法难以推断 2 万–3 万年以内的历史与群体的分离，并提出利用多条单倍型的 MSMC；主读的 SPG 第 7 章介绍了 MSMC 及其后续版本 MSMC2 的原理与使用。

### 4.2 群体结构的混淆

PSMC 实际估计的是成对溯祖速率的倒数，Mazet 等（2016）称之为**逆瞬时溯祖速率**（inverse instantaneous coalescence rate, IICR）。在随机交配的群体中，IICR 就是群体大小；在有结构的群体中则不然。他们证明，对任何群体结构模型，总能找到一个大小按特定方式变化的随机交配模型，其成对溯祖时间的分布与之完全相同。因此，总大小不变、只有迁移率变化的结构化群体，也会产生看似扩张或瓶颈的曲线。他们认为，一个至少包含三次迁移率变化的结构模型同样可以解释 Li 与 Durbin（2011）的人类 PSMC 曲线。结构化溯祖是 Day 046 的主题。

---

## 5 案例研究：由少数基因组重建人类人口史

**问题** 现代人走出非洲时是否经历过瓶颈？非洲与非洲以外的群体何时开始分化？只有少数几个个体的全基因组时，能否回答这些问题？

**方法** Li 与 Durbin（2011）用 PSMC 分析了 7 个个体的二倍体全基因组：1 名中国男性（YH）、1 名韩国男性（SJK）、3 名欧洲人（J. C. Venter、NA12891 与 NA12878）以及 2 名约鲁巴男性（NA18507 与 NA19239）。他们先用模拟检验方法能否恢复"走出非洲瓶颈继以扩张"的已知历史，再按上述突变率与世代时间标定结果。

**结果** 欧洲人与中国人在 1 万–2 万年前之前的群体大小历史非常相似，两者都在 1 万–6 万年前经历了严重的瓶颈；非洲群体的瓶颈较轻，恢复得也较早。三类群体在 6 万–25 万年前都表现出较高的有效群体大小，作者认为这可能源于群体亚结构。他们还推断，遗传上的现代人之间的分化可能早在 10 万–12 万年前就已开始，但直到 2 万–4 万年前仍可能存在相当程度的基因交流。

**意义** 第一，一个人的基因组就记录了群体的历史：重组把基因组切成大量谱系近似独立的区段，每个区段都提供一个成对溯祖时间。这与 Day 044 的结论一致：关于群体参数的信息主要来自相互独立的位点，而不是更多的样本。第二，PSMC 与 ∂a∂i 使用不同的数据与模型，都把非洲与非洲以外群体分化的开始放在约十万年或更早的量级，但具体年代的不确定性很大，并且整体依赖于突变率与世代时间的标定。第三，曲线的形状不能直接读作群体大小：6 万–25 万年前的高有效大小可以由亚结构产生，作者本人已指出这一点，Mazet 等（2016）则进一步说明迁移率的变化就足以产生类似的曲线。更稳妥的读法是把 PSMC 曲线视为成对溯祖速率随时间的变化；把它解释为群体大小，需要额外假定群体随机交配。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | SPG 第 7 章，Schiffels & Wang（2020）：[MSMC and MSMC2: The Multiple Sequentially Markovian Coalescent](https://link.springer.com/protocol/10.1007/978-1-0716-0199-0_7)（开放获取） | MSMC 是 PSMC 向多条单倍型的推广；本章介绍 MSMC 与 MSMC2 的原理与使用，与第 4 节对照，约 25 分钟 |
| 必读 | Coop，*Population and Quantitative Genetics*：[第 4 章 Genetic Drift and Neutral Diversity](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/04%3A_Genetic_Drift_and_Neutral_Diversity) | 复习溯祖与中性多样性的部分，约 15 分钟 |
| 精读 | Li & Durbin（2011）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3154645) | PSMC 的提出；重点读方法概述与人类群体的结果 |
| 选读 | Gutenkunst et al.（2009）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2760211) | ∂a∂i：多群体联合频谱的扩散近似与复合似然推断 |
| 选读 | Mazet et al.（2016）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4806692) | 群体结构如何在成对溯祖速率上伪装成群体大小的变化 |
| 选读 | Terhorst & Song（2015）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4485089) | 基于频谱的人口史推断的精度极限 |

---

## 思考与练习

1. **（推导）** 恒定群体的期望频谱。(a) 若 $k$ 条谱系的后代数在把 $n$ 分成 $k$ 个正整数之和的全部组成中均匀分布，证明指定的一条谱系恰有 $i$ 个后代的概率为 $\binom{n-i-1}{k-2}\big/\binom{n-1}{k-1}$。(b) 代入 $\mathrm{E}[T_k] = 2/[k(k-1)]$，利用恒等式 $\sum_{m=j}^{M}\binom{m}{j} = \binom{M+1}{j+1}$ 证明 $\mathrm{E}[\xi_i] = \theta/i$。(c) 验证 $\int_0^1 (\theta/x)\binom{n}{i}x^{i}(1-x)^{n-i}\,dx = \theta/i$。(d) 由 $\mathrm{E}[\xi_i] = \theta/i$ 推出 $\mathrm{E}[\hat\theta_\pi] = \theta$。
2. **（计算）** 展开与折叠的频谱。设 $n = 10$，$\theta = 5$。(a) 写出各 $\mathrm{E}[\xi_i]$，并求单例占分离位点的比例。(b) 写出折叠频谱的期望 $\mathrm{E}[\eta_i]$，$i = 1, \ldots, 5$。(c) 若每个位点的祖先状态以概率 $\varepsilon = 0.02$ 被判反，观测到的 $\xi_1$、$\xi_2$、$\xi_8$、$\xi_9$ 的期望各偏离多少？哪些频率类别最敏感？为什么？
3. **（推导与计算）** 群体大小变化下的成对溯祖时间。(a) 由合并风险率 $1/\lambda(t)$ 推导 $\Pr(T > t) = e^{-\Lambda(t)}$，并证明 $\mathrm{E}[T] = \int_0^\infty e^{-\Lambda(t)}\,dt$。(b) 对两时期模型（$t < \tau$ 时 $\lambda = \lambda_1$，此后 $\lambda = 1$），证明 $\mathrm{E}[T] = \lambda_1(1 - e^{-\tau/\lambda_1}) + e^{-\tau/\lambda_1}$。(c) $\lambda_1 = 10$ 时，求 $\tau$ 为 0.1、1、5、20 时的 $\mathrm{E}[T]$；$\lambda_1 = 0.1$、$\tau = 0.1$ 时又如何？据此说明 $\hat\theta_\pi$ 反映的是哪一段时间的群体大小。
4. **（模拟与分析）** 人口史与频谱。(a) 写一段程序，按第 2.1 节的时间变换模拟 $n = 10$ 的溯祖，人口史取表 1 中的四种情景，统计后代数为 $i$ 的枝长之和的期望，得到 $\mathrm{E}[\xi_i]/\theta$。(b) 解释为什么扩张情景几乎只改变单例的期望，并粗略估计单例增加了多少。(c) 三种非平衡情景下，Tajima's D 的期望符号各是什么？
5. **（计算）** PSMC 结果的标定。设某二倍体基因组每个位点的平均杂合度为 0.001，近似取 $\theta_0 = 4N_0\mu = 0.001$。(a) 取 $\mu = 2.5 \times 10^{-8}$、$g = 25$ 年，求 $N_0$ 与以年计的时间单位 $2N_0 g$；PSMC 曲线上 $t = 0.1$、$\lambda = 3$ 的一点对应多少年前、多大的有效群体？(b) 若 $\mu = 1.25 \times 10^{-8}$ 呢？(c) 若只把世代时间改为 30 年呢？(d) 由此说明不同研究给出的 PSMC 年代为什么不能直接比较。
6. **（分析与讨论）** PSMC 的分辨率与解读。(a) 在恒定大小的群体中，设 $2N_0 g = 500$ kyr，基因组中成对溯祖时间短于 5 kyr、10 kyr、20 kyr 的区段各占多大比例？长于 2 Myr 的呢？据此说明 PSMC 在近期与远古两端分辨率差的原因。(b) 一条 PSMC 曲线在某段时间显示有效群体大小升高，至少给出两种解释，并说明可以如何区分。(c) Myers 等（2008）与 Bhaskar 和 Song（2014）关于频谱可辨识性的结论为什么并不矛盾？

<details>
<summary>答案要点</summary>

1. (a) 把 $n$ 分成 $k$ 个正整数之和的组成共有 $\binom{n-1}{k-1}$ 种（在 $n - 1$ 个间隔中选 $k - 1$ 个断点）。固定第一部分为 $i$，其余 $n - i$ 分成 $k - 1$ 部分，有 $\binom{n-i-1}{k-2}$ 种，相除即得。(b) $\frac{\theta}{2}k\,\mathrm{E}[T_k] = \theta/(k-1)$，而 $\binom{n-i-1}{k-2}\big/\bigl[(k-1)\binom{n-1}{k-1}\bigr] = \frac{(i-1)!\,(n-i-1)!}{(n-1)!}\binom{n-k}{i-1}$。对 $k = 2, \ldots, n-i+1$ 求和，由所给恒等式 $\sum_{k}\binom{n-k}{i-1} = \sum_{m=i-1}^{n-2}\binom{m}{i-1} = \binom{n-1}{i}$，得 $\mathrm{E}[\xi_i] = \theta\,\frac{(i-1)!\,(n-i-1)!}{(n-1)!}\binom{n-1}{i} = \theta/i$。$n = 10$ 时用有理数逐项计算，各项恰为 $1/i$。(c) 由 Beta 积分，$\binom{n}{i}\int_0^1 x^{i-1}(1-x)^{n-i}\,dx = \binom{n}{i}\frac{(i-1)!\,(n-i)!}{n!} = 1/i$。(d) $\mathrm{E}[\hat\theta_\pi] = \binom{n}{2}^{-1}\sum_i i(n-i)\theta/i = \binom{n}{2}^{-1}\theta\sum_{i=1}^{n-1}(n-i) = \theta$。
2. (a) $\mathrm{E}[\xi_i] = 5/i$：5、2.5、1.667、1.25、1、0.833、0.714、0.625、0.556，合计 14.14；单例约占 35.4%。(b) $\mathrm{E}[\eta_i]$ 依次为 5.556、3.125、2.381、2.083、1.000，合计仍为 14.14。(c) 观测值的期望为 $(1-\varepsilon)\theta/i + \varepsilon\theta/(n-i)$：$\xi_1$ 为 4.911（−1.8%），$\xi_2$ 为 2.463（−1.5%），$\xi_8$ 为 0.663（+6.0%），$\xi_9$ 为 0.644（+16.0%）。高频衍生类别的期望本来就小，从数量很大的单例类别中误判过来的少量位点就足以显著抬高它们。强调高频衍生等位基因的统计量（如 Day 074 的 Fay & Wu's H）因此对定向错误特别敏感。
3. (a) 未合并概率 $P(t)$ 满足 $P'(t) = -P(t)/\lambda(t)$，$P(0) = 1$，解得 $P(t) = e^{-\Lambda(t)}$；对非负随机变量，$\mathrm{E}[T] = \int_0^\infty \Pr(T > t)\,dt$。(b) $\int_0^\tau e^{-t/\lambda_1}dt = \lambda_1(1 - e^{-\tau/\lambda_1})$；$\tau$ 之后未合并的谱系以速率 1 合并，贡献 $e^{-\tau/\lambda_1}\times 1$。(c) $\lambda_1 = 10$：1.090、1.856、4.541、8.782；$\lambda_1 = 0.1$、$\tau = 0.1$：0.431。$\hat\theta_\pi$ 反映的是过去若干个 $2N$ 代内群体大小的综合（以合并概率加权），扩张后多样性要经过很长时间才能达到新的平衡，近期的收缩则很快压低多样性。
4. (a) 以 $\theta = 1$ 模拟 20 万次，$\mathrm{E}[\xi_1], \ldots, \mathrm{E}[\xi_4]$ 的模拟值（括号内为数值计算值）：恒定 0.999、0.502、0.333、0.249（1、0.5、0.333、0.25）；扩张 1.430、0.511、0.333、0.251（1.431、0.509、0.334、0.250）；衰退 0.203、0.152、0.132、0.119（0.204、0.151、0.130、0.119）；瓶颈 0.441、0.229、0.192、0.170（0.440、0.229、0.191、0.171）。(b) 0–0.1 期间群体为 $10N_A$，每对谱系在此期间合并的概率只有约 1%，几乎所有谱系都以一条长约 0.1 的末端枝进入祖先群体，之后的树与恒定群体相同。额外的末端枝长约为 $10 \times 0.1 = 1$，对应约 $\theta/2$ 个额外的单例；少数谱系在近期已经合并，实际增量为 $0.43\theta$，二例位点也因此略有增加。(c) $n = 10$ 时 $\hat\theta_\pi$ 与 $\hat\theta_W$ 的期望之比：扩张 0.94，衰退 1.11，瓶颈 1.07；Tajima's D 的期望符号依次为负、正、正。
5. (a) $N_0 = 0.001/(4 \times 2.5 \times 10^{-8}) = 10000$，$2N_0 g = 500$ kyr；$t = 0.1$ 对应 50 kyr 前，有效群体大小为 $3N_0 = 30000$。(b) $N_0 = 20000$，时间单位为 1 Myr；同一点对应 100 kyr 前、有效大小 60000，两者都加倍。(c) 时间单位变为 600 kyr，该点对应 60 kyr 前，有效大小不变。(d) 年代按 $g/\mu$ 缩放，大小按 $1/\mu$ 缩放；不同研究采用的 μ 与 $g$ 不同，比较之前需统一标定，而 μ 本身的不确定性会直接传递到所有年代上。
6. (a) 比例为 $1 - e^{-t/500}$：5 kyr 为 1.0%，10 kyr 为 2.0%，20 kyr 为 3.9%；长于 2 Myr 的为 $e^{-4} \approx 1.8\%$。只有极少数区段的溯祖时间落在这两端，提供的信息很少，估计因而很不稳定；Schiffels 与 Durbin（2014）指出这类方法难以推断 2 万–3 万年以内的历史。(b) 一是群体确实变大；二是群体结构，两条谱系处于不同亚群时合并变慢，IICR 随之升高，而这可能只反映了迁移率的变化（Li & Durbin 2011；Mazet et al. 2016）。区分的办法包括比较群体内与群体间的溯祖速率（如 MSMC）、明确比较结构模型与随机交配模型的拟合、结合频谱与连锁不平衡等其他数据，以及利用古 DNA 等独立证据。(c) 两者针对不同的模型类：Myers 等允许任意的群体大小函数，此时即使频谱完全已知也不能确定历史；Bhaskar 与 Song 把历史限定为段数有限的分段函数，此时样本足够大即可辨识。即便可辨识，Terhorst 与 Song（2015）表明估计精度仍有根本的极限。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 位点频谱 | site frequency spectrum (SFS) | 样本中衍生等位基因恰好出现 1、2、…、n−1 次的分离位点数构成的向量；中性恒定群体中第 i 项的期望为 θ/i |
| 衍生等位基因 | derived allele | 由突变产生、区别于祖先状态的等位基因；祖先状态通常借助外类群判定 |
| 折叠频谱 | folded SFS | 祖先状态未知时按次要等位基因频率统计的频谱，把频率为 i 与 n−i 的类别合并 |
| 定向错误 | polarization error | 祖先状态被判反，使频率为 i 的位点被计入 n−i；对高频衍生等位基因的计数影响最大 |
| 时间变换 | time change | 以累积合并强度重新计时，把群体大小变化时的溯祖化为标准 Kingman 溯祖的方法 |
| 星状谱系 | star-like genealogy | 末端枝长、内部枝短的基因树，常见于快速扩张的群体，使单例变异过多 |
| 联合位点频谱 | joint site frequency spectrum (joint SFS) | 多个群体中各位点衍生等位基因计数的联合分布，用于推断群体分化与迁移的历史 |
| 复合似然 | composite likelihood | 把并不独立的数据单元（如连锁位点）当作独立而相乘得到的似然；可用于点估计，但不确定性需另行估计 |
| 可辨识性 | identifiability | 不同的参数值产生不同的数据分布；任意形状的群体大小历史不能由频谱唯一确定 |
| 序贯马尔可夫溯祖 | sequentially Markovian coalescent (SMC) | 排除祖先物质没有重叠的谱系之间的合并，使沿染色体依次生成的局部谱系构成马尔可夫过程的近似 |
| 成对序贯马尔可夫溯祖 | pairwise sequentially Markovian coalescent (PSMC) | 由单个二倍体基因组沿染色体变化的成对溯祖时间，用隐马尔可夫模型推断有效群体大小历史的方法 |
| 逆瞬时溯祖速率 | inverse instantaneous coalescence rate (IICR) | 两条谱系在某一时刻合并速率的倒数；只有在随机交配群体中才等于群体大小 |

---

## 参考文献

- Bhaskar, A., & Song, Y. S. (2014). Descartes' rule of signs and the identifiability of population demographic models from genomic variation data. *The Annals of Statistics, 42*(6), 2469–2493. https://doi.org/10.1214/14-AOS1264 ［[机构库全文](https://escholarship.org/uc/item/4hj9n61k)］
- Fu, Y.-X. (1995). Statistical properties of segregating sites. *Theoretical Population Biology, 48*(2), 172–197. https://doi.org/10.1006/tpbi.1995.1025
- Griffiths, R. C., & Tavaré, S. (1994). Sampling theory for neutral alleles in a varying environment. *Philosophical Transactions of the Royal Society of London. Series B: Biological Sciences, 344*(1310), 403–410. https://doi.org/10.1098/rstb.1994.0079
- Gutenkunst, R. N., Hernandez, R. D., Williamson, S. H., & Bustamante, C. D. (2009). Inferring the joint demographic history of multiple populations from multidimensional SNP frequency data. *PLoS Genetics, 5*(10), e1000695. https://doi.org/10.1371/journal.pgen.1000695 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2760211)］
- Keinan, A., & Clark, A. G. (2012). Recent explosive human population growth has resulted in an excess of rare genetic variants. *Science, 336*(6082), 740–743.（DOI 未核实）
- Li, H., & Durbin, R. (2011). Inference of human population history from individual whole-genome sequences. *Nature, 475*(7357), 493–496. https://doi.org/10.1038/nature10231 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3154645)］
- Mazet, O., Rodríguez, W., Grusea, S., Boitard, S., & Chikhi, L. (2016). On the importance of being structured: Instantaneous coalescence rates and human evolution—lessons for ancestral population size inference? *Heredity, 116*(4), 362–371. https://doi.org/10.1038/hdy.2015.104 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4806692)］
- McVean, G. A. T., & Cardin, N. J. (2005). Approximating the coalescent with recombination. *Philosophical Transactions of the Royal Society B: Biological Sciences, 360*, 1387–1393. https://doi.org/10.1098/rstb.2005.1673
- Myers, S., Fefferman, C., & Patterson, N. (2008). Can one learn history from the allelic spectrum? *Theoretical Population Biology, 73*(3), 342–348. https://doi.org/10.1016/j.tpb.2008.01.001
- Scally, A., & Durbin, R. (2012). Revising the human mutation rate: Implications for understanding human evolution. *Nature Reviews Genetics, 13*, 745–753. https://doi.org/10.1038/nrg3295
- Schiffels, S., & Durbin, R. (2014). Inferring human population size and separation history from multiple genome sequences. *Nature Genetics, 46*(8), 919–925. https://doi.org/10.1038/ng.3015 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4116295)］
- Schiffels, S., & Wang, K. (2020). MSMC and MSMC2: The multiple sequentially Markovian coalescent. In J. Y. Dutheil (Ed.), *Statistical population genomics* (Methods in Molecular Biology, Vol. 2090, pp. 147–166). Humana. https://doi.org/10.1007/978-1-0716-0199-0_7
- Slatkin, M., & Hudson, R. R. (1991). Pairwise comparisons of mitochondrial DNA sequences in stable and exponentially growing populations. *Genetics, 129*(2), 555–562. https://doi.org/10.1093/genetics/129.2.555 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1204643)］
- Terhorst, J., & Song, Y. S. (2015). Fundamental limits on the accuracy of demographic inference based on the sample frequency spectrum. *Proceedings of the National Academy of Sciences of the United States of America, 112*(25), 7677–7682. https://doi.org/10.1073/pnas.1503717112 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4485089)］

**网络资源**（访问日期 2026-12-17）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 4 Genetic drift and neutral diversity. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/04%3A_Genetic_Drift_and_Neutral_Diversity

---

**上一讲** [Day 044 · 溯祖 II：基因树、TMRCA 与 θ 的估计量](day044-gene-trees-tmrca-theta-estimators.md) ｜ **下一讲** [Day 046 · 溯祖 IV：结构化溯祖与不完全谱系分选](day046-structured-coalescent-incomplete-lineage-sorting.md)
