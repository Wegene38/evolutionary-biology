# Day 030 · 杂合度丢失、固定概率与固定时间

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 5 周 遗传漂变与有效群体大小 ｜ **发布日期** 2026-12-02 ｜ **建议用时** 约 105 分钟（讲义 40′ · 主读 35′ · 练习 30′）
> **主读** Coop 讲义第 4 章 *Genetic Drift and Neutral Diversity*；Holsinger 讲义 *Genetic drift*；R 包 learnPopGen
> **关键词** heterozygosity · identity by descent · inbreeding coefficient · fixation probability · martingale · branching process · substitution rate · backward equation · absorption time · conditional fixation time · conditional loss time · sojourn time

## 学习目标

完成本讲后，应能够：

1. 由同源相同概率的递推推导杂合度在 Wright–Fisher 群体中逐代按 $1/2N$ 的比例丢失，并说明它与重复群体之间频率方差的关系；
2. 用鞅论证与谱系论证说明中性等位基因的固定概率等于其当前频率，并由此理解中性替代速率与群体大小无关；
3. 计算新突变在最初若干代中的存活概率，解释为什么绝大多数新突变很快丢失；
4. 写出平均吸收时间、条件固定时间与条件丢失时间的扩散近似公式，解释"约 $4N$ 代"的含义及其变异程度；
5. 评述 Kimura 与 Ohta（1969）的结果对理解中性进化时间尺度的意义。

---

## 1 从单步变化到长期结果

Day 029 把漂变表述为有吸收态的马尔可夫链，并得到三个结论：吸收必然发生；频率的期望保持不变；转移矩阵中小于 1 的最大特征值为 $1 - 1/2N$。本讲把它们变成三个可以定量回答的问题：变异以多快的速度丢失？哪一个等位基因最终固定？固定或丢失需要多长时间？

这三个问题的答案构成了中性进化的基准时钟。本讲仍在理想的 Wright–Fisher 群体中讨论（$N$ 个二倍体个体，$2N$ 个基因拷贝）；对真实群体，需要把 $N$ 换成有效群体大小 $N_e$（Day 031）。加入选择、突变与迁移的情形分别见 Day 032、Day 033 与 Day 036。

---

## 2 杂合度的丢失

### 2.1 同源相同的递推

若两个基因拷贝是同一个祖先拷贝的复制，称它们**同源相同**（identity by descent, IBD；Day 039 将系统讨论）。以第 0 代为参照，记 $F_t$ 为第 $t$ 代中随机抽取的两个不同基因拷贝同源相同的概率，$F_0 = 0$。按 Day 029 的"挑选亲本"表述，这两个拷贝各自从上一代的 $2N$ 个拷贝中挑选亲本：以概率 $1/2N$ 挑中同一个，此时二者必然同源相同；以概率 $1 - 1/2N$ 挑中不同的两个，此时它们同源相同的概率就是上一代的 $F_{t-1}$。于是

$$F_t = \frac{1}{2N} + \left(1 - \frac{1}{2N}\right)F_{t-1}, \qquad 1 - F_t = \left(1 - \frac{1}{2N}\right)^{t}(1 - F_0).$$

不同源相同的两个拷贝可以追溯到第 0 代的两个不同拷贝，它们在状态上不同的概率就是初始的杂合度。记 $H_t$ 为第 $t$ 代的**杂合度**（heterozygosity），即随机抽取的两个拷贝不相同的概率在重复群体上的期望，则

$$H_t = H_0(1 - F_t) = H_0\left(1 - \frac{1}{2N}\right)^{t} \approx H_0\, e^{-t/2N}.$$

杂合度每代按比例丢失 $1/2N$，这一结果来自 Wright（1931）。$F_t$ 与 Day 023 的近交系数是同一类量：即使随机交配，有限群体中的个体终究共享祖先，漂变因而相当于一种近交。Holsinger 讲义也强调了这一类比：二者都导致杂合度丢失（Holsinger, n.d.）。

### 2.2 另一种推导：频率的矩

由 Day 029 的单步矩，记 $q_t = 1 - p_t$，有 $E[p_{t+1} q_{t+1} \mid p_t] = p_t - E[p_{t+1}^{2} \mid p_t] = p_t q_t (1 - 1/2N)$，逐代取期望即得同一结果。换言之，$i(2N - i)$ 是转移矩阵对应于特征值 $\lambda_2 = 1 - 1/2N$ 的特征向量，杂合度的衰减速率正是这个特征值（Day 029）。

由于 $E[p_t] = p_0$，又有 $E[p_t q_t] = p_0 q_0 - \mathrm{Var}(p_t)$，于是

$$\mathrm{Var}(p_t) = p_0 q_0\left[1 - \left(1 - \frac{1}{2N}\right)^{t}\right] = p_0 q_0 F_t.$$

同一个量有两种解读。在每个群体内部，$F_t$ 是杂合度相对于初始值的减少；在重复群体之间，$F_t$ 是频率方差相对于其最大值 $p_0 q_0$ 的比例，也就是重复群体之间的分化程度（Day 023 的 Wahlund 效应；Day 037 的 $F_{ST}$）。群体内部丢失的杂合度，恰好转化为群体之间的差异。Buri（1956）正是利用群体间方差的增长估计了实验群体的有效大小（Day 029；练习 2）。还应注意，$H_t$ 是对重复群体的期望；单个群体的杂合度会随机波动，并在等位基因固定或丢失时降为 0。

### 2.3 数量级与含义

杂合度的半衰期约为 $2N \ln 2 \approx 1.39N$ 代。$N = 50$ 的理想群体每代丢失 1% 的杂合度，50 代后只剩约 60%，200 代后约 13%；$N = 500$ 时，50 代后仍保留约 95%（练习 1）。在没有突变与迁移输入时，小群体的遗传变异会稳定而不可逆地流失，这是保护遗传学关注小种群的理论起点之一（Day 174）。真实群体的有效大小通常小于个体数，变异因而流失得更快：Buri 实验中杂合子频率的下降就比 $N = 16$ 的预期更快（Day 029）。

---

## 3 中性等位基因的固定概率

### 3.1 鞅论证

设等位基因 $A$ 的初始频率为 $p_0$，最终固定的概率为 $u(p_0)$。由于频率是鞅，对任意 $t$ 都有 $E[p_t] = p_0$。当 $t \to \infty$ 时，$p_t$ 以概率 $u$ 等于 1、以概率 $1 - u$ 等于 0，极限的期望为 $u$。频率有界，期望与极限可以交换，于是

$$u(p_0) = p_0.$$

Holsinger 讲义以只有两个个体的单倍体群体为例说明了同一结论：任何等位基因最终固定的概率都等于它当前的频率（Holsinger, n.d.）。

### 3.2 谱系论证

另一种论证从谱系出发。沿着家系向过去追溯，群体中各拷贝的谱系逐渐合并；经过足够长的时间，群体中所有拷贝都是第 0 代某一个拷贝的后裔，这个拷贝属于哪个等位基因，哪个等位基因就固定。在中性条件下，第 0 代的 $2N$ 个拷贝地位对称，每一个成为共同祖先的概率都是 $1/2N$。因此，若 $A$ 在第 0 代有 $i$ 个拷贝，它最终固定的概率为 $i/2N$。这一论证不依赖于具体的繁殖模型，只要求各拷贝可以互换；向过去追溯谱系的思路也是溯祖理论的出发点（Day 043）。

### 3.3 新突变：多数很快丢失

一个新突变以单拷贝出现，$p_0 = 1/2N$，最终固定的概率只有 $1/2N$。丢失通常发生得很快。在大群体中，稀有等位基因的各拷贝近似独立地产生服从泊松分布的后代数，拷贝数的变化可以用**分支过程**（branching process）来近似。记 $q_t$ 为新突变在第 $t$ 代时已经丢失的概率，由泊松分布的概率母函数得

$$q_{t+1} = \exp\left[-(1 - q_t)\right], \qquad q_0 = 0.$$

由此算得，新突变存活过 1、5、10、100 代的概率约为 0.63、0.27、0.16 与 0.019；当 $t$ 较大而远小于 $N$ 时，存活概率近似为 $2/t$（练习 3）。用分支过程研究新突变命运的思路可以追溯到 Fisher（1922），他据此论证了即使有利的突变也常常丢失（Charlesworth 2022；Day 032）。

### 3.4 中性替代速率

固定概率等于初始频率，正是 Day 004 推导"中性替代速率等于突变率"时所用的关键一步：群体每代产生 $2N\mu$ 个新突变，每个以 $1/2N$ 的概率固定，替代速率为 $2N\mu \times 1/2N = \mu$，与群体大小无关（Kimura 1968）。大群体产生更多突变，但每个突变固定的机会按同样比例减小。这一结论只要求固定概率等于初始频率，而不要求知道固定需要多长时间；后一个问题是第 4 节的主题。

---

## 4 固定与丢失需要多长时间

### 4.1 后向方程与平均吸收时间

求时间需要扩散近似的另一个工具：**后向方程**。记 $\bar t(p)$ 为从频率 $p$ 出发直到固定或丢失的平均代数。经过一代，频率变为 $p + \Delta p$，因此 $\bar t(p) = 1 + E[\bar t(p + \Delta p)]$。把右边展开到二阶，并利用 $E[\Delta p] = 0$ 与 $\mathrm{Var}(\Delta p) = p(1 - p)/2N$，得到

$$\frac{p(1 - p)}{4N}\,\frac{d^{2}\bar t}{dp^{2}} = -1, \qquad \bar t(0) = \bar t(1) = 0.$$

积分两次即得平均**吸收时间**（absorption time）：

$$\bar t(p) = -4N\left[p\ln p + (1 - p)\ln(1 - p)\right].$$

从 $p = 0.5$ 出发，平均需要 $4N\ln 2 \approx 2.77N$ 代才失去多态（练习 4）。

### 4.2 条件固定时间与条件丢失时间

平均吸收时间混合了固定与丢失两类结局。Kimura 与 Ohta（1969）用扩散方法求出了以最终固定为条件的平均时间，即**条件固定时间**（conditional fixation time），在中性情形下为

$$\bar t_1(p) = -\frac{4N(1 - p)\ln(1 - p)}{p}.$$

对称地，以最终丢失为条件的平均时间为 $\bar t_0(p) = -4Np\ln p/(1 - p)$，三者满足 $\bar t(p) = p\,\bar t_1(p) + (1 - p)\,\bar t_0(p)$。对一个新突变，$p = 1/2N$ 趋于 0，于是

$$\bar t_1 \approx 4N, \qquad \bar t_0 \approx 2\ln(2N).$$

两者相差悬殊。一个最终固定的中性突变平均需要约 $4N$ 代才完成替代；绝大多数最终丢失的突变只存在约 $2\ln(2N)$ 代，$N = 10^{4}$ 时约 20 代。与精确计算相比，扩散近似对前者相当准确，对后者略有高估：$2N = 200$ 时，单拷贝突变的条件固定时间精确值约为 397 代（近似值 400 代），条件丢失时间约为 10.0 代（近似值 10.6 代）（代码验算）。若个体数 $N$ 与有效大小 $N_e$ 不同，新突变的初始频率由 $N$ 决定，而漂变的时间尺度由 $N_e$ 决定，于是条件固定时间约为 $4N_e$ 代，条件丢失时间约为 $2(N_e/N)\ln(2N)$ 代（Day 031）。

### 4.3 时间的分布与停留时间

条件固定时间不仅均值大，变异也大。Kimura（1970）求出了它的完整分布：以 $4N_e$ 代为单位，均值为 1，标准差为 0.538，偏度为 1.67。也就是说，标准差约为 $2.15N_e$ 代，分布明显右偏，少数替代需要的时间远长于平均值（练习 4）。

另一个有用的视角是**停留时间**（sojourn time）。一个最终固定的中性突变从 1 个拷贝走到 $2N$ 个拷贝，平均在每个中间拷贝数上停留约 2 代，合计约 $2 \times 2N = 4N$ 代（练习 4）。它在低频、中频与高频停留的时间大致相同，这与有利突变截然不同：后者以 S 形轨迹较快地穿过中间频率（Day 025、Day 032）。

---

## 5 案例研究：Kimura 与 Ohta（1969）

**问题** Kimura（1968）提出，分子水平的大多数替代源于中性突变的漂变固定，替代速率因而等于突变率（Day 004）。这一结论说明了替代发生得有多频繁，却没有说明一次替代本身需要多长时间，也没有说明一个中性多态能在群体中存在多久。

**方法** Kimura 与 Ohta（1969）在扩散近似的框架下，求出一个突变从出现到固定所需的平均代数，并且只计入最终固定的情形，即第 4.2 节的条件固定时间。

**结果** 对选择中性的新突变，条件固定时间约为 $4N_e$ 代，其中 $N_e$ 为有效群体大小（Kimura & Ohta 1969）。Kimura（1970）进一步求出了这一时间的分布，其标准差约为均值的 54%。

**意义** 第一，它区分了中性进化中的两个时间尺度：在一个位点上，相邻两次替代平均间隔 $1/\mu$ 代，而一次替代的过程本身约需 $4N_e$ 代。$4N_e\mu \ll 1$ 时，前者远长于后者，位点在大部分时间里没有多态；$4N_e\mu$ 较大时，多个替代过程同时进行，群体中可以同时存在多个中性等位基因。$4N_e\mu$ 正是 Day 033 将讨论的多样性参数 $\theta$。第二，它给出了中性多态存续的时间尺度。若 $N_e = 10^{4}$、世代时间为 25 年，$4N_e$ 代约为 100 万年。两个物种分化的时间若远长于此，祖先的中性多态大多已在各自谱系中固定或丢失；若两次分化相隔很近，祖先多态就可能在后代物种中随机地固定，使基因树与物种树不一致（Day 046）。反过来，若一个多态在分化远超 $4N_e$ 代的物种之间仍然共享，就提示存在平衡选择（Day 027；练习 5）。第三，这一结果假定群体大小恒定、位点中性；群体大小的变化与连锁位点上的选择都会改变实际的固定时间（Day 031、Day 052–053）。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 4 章 Genetic Drift and Neutral Diversity](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/04%3A_Genetic_Drift_and_Neutral_Diversity) | "漂变导致杂合度丢失"一节，约 20 分钟 |
| 必读 | Holsinger，[*Genetic drift*](https://darwin.eeb.uconn.edu/eeb348-notes/drift.html)（UConn EEB 348 讲义） | 两个体单倍体群体的例子；漂变与近交的类比；固定概率等于当前频率，约 15 分钟 |
| 工具 | Revell，[learnPopGen](https://cran.r-project.org/web/packages/learnPopGen/index.html)（R 包） | 用 `genetic.drift(p0 = 0.5, Ne = 20, nrep = 10, time = 100, show = "heterozygosity")` 比较模拟的平均杂合度与期望杂合度 |
| 精读 | Kimura & Ohta（1969）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1212239/) | 条件固定时间的推导与约 $4N_e$ 代的结论 |
| 选读 | Revell（2019）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6662327/) | learnPopGen 的设计与教学用途 |

---

## 思考与练习

1. **（计算）** (a) 一个 $N = 50$ 的理想群体，50 代与 200 代后各保留初始杂合度的多少？$N = 500$ 呢？(b) 分别用精确式与近似式 $2N\ln 2$ 计算两种群体杂合度的半衰期。(c) 一个只有 25 个个体的隔离群体（视为理想群体），约多少代就会丢失 10% 的杂合度？
2. **（推导）** (a) 证明 $\mathrm{Var}(p_t) = p_0 q_0 F_t$。(b) 按 Buri 实验的设定（$2N = 32$，$p_0 = 0.5$），计算第 19 代群体间频率的方差与标准差；若 $2N_e = 18$ 呢？(c) 说明如何由观察到的群体间方差反推有效大小。
3. **（计算）** (a) $N = 1000$ 的群体中出现一个中性新突变，它最终固定与丢失的概率各是多少？(b) 用分支过程的递推式计算它存活过 1、2、5、10、20、50、100 代的概率，并与 $2/t$ 比较。(c) 若每个位点每代的突变率为 $\mu = 10^{-8}$，该群体每代在一个位点上产生多少个新突变？中性替代速率是多少？若群体大小增加到 10 倍呢？
4. **（推导与计算）** (a) 由后向方程推导 $\bar t(p)$，并验证 $\bar t(p) = p\,\bar t_1(p) + (1 - p)\,\bar t_0(p)$。(b) 对 $N = 10^{4}$，计算 $\bar t(0.5)$ 以及新突变的 $\bar t_1$ 与 $\bar t_0$。(c) 按 Kimura（1970）的结果，$N_e = 10^{4}$ 时条件固定时间的标准差约为多少代？(d) 用 $2N = 200$ 的精确转移矩阵检验单拷贝突变的条件固定时间、它的标准差，以及在每个中间拷贝数上的平均停留时间。
5. **（概念）** 两个物种在约 $10N_e$ 代之前分化。(a) 祖先群体中一个频率为 0.5 的中性多态，在两个物种中都仍保持多态的可能性有多大？用 Day 029 与本讲的结果估算。(b) 若发现某一多态在这两个物种中都存在，而且相连锁的序列在基因树上按等位基因而非按物种聚类，可能的解释有哪些？如何区分？

<details>
<summary>答案要点</summary>

1. (a) $N = 50$：$(1 - 1/100)^{50} \approx 0.605$，$(1 - 1/100)^{200} \approx 0.134$；$N = 500$：约 0.951 与 0.819。(b) $N = 50$：精确值 $\ln 0.5/\ln(1 - 1/100) \approx 68.97$ 代，近似值 69.31 代；$N = 500$：692.8 代与 693.1 代。(c) $\ln 0.9/\ln(1 - 1/50) \approx 5.2$ 代（代码验算）。
2. (a) $E[p_t q_t] = p_0 - E[p_t^{2}] = p_0 - \mathrm{Var}(p_t) - p_0^{2} = p_0 q_0 - \mathrm{Var}(p_t)$；又 $E[p_t q_t] = p_0 q_0(1 - F_t)$，两式相减即得。(b) $2N = 32$：$F_{19} \approx 0.453$，方差约 0.113，标准差约 0.337；$2N_e = 18$：$F_{19} \approx 0.662$，方差约 0.166，标准差约 0.407（与转移矩阵的精确计算一致）。(c) 由 $\hat F_t = \hat V_t/(p_0 q_0)$ 与 $1 - \hat F_t = (1 - 1/2N_e)^{t}$ 解得 $N_e = 1/\{2[1 - (1 - \hat F_t)^{1/t}]\}$；例如 $\hat F_{19} = 0.662$ 给出 $N_e \approx 9.0$。实际估计时宜综合多个世代，并扣除取样误差。
3. (a) 固定概率 $1/2000 = 0.0005$，丢失概率 0.9995。(b) 依次约为 0.632、0.469、0.268、0.158、0.088、0.038、0.019，而 $2/t$ 为 2、1、0.4、0.2、0.1、0.04、0.02：近似式只在 $t$ 较大时适用。$2N = 1000$ 的精确 Wright–Fisher 计算给出几乎相同的数值（代码验算）。(c) 每代 $2N\mu = 2 \times 10^{-5}$ 个新突变；替代速率为 $2N\mu \times 1/2N = \mu = 10^{-8}$ 每代。群体增至 10 倍时新突变增至 $2 \times 10^{-4}$ 个，但每个的固定概率降至 $1/20{,}000$，替代速率不变。
4. (a) 由 $\frac{d^{2}}{dp^{2}}\left[p\ln p + (1 - p)\ln(1 - p)\right] = \frac{1}{p(1 - p)}$ 可知 $\bar t(p)$ 满足方程且两端为 0；$p\,\bar t_1 + (1 - p)\,\bar t_0 = -4N\left[(1 - p)\ln(1 - p) + p\ln p\right] = \bar t(p)$。(b) $\bar t(0.5) = 4N\ln 2 \approx 27{,}726$ 代；$\bar t_1(1/2N) \approx 39{,}999$ 代，即约 $4N$；$\bar t_0(1/2N) \approx 19.8$ 代，即约 $2\ln(20{,}000)$。(c) $0.538 \times 4 \times 10^{4} \approx 21{,}500$ 代。(d) 精确计算：条件固定时间约 396.5 代（近似值 400 代），标准差约 214.7 代，与均值之比约 0.54，与 Kimura（1970）的 0.538 接近；各中间拷贝数上的平均停留时间约为 2.0 代（中位数 2.00，在 1.84 与 2.02 之间，起始状态为 2.24）。另外，从 $p = 0.5$ 出发的平均吸收时间精确值为 275.0 代，扩散近似为 277.3 代（代码验算）。
5. (a) 由 Day 029，长期仍处于多态的概率约为 $6p_0 q_0 e^{-t/2N_e}$，$t = 10N_e$ 时约为 $1.5e^{-5} \approx 0.010$；两个物种独立地都保持多态的概率约为 $10^{-4}$（$2N_e = 200$ 的精确计算给出单个物种约 0.0099）。平均吸收时间约 $2.77N_e$ 代，远短于 $10N_e$ 代。(b) 主要解释有三类：长期平衡选择维持的跨物种多态（Day 027），预测两类等位基因之间的序列分歧早于物种分化，且多样性升高的区域很窄；分化后的基因渗入，预测等位基因类别之间的分歧较浅、与物种分化之后的时间相符，并常在基因组中连成较长的片段；同一位点的反复突变只能解释单个位点的共享，不会使连锁的序列按等位基因聚类。比较等位基因之间的分歧时间、共享区域的长度与基因组分布，可以区分这些解释。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 杂合度 | heterozygosity | 群体中随机抽取的两个基因拷贝在某一位点上不相同的概率；两等位基因时为 2pq |
| 固定概率 | fixation probability | 某一等位基因最终在群体中固定的概率；中性时等于它当前的频率 |
| 分支过程 | branching process | 每个个体独立地产生随机数目后代的随机过程，用于近似稀有等位基因的早期命运 |
| 吸收时间 | absorption time | 从给定频率出发，直到等位基因固定或丢失所经历的代数 |
| 条件固定时间 | conditional fixation time | 只计入最终固定的情形时，等位基因从当前频率到固定所需的平均代数；中性新突变约为 4Ne 代 |
| 条件丢失时间 | conditional loss time | 只计入最终丢失的情形时，等位基因到丢失所需的平均代数；中性新突变的这一时间只随群体大小的对数增长 |
| 停留时间 | sojourn time | 等位基因在某一频率或拷贝数上平均停留的代数 |

---

## 参考文献

- Buri, P. (1956). Gene frequency in small populations of mutant *Drosophila*. *Evolution, 10*(4), 367–402.（DOI 未核实）
- Charlesworth, B. (2022). Fisher's historic 1922 paper *On the dominance ratio*. *Genetics, 220*(3), iyac006. https://doi.org/10.1093/genetics/iyac006 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8893247)］
- Fisher, R. A. (1922). On the dominance ratio. *Proceedings of the Royal Society of Edinburgh, 42*, 321–341. https://doi.org/10.1017/S0370164600023993
- Kimura, M. (1968). Evolutionary rate at the molecular level. *Nature, 217*(5129), 624–626. https://doi.org/10.1038/217624a0
- Kimura, M. (1970). The length of time required for a selectively neutral mutant to reach fixation through random frequency drift in a finite population. *Genetical Research, 15*(1), 131–133. https://doi.org/10.1017/S0016672300001439
- Kimura, M., & Ohta, T. (1969). The average number of generations until fixation of a mutant gene in a finite population. *Genetics, 61*(3), 763–771. https://doi.org/10.1093/genetics/61.3.763 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1212239/)］
- Revell, L. J. (2019). learnPopGen: An R package for population genetic simulation and numerical analysis. *Ecology and Evolution, 9*(14), 7896–7902. https://doi.org/10.1002/ece3.5412 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6662327/)］
- Wright, S. (1931). Evolution in Mendelian populations. *Genetics, 16*(2), 97–159. https://doi.org/10.1093/genetics/16.2.97 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1201091/)］

**网络资源**（访问日期 2026-12-02）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 4 Genetic drift and neutral diversity. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/04%3A_Genetic_Drift_and_Neutral_Diversity
- Holsinger, K. E. (n.d.). *Genetic drift* [Lecture notes, EEB 348]. University of Connecticut. https://darwin.eeb.uconn.edu/eeb348-notes/drift.html
- Revell, L. J. (n.d.). *learnPopGen: Population genetic simulations & numerical analysis* [R package]. CRAN. https://cran.r-project.org/web/packages/learnPopGen/index.html

---

**上一讲** [Day 029 · 遗传漂变：Wright–Fisher 与 Moran 模型](day029-genetic-drift-wright-fisher-moran.md) ｜ **下一讲** [Day 031 · 有效群体大小 Nₑ](day031-effective-population-size.md)
