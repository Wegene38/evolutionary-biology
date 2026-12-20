# Day 047 · 带重组的溯祖：ARG 与树序列

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 7 周 溯祖理论 ｜ **发布日期** 2026-12-19 ｜ **建议用时** 约 120 分钟（讲义 45′ · 主读 40′ · 练习 35′）
> **主读** msp 教程《Getting started with tskit》；SPG 第 10 章 Hubisz & Siepel（2020）*Inference of Ancestral Recombination Graphs Using ARGweaver*
> **关键词** coalescent with recombination · population-scaled recombination rate · ancestral material · local tree · two-locus correlation · ancestral recombination graph (ARG) · subtree prune and regraft (SPR) · SMC′ · four-gamete test · minimum number of recombination events (R_M) · tree sequence · edge table · simplification · branch statistic · site statistic · Li–Stephens copying model · ARGweaver · Relate · tsinfer · tsdate

## 学习目标

完成本讲后，应能够：

1. 写出带重组的溯祖中谱系合并与重组的速率，说明每个位置的局部树为什么仍服从 Kingman 溯祖，并计算两个位点溯祖时间的相关系数及其随距离的衰减；
2. 定义祖先重组图，区分 ARG 中的重组事件、落在局部树上的事件、改变局部树的事件与能由数据检出的事件，并用四配子检验求重组事件数的下界；
3. 说明树序列如何用节点表与边表表示一串局部树，解释其存储与计算效率的来源，以及枝统计量与位点统计量的对偶关系；
4. 概述 ARGweaver、Relate 与 tsinfer 等全基因组谱系推断方法的思路、规模与局限。

---

## 1 带重组的溯祖

### 1.1 模型

Day 043–046 讨论的都是不发生重组的一段序列，样本只有一棵基因树。这一假定只对很短的区段近似成立。Hudson（1983）在无限位点模型中引入基因内重组，推导了样本中分离位点数的方差；其中描述样本历史的过程称为**带重组的溯祖**（coalescent with recombination）。

设所考虑的区段每代每次传递中发生重组的概率为 $r$，以 $2N$ 代为时间单位，并记**群体重组率**（population-scaled recombination rate）$\rho = 4Nr$。向过去追溯时，过程中有两类事件：

- 任意两条谱系以速率 1 合并（Day 043）；
- 每条谱系以速率 $\rho/2$ 重组：断点一侧的序列来自一个亲本拷贝，另一侧来自另一个亲本拷贝，谱系因此分为两条，各携带断点一侧的序列。

$\rho/2$ 与每条谱系上的突变速率 $\theta/2$（Day 043）相对应。需要追踪的只是谱系所携带的、在样本中留有后代的那部分序列，称为**祖先物质**（ancestral material）。若重组断点的某一侧没有祖先物质，这次重组就不影响样本的历史；某一位置一旦找到全部样本的最近共同祖先，也不必再追踪。

这一过程有一个基本性质：在基因组的任一位置 $x$，携带 $x$ 处祖先物质的谱系两两以速率 1 合并；重组只改变这些物质由哪条谱系携带，并不改变它们的合并速率。因此，每个位置上样本的谱系，即**局部树**（local tree，又称边际树），都是一棵 Kingman 溯祖树，Day 044 关于 TMRCA、总枝长与 θ 估计量的结果在每个位置上都成立。重组改变的是不同位置的局部树之间的关系。

### 1.2 两个位点

最简单的情形是两条序列上的两个位点 A 与 B，二者之间的群体重组率为 $R = 4Nr$，$r$ 为两位点之间每代的重组概率。若两个位点都合并之前没有发生重组，二者的溯祖时间相同；重组把两个位点分到不同的谱系上，此后它们各自合并，而只携带 A 与只携带 B 的两条谱系也可能合并，使两个位点重新回到同一条染色体上。对这一过程做首步分析（练习 1），可得两个位点成对溯祖时间的相关系数

$$\mathrm{Corr}(T_A, T_B) = \frac{R + 18}{R^{2} + 13R + 18}$$

（Griffiths 1981；Hudson 1983）。每个位点的 $T$ 都服从均值与方差为 1 的指数分布，因此这一相关系数也等于协方差。

**表 1** 两个位点成对溯祖时间的相关系数（距离按 $N = 10^4$、每代每碱基对重组率 $10^{-8}$ 换算，即每碱基对 $R = 4 \times 10^{-4}$）

| $R$ | 0 | 1 | 5 | 10 | 100 |
|---|---|---|---|---|---|
| 相关系数 | 1 | 0.594 | 0.213 | 0.113 | 0.010 |
| 对应距离 | 0 | 2.5 kb | 12.5 kb | 25 kb | 250 kb |

由此可得两点。第一，相关系数随距离衰减得很慢，$R$ 较大时近似为 $1/R$，而不是指数衰减；在上述参数下，相距约 3.6 kb 时相关系数仍为 0.5，约 28 kb 时为 0.1。第二，这一衰减决定了一段序列能提供多少条近似独立的谱系。对群体重组率为 $R$ 的区段，两条序列沿区段平均的溯祖时间 $\bar T$ 的方差为 $(2/R^{2})\int_0^R (R - x)\,c(x)\,dx$，其中 $c(x)$ 为上式给出的相关系数。$R = 10$、100、1000 时，这一方差依次约为 0.39、0.087 与 0.014，下降得比 $1/R$ 慢（练习 1）；$R = 1000$ 的区段只提供相当于约 74 个独立位点的信息。Day 044 指出，加长不重组的序列不能降低谱系方差；这里看到，重组使一条长序列包含多棵部分独立的谱系，但其效率受相关系数缓慢衰减的限制。Hudson（1983）推导的分离位点数方差中，谱系方差部分正是由这种相关决定的。

### 1.3 局部树沿基因组的变化

沿基因组从一个位置移到相邻位置，局部树只在重组断点处改变。设某次重组发生在局部树的一条枝上、时间为 $t$：断点一侧的位置沿原来的枝向上；另一侧的位置沿新分出的谱系向上，在更早的某个时刻与其他谱系合并。从断点两侧的局部树看，这相当于把旧树上时间 $t$ 以下的子树剪下，再接到树上的另一处，称为**剪枝–再嫁接**（subtree prune and regraft, SPR）。每个断点只对应一次重组时，相邻两棵局部树只相差一次 SPR（Lewanski et al. 2024）。

落在局部树上的重组事件数有一个简单的期望。记 $L_x$ 为位置 $x$ 处局部树的总枝长，$\rho$ 为单位长度的群体重组率。断点落在 $(x, x + dx)$ 中、且发生在这棵树的枝上的重组事件，期望数为 $(\rho\,dx/2)\,\mathrm{E}[L_x]$；由 Day 044，$\mathrm{E}[L_x] = 2a_n$，其中 $a_n = \sum_{i=1}^{n-1} 1/i$。于是，在群体重组率共为 $R$ 的区段上，落在局部树上的重组事件数 $B$ 满足

$$\mathrm{E}[B] = R\,a_n ,$$

推理与 Day 044 中 $\mathrm{E}[S] = \theta a_n$ 完全相同。仍取 $N = 10^4$、每代每碱基对重组率 $10^{-8}$，每 Mb 的 $R = 400$：两条序列平均每 2.5 kb 有一次这样的事件，1 万条序列平均每 255 bp 一次。

这些事件并不都改变局部树。剪下的子树可能接回自身原来的枝上，两侧的树完全相同；也可能只改变枝长而不改变拓扑。模拟表明，在上述参数下，1 Mb 中两条序列平均只有约 267 棵不同的局部树，改变局部树的事件约为 $R\,a_n$ 的 2/3；1 万条序列约有 3600 棵，约为 $R\,a_n$ 的 93%（练习 2）。

精确模型下，沿基因组排列的局部树并不构成马尔可夫链。Wiuf 与 Hein（1999）把带重组的溯祖改写为沿序列推进的过程，每遇到一个重组断点就更新已构建的历史。在这一过程中，新分出的谱系可以与不在当前局部树上、却携带其他位置祖先物质的谱系合并，下一棵树因而不只取决于当前这一棵。Day 045 介绍的 SMC（McVean & Cardin 2005）只允许新谱系与当前局部树合并，并且不允许它接回自身原来的枝；Marjoram 与 Wall（2006）的 **SMC′** 允许后一种情形，更接近精确模型，同时仍保持马尔可夫性。PSMC 与 Day 046 的 CoalHMM 都依赖这类近似，把沿基因组变化的局部谱系作为隐马尔可夫模型的隐状态。

---

## 2 祖先重组图

### 2.1 定义

把样本历史中的全部合并与重组事件画成一张图：节点代表祖先染色体，合并节点有两个子代、一个亲代，重组节点有一个子代、两个亲代，两个亲代分别传下断点两侧的序列。这就是**祖先重组图**（ancestral recombination graph, ARG）。每棵局部树都嵌在 ARG 中：从样本向上追溯，每遇到重组节点就按所在位置选择左亲本或右亲本，得到的就是该位置的谱系。这种图在 Hudson（1983）中已经出现，Griffiths 与 Marjoram（1996，1997）将其形式化，并用于由序列数据推断重组率与突变率、突变年龄以及沿序列变化的 TMRCA 等，但所用的马尔可夫链模拟计算量很大。

ARG 有两种经典表述，差别在于是否区分祖先物质。Griffiths 与 Marjoram（1997）把带重组的溯祖嵌入一个生灭过程：$k$ 条谱系以总速率 $\binom{k}{2}$ 合并、以总速率 $k\rho/2$ 重组，不论谱系是否携带祖先物质，直到只剩一条谱系为止。这一表述数学上简洁，但事件数随 $\rho$ 急剧增长：两条序列时，期望的重组事件数为 $e^{\rho} - 1$，$\rho = 10$ 时约 2.2 万次，$\rho = 20$ 时约 4.9 亿次（练习 5）。Hudson（1983）的过程只追踪祖先物质，事件数要少得多：同样是两条序列，$\rho = 10$ 与 20 时，模拟得到的重组事件数平均约为 12 与 31 次，其中落在局部树上的期望分别为 10 与 20 次。msprime 模拟的就是后一种过程（Kelleher et al. 2016）。

Wong 等（2024）提出以具体的基因组为节点、以遗传区间为边来定义 ARG。这一定义涵盖经典的 ARG 与各种推断方法的输出，也是 tskit 的基础。在这种定义下，第 3 节的树序列本身就是 ARG 的一种表示，只是可能省略了重组节点等部分节点的信息。

### 2.2 能看到多少次重组

ARG 中的重组事件只有一小部分在数据中留下痕迹。表 2 用模拟比较了几个层次的事件数。

**表 2** 重组事件的几个层次（$n = 20$，整个区段 $R = 50$、$\theta = 50$；msprime 模拟 1000 次的平均值）

| 层次 | 含义 | 平均次数 |
|---|---|---|
| ARG 中的重组事件 | Hudson 过程中影响祖先物质分配的全部重组 | 300 |
| 落在局部树上的事件 | 断点位于该谱系所携带的祖先物质之内 | 177（理论值 $R a_n = 177.4$） |
| 改变局部树的事件 | 相邻局部树的拓扑或枝长不同 | 146 |
| 改变拓扑的事件 | 相邻局部树的拓扑不同 | 91 |
| 可由数据推知的下界 | Hudson 与 Kaplan 的 $R_M$ | 15.4 |

第一行多出第二行的部分，是断点落在谱系所携带的两段祖先物质之间的重组：它们不落在任何局部树上，但改变了此后这些物质由哪些谱系携带。

最后一行来自**四配子检验**（four-gamete test）。在无限位点模型下，若两个位点之间没有重组，二者共有一棵局部树，每个位点的衍生等位基因恰好标记一个分支的全部后代；两个分支或者互相嵌套，或者互不相交，因此 00、01、10、11 四种单倍型最多出现三种（练习 3）。四种同时出现，说明两位点之间至少发生过一次重组（假定没有重复突变）。Hudson 与 Kaplan（1985）把所有不相容的位点对看作区间，取其中互不重叠的区间的最大数目，记为 $R_M$，作为样本历史中重组事件数的下界，并发现 $R_M$ 往往远小于实际的重组事件数。表 2 中，$R_M$ 不到落在局部树上的事件数的 1/10。原因有三：许多事件不改变局部树，或只改变枝长；改变拓扑的事件，只有当突变恰好落在相关的枝上时才会产生新的单倍型组合；同一对位点之间的多次重组也只能计为一次。

因此，ARG 的许多细节无法由数据唯一确定，同一组序列与大量不同的 ARG 相容。由数据得到的 ARG 是一种统计推断，而不是观测（第 4 节）。

---

## 3 树序列

### 3.1 数据结构

相邻的局部树大部分相同。Kelleher、Etheridge 与 McVean（2016）据此把 Hudson 算法产生的一串相关的局部树编码为一组表格，即**树序列**（tree sequence，tskit 中称 succinct tree sequence），并以此实现了 msprime：

- **节点表**：每行是一个基因组（样本或祖先），记录其时间以及是否为样本；
- **边表**（edge table）：每行 `(left, right, parent, child)` 表示在区间 `[left, right)` 内，`parent` 是 `child` 的亲代；
- **位点表与突变表**：记录每个变异位点的位置与祖先状态，以及突变发生在哪个节点之上的枝上。

位置 $x$ 处的局部树，由区间覆盖 $x$ 的全部边构成；样本在某位点上的基因型，由该位点的突变位于局部树的哪个节点之上决定。在许多相邻局部树中保持不变的边只存储一次，相邻两棵树之间只需记录少数几条边的增删。用 msprime 模拟上述人类参数下 1 Mb 的 1 万条序列，得到约 3600 棵局部树，每个断点平均只新增约 3.8 条边，整个树序列约有 3.4 万条边；若把每棵树单独存储，则需要约 7300 万条边，是前者的约 2000 倍（练习 2）。Kelleher 等（2016）报告，借助这种表示，对数十万个样本精确模拟染色体规模的区段是可行的，速度明显快于当时的近似方法；按顺序访问局部树也比已有方法快几个数量级。

主读的《Getting started with tskit》用 msprime 生成一条 10 Mb 染色体上 20 个二倍体个体的树序列，演示如何遍历局部树、读取位点与基因型、计算统计量，并介绍**简化**（simplification）：从指定的样本出发向过去追溯，只保留与它们的祖先有关的节点与边。由完整 ARG 简化得到的树序列保留了全部局部树，但通常不再保留重组节点这类不发生合并的节点。

### 3.2 枝统计量与位点统计量

许多群体遗传统计量可以直接在树序列上计算。Ralph、Thornton 与 Kelleher（2020）指出，这类统计量都有两种对偶的形式：**位点统计量**由序列中的变异计算，**枝统计量**由局部树的枝长计算；在无限位点模型下，位点统计量的期望等于突变率乘以相应的枝统计量。以 $\hat\theta_\pi$ 为例：位点形式是样本对之间平均的核苷酸差异数，枝形式是样本对之间平均的连接枝长，即平均成对溯祖时间的 2 倍，乘以突变率即得前者的期望，这正是 Day 044 中 $\mathrm{E}[\hat\theta_\pi] = \theta$ 的另一种写法。计算时只需在边发生增删的位置更新结果，而不必逐个位点地处理基因型矩阵；作者报告，这比优化过的基于矩阵的方法快几个数量级。枝统计量去掉了突变带来的随机性，直接反映谱系；但用于推断得到的树序列时，它也继承了推断的误差。

---

## 4 全基因组谱系推断

我们观测到的是单倍型或基因型，而不是 ARG。由第 2.2 节，大量重组事件不留痕迹，可能的 ARG 数目又极其庞大，因此 ARG 推断仍是困难的统计与计算问题（Lewanski et al. 2024）。现有方法在模型的完整性与可处理的样本量之间作不同的取舍，表 3 列出三种有代表性的方法。

**表 3** 三种全基因组谱系推断方法

| 方法 | 基本思路 | 输出 | 原文的应用规模 |
|---|---|---|---|
| ARGweaver（Rasmussen et al. 2014） | 在 SMC 与时间离散化的假定下，于其余染色体的 ARG 给定时为一条染色体抽取谱系（称为"穿线"，threading），反复穿线构成马尔可夫链蒙特卡罗抽样 | ARG 的后验样本，含拓扑与时间 | 54 个人类全基因组；适用于至多约 100 条序列（Hubisz & Siepel 2020） |
| Relate（Speidel et al. 2019） | 在每个位点用考虑祖先与衍生状态的改进 Li–Stephens 隐马尔可夫模型计算位置特异的距离矩阵，据此构建局部树的拓扑，再估计溯祖时间 | 沿基因组的局部树及其枝长 | 千人基因组计划的 4956 条单倍型 |
| tsinfer（Kelleher et al. 2019） | 以衍生等位基因的频率作为其年龄的近似，构建假定的祖先单倍型；祖先按由老到新的顺序与更老的祖先匹配，最后把样本匹配到祖先上 | 树序列；只推断拓扑，时间需另行估计 | 千人基因组计划、SGDP 与 UK Biobank |

表中的 Li–Stephens 模型（Li & Stephens 2003）把一条单倍型看作其他单倍型片段的不完全拼接：沿序列复制的对象偶尔切换，对应重组；复制时偶有不符，对应突变。它最初用于连锁不平衡的建模与重组率估计，Relate 与 tsinfer 都以它为核心组件。tsinfer 要求输入已分相的单倍型，并须用其他方法确定每个用于推断的位点的祖先状态；它输出的树序列不含以代计的时间（tsinfer 文档）。Wohns 等（2022）用 tsdate 为节点估计年代，并在合并现代与古代人类基因组的谱系中，用古代样本的已知年代约束节点的时间。

较为一致的看法是：推断的 ARG 是一种估计，第 2.2 节中那些不留痕迹的重组事件，任何方法都无法恢复。ARGweaver 从后验分布中抽样，能够反映推断的不确定性，但只适用于较少的序列；Relate 与 tsinfer 可以处理数千乃至数十万条序列，代价是采用更多的近似，并主要给出单一的估计。如何在大样本中刻画并传递 ARG 推断的不确定性，仍是方法研究中尚无定论的问题。

---

## 5 案例研究：由数十万个基因组推断树序列

**问题** 已有最准确的 ARG 推断方法只能处理不超过约一百个样本，而人类遗传学的数据集已包含数十万个基因组。能否在这一规模上推断全基因组谱系，同时保持与当时最好方法相当的准确性？

**方法** Kelleher 等（2019）提出 tsinfer（第 4 节）。他们先用 msprime 模拟的数据评估推断的准确性与计算规模，并在 10 到 $10^{7}$ 条单倍型的模拟数据上，比较树序列文件（含用 tszip 压缩的版本）与 VCF、PBWT 等格式的大小；然后把方法用于千人基因组计划、Simons 基因组多样性计划（SGDP）与 UK Biobank 的人类数据。

**结果** tsinfer 的准确性与当时最好的方法相当，可处理的序列数却多出四个数量级。推断的树序列同时是数据的一种紧凑编码：除缺失数据的填补外，它能无损地重现输入的基因型（tsinfer 文档）；在模拟比较中，压缩后的树序列与 PBWT 相当，在最大规模时更小。作者还用推断的树序列刻画了三套数据中的群体结构，其中包括对 UK Biobank 树序列的专门分析。

**意义** 第一，树序列把"数据"与"谱系"统一起来：变异数据可以看作谱系加上突变的一种编码，统计量也可以直接在谱系上计算（第 3.2 节）。第二，规模来自近似：以频率代替年龄、只推断拓扑、要求分相数据与已知的祖先状态，节点的时间要由 tsdate 一类方法另行估计（Wohns et al. 2022）。第三，与第 2.2 节的结论一致，推断出的断点与局部树并不与真实的重组事件一一对应；把推断的树序列用于下游分析（如沿基因组的 TMRCA、等位基因年龄或选择扫描）时，需要用模拟评估推断误差对结论的影响。Day 048 将用 msprime 生成谱系已知的数据，这正是评估这类方法的基本手段。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | tskit 官方教程：[Getting started with tskit](https://tskit-dev.github.io/tutorials/getting_started.html) | 遍历局部树、读取位点与基因型、计算统计量与简化；可与练习 4 对照，约 20 分钟 |
| 必读 | SPG 第 10 章，Hubisz & Siepel（2020）：[Inference of Ancestral Recombination Graphs Using ARGweaver](https://link.springer.com/protocol/10.1007/978-1-0716-0199-0_10)（开放获取） | ARG 推断的数据准备、运行与结果解读，重点读对 ARG 与后验样本的说明，约 20 分钟 |
| 精读 | Kelleher et al.（2019）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6726478) | tsinfer；重点读方法概述与对人类数据的应用 |
| 选读 | tskit 官方教程：[What is a tree sequence?](https://tskit-dev.github.io/tutorials/what_is.html) | 以 10 个单倍体基因组为例介绍局部树与边，适合作为入门 |
| 选读 | Lewanski et al.（2024）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10796009) | 面向实证研究者的 ARG 综述 |
| 选读 | Hudson & Kaplan（1985）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1202594) | 样本历史中的重组事件数及其可推知的下界 |

---

## 思考与练习

1. **（推导与计算）** 两个位点的溯祖时间。两条序列、两个位点 A 与 B，二者之间的群体重组率为 $R$。在两个位点都尚未合并时，状态有三种：状态 0，两条谱系都携带 A 与 B；状态 1，三条谱系，分别携带 AB、只携带 A、只携带 B；状态 2，四条谱系，各携带一个位点。(a) 写出各状态之间的转移速率以及使 A 或 B 合并的事件的速率，并说明为什么从任一状态出发，每个位点剩余溯祖时间的期望都是 1。(b) 记 $m_i = \mathrm{E}[T_A T_B \mid i]$，用首步分析写出 $m_0, m_1, m_2$ 满足的方程组，求 $R = 0$ 与 $R = 1$ 时的 $m_0$，并验证相关系数公式。(c) 取 $N = 10^4$、每代每碱基对重组率 $10^{-8}$，相关系数降到 0.5 与 0.1 时，两个位点相距多远？(d) 对群体重组率为 $R$ 的区段，说明 $\bar T$ 的方差为 $(2/R^{2})\int_0^R (R - x)\,c(x)\,dx$，计算 $R$ 为 1、10、100、1000 时的数值，并与 $1/R$ 比较。
2. **（计算与模拟）** 局部树的数目与树序列的大小。(a) 由第 1.3 节的推理证明 $\mathrm{E}[B] = R\,a_n$。(b) 取 $N = 10^4$、每代每碱基对重组率 $10^{-8}$、区段长 1 Mb，求 $n$ 为 2、1000、10000 时的 $\mathrm{E}[B]$ 及事件的平均间隔。(c) msprime 模拟得到的局部树平均数目依次约为 267、2717 与 3635。为什么少于 $\mathrm{E}[B] + 1$？为什么 $n = 2$ 时差得最多？（提示：在 SMC′ 下计算两条序列时，重组后漂浮的谱系接回自身原枝的概率。）(d) $n = 10^4$ 时，模拟的树序列平均约有 33700 条边。若把每棵局部树单独存储，共需多少条边？说明树序列的边数为什么大致为 $(2n - 2) + c\,(m - 1)$ 而不是 $(2n - 2)\,m$，其中 $m$ 为局部树数，$c$ 为每个断点新增的边数。
3. **（推导与计算）** 四配子检验与 $R_M$。(a) 证明：在无限位点模型下，若两个双等位位点之间没有重组，00、01、10、11 四种单倍型最多出现三种。(b) 5 条单倍型 h1–h5 在 6 个位点上的状态依次为：位点 1 为 11000，位点 2 为 01100，位点 3 为 11100，位点 4 为 00110，位点 5 为 10010，位点 6 为 00011（每串依次对应 h1–h5）。找出全部不相容的位点对，并按 Hudson 与 Kaplan（1985）的方法求 $R_M$。(c) 由表 2，计算 $R_M$ 与落在局部树上的事件数、改变拓扑的事件数之比，并说明 $R_M$ 远小于实际事件数的原因。
4. **（计算）** 一个小型树序列。4 个样本节点 0–3 的时间为 0，祖先节点 4、5、6、7 的时间依次为 0.5、1.5、2.5、4.0，序列长 10。边表的各行 `(left, right, parent, child)` 为：(0, 7, 4, 0)、(0, 7, 4, 1)、(0, 3, 5, 2)、(0, 3, 5, 3)、(7, 10, 5, 1)、(7, 10, 5, 3)、(3, 10, 6, 2)、(3, 7, 6, 4)、(7, 10, 6, 0)、(0, 3, 7, 4)、(0, 3, 7, 5)、(3, 7, 7, 3)、(3, 10, 7, 6)、(7, 10, 7, 5)。突变位于位置 1（节点 5 之上）、5（节点 4 之上）、8（节点 5 之上）与 9（节点 0 之上）。(a) 写出各区间上的局部树，并说明相邻两棵树之间各对应怎样的 SPR。(b) 求样本对 (0, 1) 与 (2, 3) 按区间长度加权的平均 TMRCA，以及枝形式的 $\hat\theta_\pi$，即样本对之间平均的连接枝长，按区间长度加权。(c) 写出 4 个位点上的基因型，求位点形式的 $\hat\theta_\pi$（每单位长度），并说明两种形式的关系。(d) 用四配子检验求 $R_M$，并与真实的断点数比较。(e) 若把三棵局部树分别存储，共需多少条边？
5. **（推导与计算）** 两种 ARG 表述。(a) 在 Griffiths 与 Marjoram（1997）的生灭过程中，$k$ 条谱系以速率 $\binom{k}{2}$ 减少一条、以速率 $k\rho/2$ 增加一条。对 $n = 2$，证明直到只剩一条谱系为止，期望的重组事件数为 $e^{\rho} - 1$，并求 $\rho$ 为 1、5、10、20 时的数值。（提示：允许单条谱系也以速率 $\rho/2$ 重组，利用平稳分布与更新论证。）(b) 与 Hudson 过程的模拟值（$\rho$ 为 1、5、10、20 时约为 1.0、5.7、12.4、30.9）以及落在局部树上的期望 $\rho$ 比较。(c) 为什么只追踪祖先物质不会丢失关于样本历史的任何信息？
6. **（讨论）** 推断的 ARG。(a) 结合表 2 说明，为什么同一组序列与大量不同的 ARG 相容。(b) 比较 ARGweaver、Relate 与 tsinfer 在模型假定、输出、可处理的样本量与不确定性表达上的取舍。若有 50 个高覆盖度的全基因组，或 10 万个芯片分型且已分相的样本，分别会优先考虑哪一种？(c) 用推断的树序列计算沿基因组的 TMRCA 或等位基因年龄来检测选择时，可能有哪些偏差来源？应如何检验结论的稳健性？

<details>
<summary>答案要点</summary>

1. (a) 状态 0：两条谱系以速率 1 合并，A 与 B 同时合并；以总速率 $R$ 重组，转入状态 1。状态 1：三对谱系各以速率 1 合并，AB 与只携带 A 的谱系合并使 A 合并，AB 与只携带 B 的谱系合并使 B 合并，只携带 A 与只携带 B 的谱系合并则回到状态 0；携带 AB 的谱系以速率 $R/2$ 重组，转入状态 2。状态 2：两条 A 谱系、两条 B 谱系各以速率 1 合并，使相应位点合并；四对异位点谱系各以速率 1 合并，回到状态 1。任何时刻携带 A 的谱系都恰有两条，以速率 1 合并，所以剩余的 $T_A$ 服从均值为 1 的指数分布，与所处状态无关；$T_B$ 同理。(b) 状态 $i$ 的停留时间均值为 $1/\lambda_i$、二阶矩为 $2/\lambda_i^{2}$，其中 $\lambda_0 = 1 + R$，$\lambda_1 = 3 + R/2$，$\lambda_2 = 6$；一个位点先合并后，另一位点剩余时间的期望为 1。由此得 $m_0 = (2 + 2R)/\lambda_0^{2} + (R/\lambda_0)\,m_1$，$m_1 = (6 + R)/\lambda_1^{2} + m_0/\lambda_1 + [R/(2\lambda_1)]\,m_2$，$m_2 = 1/3 + (2/3)\,m_1$。$R = 0$ 时 $m_0 = 2$，协方差 $m_0 - 1 = 1$；$R = 1$ 时解得 $m_0 = 51/32$，协方差为 $19/32 \approx 0.594$，与 $(1 + 18)/(1 + 13 + 18)$ 相同。用有理数精确求解，$R$ 取 2、5、10、20、50、100 时也都与公式一致；msprime 各模拟 10 万次，$R$ 为 1 与 10 时的相关系数为 0.591 与 0.110。(c) 由 $c(R) = 0.5$ 得 $R^{2} + 11R - 18 = 0$，$R \approx 1.45$；由 $c(R) = 0.1$ 得 $R^{2} + 3R - 162 = 0$，$R \approx 11.3$。每碱基对 $R = 4 \times 10^{-4}$，对应约 3.6 kb 与 28 kb。(d) $\mathrm{Var}(\bar T) = R^{-2}\int_0^R\int_0^R c(\lvert x - y\rvert)\,dx\,dy$，令 $u = \lvert x - y\rvert$ 即得所给形式。数值积分：$R$ 为 1、10、100、1000 时依次约为 0.83、0.39、0.087、0.014，而 $1/R$ 依次为 1、0.1、0.01、0.001；msprime 模拟 $R = 10$ 与 100 时得 0.386 与 0.089。由于 $c(x) \approx 1/x$ 的长尾，$R$ 较大时方差约为 $2\ln R/R$，比 $1/R$ 下降得慢。若 θ 为整个区段的值，两条序列的差异数 $K$ 满足 $\mathrm{Var}(K) = \theta + \theta^{2}\,\mathrm{Var}(\bar T)$，后一项就是有重组时的谱系方差。
2. (a) 对 $x$ 积分：$\int (\rho/2)\cdot 2a_n\,dx = R\,a_n$。(b) $R = 4 \times 10^{4} \times 10^{-8} \times 10^{6} = 400$；$a_2 = 1$，$a_{1000} \approx 7.485$，$a_{10000} \approx 9.788$，故 $\mathrm{E}[B]$ 约为 400、2994 与 3915，平均每 2.5 kb、334 bp 与 255 bp 一次。(c) 部分事件中，剪下的子树在与其他枝合并之前先接回了自身原来的枝，两侧的局部树完全相同，不形成新的断点。两条序列时，设重组发生在高为 $T$ 的树上时间 $u$ 处；在 SMC′ 下，漂浮的谱系在 $(u, T)$ 内与自身原枝和另一条枝各以速率 1 合并，接回自身的概率为 $\tfrac{1}{2}[1 - e^{-2(T - u)}]$。对 $u$ 取均匀分布、对 $T$ 按枝长加权（密度 $Te^{-T}$）求平均，恰为 1/3，与模拟中改变局部树的比例 0.665 吻合。样本越大，漂浮的谱系可以合并的其他枝越多，接回自身的比例越小：$n$ 为 1000 与 10000 时，改变局部树的事件约占 91% 与 93%。(d) $3635 \times 19998 \approx 7.3 \times 10^{7}$ 条，约为树序列的 2160 倍。模拟中每个断点平均只新增约 3.8 条边（同时删去约同样多的边），其余的边沿用，所以总边数约为第一棵树的 $2n - 2$ 条加上各断点新增的边：$19998 + 3.8 \times 3634 \approx 3.4 \times 10^{4}$。
3. (a) 无重组时两个位点共有一棵局部树。在无限位点模型下，每个位点只突变一次，携带衍生等位基因的单倍型恰为突变所在枝之下的全部样本。两条枝之下的样本集合或者互相嵌套，或者互不相交：嵌套时（设位点 1 的集合包含位点 2 的集合）不会出现 01；不相交时不会出现 11。故至多出现三种。(b) 逐对检查 15 个位点对，不相容的为 (1, 2)、(1, 5)、(2, 4)、(3, 4)、(3, 5)、(4, 5)、(4, 6)、(5, 6)。按右端点从小到大贪心地选取互不重叠的区间，得 (1, 2)、(2, 4)、(4, 5)、(5, 6)，$R_M = 4$：样本历史中至少有 4 次重组，分别位于位点 1 与 2、2 与 4、4 与 5、5 与 6 之间。(c) $15.4/177 \approx 0.087$，$15.4/91 \approx 0.17$。原因见第 2.2 节：落在局部树上的事件中约 18% 不改变局部树，改变局部树的事件中又约有 38% 只改变枝长；改变拓扑的事件只有在相关的枝上恰有突变时才产生四种单倍型；两个相邻信息位点之间无论发生多少次重组，最多只计一次。
4. (a) $[0, 3)$：((0, 1)4, (2, 3)5)7；$[3, 7)$：(((0, 1)4, 2)6, 3)7；$[7, 10)$：((0, 2)6, (1, 3)5)7。位置 3 处，样本 2 从节点 5 之下剪下，接到节点 4 之上的枝上，形成节点 6，节点 5 在这棵树中随之消失；位置 7 处，样本 1 从节点 4 之下剪下，接到样本 3 的枝上，形成节点 5，节点 4 随之消失。(b) (0, 1)：$(0.5 \times 7 + 4.0 \times 3)/10 = 1.55$；(2, 3)：$(1.5 \times 3 + 4.0 \times 7)/10 = 3.25$。三棵树上 6 个样本对的平均连接枝长依次为 6.0、5.83、6.67，按区间长度加权为 6.13。(c) 4 个位点上样本 0–3 的基因型依次为 0011、1100、0101、1000；各位点有差异的样本对数依次为 4、4、4、3，除以 6 个样本对并相加得 2.5，每单位长度为 0.25。位点形式的期望等于突变率乘以枝形式；这里的 0.25/6.13 ≈ 0.041 可视为对每单位长度、每单位时间突变率的估计（tskit 的 `diversity` 在 site 与 branch 两种模式下分别给出 0.25 与 6.13）。(d) 不相容的位点对只有 (1, 8) 与 (5, 8)，两个区间重叠，$R_M = 1$；真实的断点有 2 个。位点 1 与位点 5 分别标记 {2, 3} 与 {0, 1}，两个集合互不相交，只产生三种单倍型，因而检不出位置 3 处的拓扑变化。(e) 每棵树 6 条边，共 18 条；树序列只需 14 条。
5. (a) 允许单条谱系也以速率 $\rho/2$ 重组，得到一个不被吸收的生灭过程。由细致平衡 $\pi_k \cdot k\rho/2 = \pi_{k+1} \cdot (k+1)k/2$ 得 $\pi_k \propto \rho^{k}/k!$（$k \geq 1$），故 $\pi_1 = \rho/(e^{\rho} - 1)$，$\mathrm{E}_\pi[k] = \rho e^{\rho}/(e^{\rho} - 1)$。相邻两次进入状态 1 之间的平均间隔为 $1/[\pi_1(\rho/2)]$，乘以平稳的重组速率 $(\rho/2)\,\mathrm{E}_\pi[k]$，得每个周期的期望重组次数 $\mathrm{E}_\pi[k]/\pi_1 = e^{\rho}$；减去离开状态 1 的那一次，即得从两条谱系到一条谱系的 $e^{\rho} - 1$。数值为 1.72、147、$2.2 \times 10^{4}$ 与 $4.9 \times 10^{8}$，直接数值求解生灭过程得到相同结果；所需的期望时间为 $2(e^{\rho} - 1)/\rho^{2} - 2/\rho$，$\rho = 10$ 时约 440 个溯祖单位。(b) Hudson 过程的事件数只比落在局部树上的期望 $\rho$ 略多，多出的部分是断点落在两段祖先物质之间的重组；与 $e^{\rho} - 1$ 相比则少了许多个数量级。(c) 不携带祖先物质的序列在样本中没有后代，断点一侧没有祖先物质的重组、以及某位置找到最近共同祖先之后的事件，都不影响任何位置的局部树；样本的全部遗传历史由各位置的局部树决定，因此略去这些事件不丢失信息。这是 Hudson 算法与 msprime 能够处理长序列的前提。
6. (a) 表 2 中改变拓扑的事件约 91 次，可由数据推知的下界只有约 15 次；不改变局部树或只改变枝长的事件，以及两个相邻信息位点之间的多次重组，都可以在 ARG 中增减，而给定 ARG 时数据的概率不变或只略有变化。信息位点越稀，可容纳的 ARG 越多。(b) ARGweaver 在 SMC 与时间离散化的假定下抽取 ARG 的后验样本，能表达不确定性，但只适用于至多约 100 条序列；Relate 可处理数千条单倍型，输出带枝长的局部树；tsinfer 可处理数十万个样本，只推断拓扑，需要分相数据与已知的祖先状态，时间由 tsdate 等估计。50 个高覆盖度基因组适合用 ARGweaver（或 Relate）；10 万个已分相的芯片样本宜用 tsinfer 一类可扩展的方法，并另行估计时间。(c) 偏差来源包括：分相与祖先状态判定的错误；tsinfer 以频率代替年龄的近似；位点密度与重组率沿基因组的变化造成推断精度的差异；估计时间时所用的人口史先验不当；选择本身改变谱系形状，可能使基于中性假定的推断在受选择区域中更不准确。检验办法包括：用已知谱系的模拟数据（Day 048）评估方法在相应条件下的表现，比较不同方法的结果，在可行时使用后验样本而不是单一估计，并检查结论对重组图谱、人口史先验与分相的敏感性。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 带重组的溯祖 | coalescent with recombination | 向过去追溯时，谱系既可两两合并，也可因重组分为分别携带断点两侧祖先物质的两条谱系的溯祖过程 |
| 群体重组率 | population-scaled recombination rate (ρ) | 4Nr，r 为区段每代的重组概率；以 2N 代为时间单位时，每条谱系的重组速率为 ρ/2 |
| 祖先物质 | ancestral material | 谱系所携带的、在样本中留有后代的那部分序列；带重组的溯祖只需追踪祖先物质 |
| 局部树 | local tree (marginal tree) | 基因组某一位置上样本的谱系；带重组的溯祖下每棵局部树都服从 Kingman 溯祖，相邻局部树高度相关 |
| 祖先重组图 | ancestral recombination graph (ARG) | 记录样本祖先中全部合并与重组事件的图，所有位置的局部树都嵌在其中 |
| 剪枝–再嫁接 | subtree prune and regraft (SPR) | 剪下一棵子树并接到树上另一处的操作；每个断点只对应一次重组时，相邻局部树相差一次 SPR |
| SMC′ | SMC′ (SMC prime) | 序贯马尔可夫溯祖的改进，允许重组后漂浮的谱系接回自身原来的枝，更接近精确模型且仍为马尔可夫过程 |
| 四配子检验 | four-gamete test | 无限位点且无重组时，两个双等位位点最多出现三种单倍型；四种同时出现说明两位点之间至少发生过一次重组 |
| 最少重组事件数 | minimum number of recombination events (R_M) | 由四配子检验的不相容区间求得的样本历史中重组事件数的下界，常远小于实际事件数 |
| 树序列 | tree sequence | 用节点、边、位点与突变表格记录一串局部树的数据结构；相邻局部树共有的边只存储一次 |
| 边表 | edge table | 树序列中记录亲子关系的表格，每行表示在某一基因组区间内某节点是另一节点的亲代 |
| 简化 | simplification | 从指定样本出发向过去追溯，只保留与其祖先有关的节点与边的树序列操作 |
| 枝统计量 | branch statistic | 由局部树枝长计算的统计量；无限位点模型下，相应位点统计量的期望等于突变率乘以枝统计量 |
| Li–Stephens 模型 | Li–Stephens copying model | 把一条单倍型看作其他单倍型片段的不完全拼接、以复制对象的切换表示重组的隐马尔可夫模型；是 Relate 与 tsinfer 的核心组件 |

---

## 参考文献

- Griffiths, R. C. (1981). Neutral two-locus multiple allele models with recombination. *Theoretical Population Biology, 19*, 169–186.（DOI 未核实）
- Griffiths, R. C., & Marjoram, P. (1996). Ancestral inference from samples of DNA sequences with recombination. *Journal of Computational Biology, 3*(4), 479–502. https://doi.org/10.1089/cmb.1996.3.479
- Griffiths, R. C., & Marjoram, P. (1997). An ancestral recombination graph. In P. Donnelly & S. Tavaré (Eds.), *Progress in population genetics and human evolution* (pp. 257–270). Springer. https://doi.org/10.1007/978-1-4757-2609-1_16
- Hubisz, M., & Siepel, A. (2020). Inference of ancestral recombination graphs using ARGweaver. In J. Y. Dutheil (Ed.), *Statistical population genomics* (Methods in Molecular Biology, Vol. 2090, pp. 231–266). Humana. https://doi.org/10.1007/978-1-0716-0199-0_10
- Hudson, R. R. (1983). Properties of a neutral allele model with intragenic recombination. *Theoretical Population Biology, 23*(2), 183–201. https://doi.org/10.1016/0040-5809(83)90013-8
- Hudson, R. R., & Kaplan, N. L. (1985). Statistical properties of the number of recombination events in the history of a sample of DNA sequences. *Genetics, 111*(1), 147–164. https://doi.org/10.1093/genetics/111.1.147 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1202594)］
- Kelleher, J., Etheridge, A. M., & McVean, G. (2016). Efficient coalescent simulation and genealogical analysis for large sample sizes. *PLoS Computational Biology, 12*(5), e1004842. https://doi.org/10.1371/journal.pcbi.1004842 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4856371)］
- Kelleher, J., Wong, Y., Wohns, A. W., Fadil, C., Albers, P. K., & McVean, G. (2019). Inferring whole-genome histories in large population datasets. *Nature Genetics, 51*(9), 1330–1338. https://doi.org/10.1038/s41588-019-0483-y ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6726478)］
- Lewanski, A. L., Grundler, M. C., & Bradburd, G. S. (2024). The era of the ARG: An introduction to ancestral recombination graphs and their significance in empirical evolutionary genomics. *PLoS Genetics, 20*(1), e1011110. https://doi.org/10.1371/journal.pgen.1011110 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10796009)］
- Li, N., & Stephens, M. (2003). Modeling linkage disequilibrium and identifying recombination hotspots using single-nucleotide polymorphism data. *Genetics, 165*(4), 2213–2233. https://doi.org/10.1093/genetics/165.4.2213 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1462870)］
- Marjoram, P., & Wall, J. D. (2006). Fast "coalescent" simulation. *BMC Genetics, 7*, 16. https://doi.org/10.1186/1471-2156-7-16 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1458357)］
- McVean, G. A. T., & Cardin, N. J. (2005). Approximating the coalescent with recombination. *Philosophical Transactions of the Royal Society B: Biological Sciences, 360*, 1387–1393. https://doi.org/10.1098/rstb.2005.1673
- Ralph, P., Thornton, K., & Kelleher, J. (2020). Efficiently summarizing relationships in large samples: A general duality between statistics of genealogies and genomes. *Genetics, 215*(3), 779–797. https://doi.org/10.1534/genetics.120.303253 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7337078)］
- Rasmussen, M. D., Hubisz, M. J., Gronau, I., & Siepel, A. (2014). Genome-wide inference of ancestral recombination graphs. *PLoS Genetics, 10*(5), e1004342. https://doi.org/10.1371/journal.pgen.1004342 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4022496)］
- Speidel, L., Forest, M., Shi, S., & Myers, S. R. (2019). A method for genome-wide genealogy estimation for thousands of samples. *Nature Genetics, 51*(9), 1321–1329. https://doi.org/10.1038/s41588-019-0484-x ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7610517)］
- Wiuf, C., & Hein, J. (1999). Recombination as a point process along sequences. *Theoretical Population Biology, 55*(3), 248–259. https://doi.org/10.1006/tpbi.1998.1403
- Wohns, A. W., Wong, Y., Jeffery, B., Akbari, A., Mallick, S., Pinhasi, R., Patterson, N., Reich, D., Kelleher, J., & McVean, G. (2022). A unified genealogy of modern and ancient genomes. *Science, 375*(6583), eabi8264. https://doi.org/10.1126/science.abi8264 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10027547)］
- Wong, Y., Ignatieva, A., Koskela, J., Gorjanc, G., Wohns, A. W., & Kelleher, J. (2024). A general and efficient representation of ancestral recombination graphs. *Genetics, 228*(1), iyae100. https://doi.org/10.1093/genetics/iyae100 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11373519)］

**网络资源**（访问日期 2026-12-19）

- tskit developers. (n.d.). *Getting started with tskit*. tskit tutorials. https://tskit-dev.github.io/tutorials/getting_started.html
- tskit developers. (n.d.). *What is a tree sequence?* tskit tutorials. https://tskit-dev.github.io/tutorials/what_is.html
- tskit developers. (n.d.). *Inference overview*. tsinfer documentation. https://tsinfer.readthedocs.io/inference.html
- tskit developers. (n.d.). *Tutorial*. tsinfer documentation. https://tsinfer.readthedocs.io/tutorial.html

---

**上一讲** [Day 046 · 溯祖 IV：结构化溯祖与不完全谱系分选](day046-structured-coalescent-incomplete-lineage-sorting.md) ｜ **下一讲** [Day 048 · 计算实践：用 msprime 模拟溯祖](day048-msprime-coalescent-simulation.md)
