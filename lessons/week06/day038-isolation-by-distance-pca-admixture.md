# Day 038 · 距离隔离、PCA 与祖先成分推断

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 6 周 迁移、群体结构与近交 ｜ **发布日期** 2026-12-10 ｜ **建议用时** 约 120 分钟（讲义 45′ · 主读 40′ · 练习 35′）
> **主读** Coop 讲义第 3 章 *Population Structure and Correlations Among Loci*（概括与可视化群体结构的部分）；SPG 第 4 章 Liu et al.（2020）*Exploring population structure with admixture models and principal component analysis*
> **关键词** isolation by distance · neighborhood size · stepping-stone model · F_ST/(1 − F_ST) regression · principal component analysis · phase change · genealogical interpretation of PCA · synthetic maps · model-based clustering · STRUCTURE · ADMIXTURE · ancestry proportions · ghost admixture · clines versus clusters

## 学习目标

完成本讲后，应能够：

1. 说明距离隔离与邻域大小 $N_b = 4\pi D\sigma^{2}$ 的含义，并用成对 $F_{ST}/(1 - F_{ST})$ 对地理距离或其对数的回归估计 $D\sigma^{2}$；
2. 写出遗传主成分分析的计算步骤，解释"相变"阈值，以及主成分与溯祖时间、取样方案和空间上连续变化的关系；
3. 写出 STRUCTURE 与 ADMIXTURE 共用的混合模型似然，说明其假设，以及为什么 $K$ 与祖先成分不能直接解释为历史上的群体与混合事件；
4. 用 Lawson 等（2018）的三种情景说明同一张祖先成分柱状图可以对应不同的历史，并说出检验模型拟合的思路；
5. 结合野猪的案例，说明在连续分布的物种中如何区分距离隔离与离散的遗传类群。

---

## 1 距离隔离

### 1.1 从岛屿到连续分布

Day 036 的岛屿模型假定迁入者以相同的概率来自任何一个亚群体。多数生物的扩散距离有限，相距越远的个体相互交配的机会越小。Wright（1943）分析了这种情形：在连续分布、没有任何隔离障碍的群体中，只要扩散距离远小于分布范围，局部的随机漂变就会使相距较远的地点在等位基因频率上逐渐分化。这种遗传分化随地理距离增加的格局称为**距离隔离**（isolation by distance）。Wright（1943）把连续群体中可以看作随机交配的局部单元类比为岛屿模型中的亚群体；Wright（1946）进一步用这一局部范围（"邻域"）中的个体数衡量局部漂变的强度，并比较了不同交配系统的影响。在二维生境中，**邻域大小**（neighborhood size）为

$$N_b = 4\pi D\sigma^{2},$$

其中 $D$ 为个体的有效密度，$\sigma^{2}$ 为亲代与子代出生地点之间的距离在一个坐标轴上的方差。邻域越小，局部漂变越强，分化随距离增加得越快。

离散的对应物是**踏脚石模型**（stepping-stone model）：亚群体排列在一维或二维的格子上，迁移只发生在相邻的亚群体之间（Kimura & Weiss 1964）。在这一模型中，亚群体之间的遗传相关随距离增加而降低；而在岛屿模型中，任意两个亚群体之间的相关都相同。

### 1.2 F_ST 随距离增加

Rousset（1997）推导出，在二维生境中，成对亚群体之间的 $F_{ST}/(1 - F_{ST})$ 近似是距离对数的线性函数，斜率约为 $1/(4\pi D\sigma^{2})$，即 $1/N_b$；在一维生境中，它近似是距离本身的线性函数。于是，对成对的 $F_{ST}/(1 - F_{ST})$ 与距离（或其对数）做回归，就可以由斜率估计 $D\sigma^{2}$（练习 1）。

溯祖的视角给出直观的解释。以 Day 037 第 4 节的 $F_{ST} = 1 - \pi_W/\pi_B$ 为定义，记 $T_0$ 为同一亚群体中两个拷贝的平均溯祖时间，$T_r$ 为相距 $r$ 的两个亚群体中各取一个拷贝的平均溯祖时间。突变率很低时，

$$\frac{F_{ST}}{1 - F_{ST}} = \frac{T_r - T_0}{T_0}.$$

分母等于 $2N$ 乘以亚群体的数目，与迁移率无关（Day 036 第 4 节）；分子是相距 $r$ 的两条谱系首次进入同一亚群体所需的平均时间。在二维中，两条做随机游走的谱系相遇所需的时间随初始距离的对数增长，这就是对数线性关系的来源。相邻亚群体之间，$F_{ST}/(1 - F_{ST})$ 约为 $1/(4Nm)$，与无限岛屿模型相同（练习 2）。一个重要的推论是：斜率只取决于 $D\sigma^{2}$ 这样的局部量。把分布范围的边长加倍，$T_0$ 增加到四倍，相距一定距离的亚群体之间的 $F_{ST}$ 却几乎不变（练习 2）。

这一方法有两点限制。第一，斜率只给出乘积 $D\sigma^{2}$；要分别估计扩散距离，还需要独立的密度估计，而这里的 $D$ 是有效密度，与调查得到的个体密度可能相差很大（Day 031）。第二，线性近似只在一定的距离范围内成立：距离与扩散距离同一数量级时受局部细节的影响，距离很远时受突变与生境边界的影响。

### 1.3 距离隔离带来的问题

距离隔离使"一个物种的 $F_{ST}$"失去单一的含义。取样点相距 1 km 与相距 50 km 的两项研究，会对同一物种得到很不相同的 $F_{ST}$（练习 1），由此换算的 $Nm$（Day 036 第 5 节）也就没有明确的含义。Meirmans（2012）指出，许多分析默认以岛屿模型式的离散结构为零模型；在距离隔离下，层次结构检验与选择扫描（Day 075）会产生假阳性。因此应当先检验距离隔离，并在分析中考虑样本在空间上的依赖。第 4 节将看到，距离隔离还会使聚类方法在连续的变化中"找到"离散的类群。

---

## 2 遗传主成分分析

### 2.1 方法与来源

数据是 $n$ 个个体在 $m$ 个 SNP 上的基因型矩阵，元素为 0、1 或 2。对每个 SNP 减去 $2\hat p$，再除以 $\sqrt{2\hat p(1 - \hat p)}$，得到标准化矩阵 $X$；$XX^{\top}/m$ 度量个体两两之间的遗传协方差，与 Day 039 的亲缘矩阵密切相关。**主成分分析**（principal component analysis）求这一矩阵的特征向量，每个个体在前几个特征向量上的坐标（主成分得分）可以画成散点图。它不需要预先划分群体，也不假设任何进化模型。

Cavalli-Sforza 及其同事最早把主成分分析用于遗传数据（Patterson et al. 2006）。Menozzi 等（1978）用欧洲与近东 10 个位点上 38 个独立等位基因的群体频率计算主成分，第一主成分约占总变异的 30%，呈现地理梯度；他们把主成分得分在地图上插值，得到**合成地图**（synthetic map），并把梯度解释为早期农业随人群扩散而传播的证据。现在的分析通常以个体而不是群体为单位。

### 2.2 能否检测到结构

Patterson 等（2006）把随机矩阵理论引入这一方法：没有结构时，经适当标准化的最大特征值近似服从 Tracy–Widom 分布，据此可以检验各主成分是否反映真实的结构。他们还发现了**相变**（phase change）：对给定的数据量，低于某一阈值的分化几乎无法检测，略高于阈值则很容易检测，因此可以预测检测结构所需的数据量。对两个大小相同的群体，阈值约为 $F_{ST} = 1/\sqrt{nm}$（练习 3）：100 个个体时，$F_{ST} = 0.01$ 的阈值对应约 100 个位点，$F_{ST} = 0.001$ 则对应约 1 万个。基因组规模的数据因此能够揭示极其微弱的结构。

### 2.3 主成分反映什么

McVean（2009）证明，个体在主成分上的投影可以由样本两两之间的平均溯祖时间预测；主成分概括的是样本的谱系历史，而不是某一特定的过程。由此有三点推论。

第一，结果取决于取样。主成分得分的均值为 0，若两组样本分别有 $n_1$ 与 $n_2$ 个个体，它们在第一主成分上的平均得分满足 $n_1\bar x_1 + n_2\bar x_2 = 0$，样本少的一组离原点更远；取样不均衡还会提高检测所需的分化程度（练习 3）。

第二，空间上的连续变化会产生特定的几何形状。Novembre 与 Stephens（2008）显示，当遗传相似性随距离衰减时，主成分近似为不同频率的正弦函数：第一主成分是一个方向上的梯度，其后的主成分是频率更高的波。这是对空间数据做主成分分析的数学结果，与具体的迁徙历史无关；合成地图上的梯度与波纹与之相似，因此不能单独作为特定迁徙事件的证据。反过来，在近似距离隔离的群体中，前两个主成分的散点图会再现取样地点的地图：Novembre 等（2008）分析 1,387 名欧洲人的基因型，得到的图与欧洲地图惊人地相似（Day 042 精读）。

第三，主成分可以作为协变量。Price 等（2006）把前几个主成分作为协变量加入全基因组关联分析，以校正群体分层造成的假关联（Day 023）。

---

## 3 STRUCTURE 与 ADMIXTURE

### 3.1 混合模型

Pritchard、Stephens 与 Donnelly（2000）的 STRUCTURE 是一种**模型基聚类**（model-based clustering）方法。它假设样本来自 $K$ 个群体，每个群体在每个位点上有自己的等位基因频率；在每个群体内部，位点处于 Hardy–Weinberg 平衡与连锁平衡。在不考虑混合的模型中，每个个体属于其中一个群体；在混合模型中，个体 $i$ 有一组**祖先成分**（ancestry proportions）$q_{i1}, \ldots, q_{iK}$，其和为 1，它在每个位点上的每个基因拷贝都独立地以概率 $q_{ik}$ 来自第 $k$ 个群体。记第 $k$ 个群体在位点 $l$ 上某个等位基因的频率为 $f_{kl}$，个体 $i$ 在该位点携带这一等位基因的拷贝数为 $g_{il}$，则每个拷贝为该等位基因的概率为 $\pi_{il} = \sum_k q_{ik} f_{kl}$，对数似然为

$$\ln L = \sum_{i}\sum_{l}\Big[g_{il}\ln \pi_{il} + (2 - g_{il})\ln(1 - \pi_{il})\Big] + C,$$

其中 $C$ 与参数无关。STRUCTURE 在贝叶斯框架中用马尔可夫链蒙特卡洛方法估计 $q$ 与 $f$；ADMIXTURE 采用同一似然，以最大似然法求解，速度快得多，估计的精度与 STRUCTURE 相当（Alexander et al. 2009）。

模型的假设决定了它"看到"的信号。把频率不同的群体混在一起，会产生杂合子缺失（Wahlund 效应，Day 023）与不连锁位点之间的连锁不平衡（Day 024）；模型通过把个体分配到不同的成分来消除这些偏离。因此，其他产生这两种偏离的因素，如样本中的近亲个体与紧密连锁的位点，也可能表现为额外的成分；实际分析前通常需要去除近亲个体，并按连锁不平衡筛选位点（Liu et al. 2020）。此外，混合模型只利用等位基因频率，不利用位点在染色体上的排列：祖先比例相同的个体可能有完全不同的历史，第一代杂种与多代以前混合的个体都可以有 $q = 0.5$（练习 4）。混合发生的时间要从祖先片段的长度或混合连锁不平衡的衰减中推断（Day 024）。

### 3.2 K 的含义

$K$ 是模型的参数，而不是对"有多少个群体"的直接回答。对任何 $K$，算法都会返回 $K$ 个成分；各种选择 $K$ 的统计量只能作为参考。Pritchard 等（2000）已经指出，对模型的轻微偏离也可能导致 $K$ 被高估。模型中的"群体"是使数据最符合模型假设的理想化群体，其等位基因频率由现有样本估计，包含了各被取样群体自身的漂变，不一定对应历史上真实存在的群体。

### 3.3 同一张柱状图，不同的历史

Lawson、van Dorp 与 Falush（2018）用模拟说明了这一点（表 1）。在三种人口历史下，ADMIXTURE 的柱状图几乎完全相同，都把同一个群体显示为两个成分的混合，但只有第一种情景中真的发生过混合。第二种情景涉及一个未被取样的**幽灵群体**（ghost population）；第三种情景中没有任何基因流，只有一个姐妹群体经历了强烈的漂变。

**表 1** Lawson 等（2018）模拟的三种情景

| 情景 | 真实历史 | 柱状图为什么显示"混合" |
|---|---|---|
| 近期混合 | 一个群体由两个已取样群体近期混合形成 | 确实发生过混合 |
| 幽灵混合 | 一个群体由一个已取样群体与一个未取样群体各半混合形成，后者与另一个已取样群体亲缘最近 | 模型不为未取样的群体单独设置成分，只能用与它最接近的已取样群体来表示它 |
| 近期瓶颈 | 两个姐妹群体约 20 代前分开，其中一个随即经历强烈的瓶颈，没有任何基因流 | 经历瓶颈的群体因强烈漂变自成一个成分，另一个姐妹群体被表示为这一成分与其他成分的混合 |

他们的 badMIXTURE 方法利用染色体绘图（chromosome painting）得到的"调色板"，检查模型对数据的哪些特征拟合得不好：在真实的近期混合下，残差没有系统的模式；幽灵混合与近期瓶颈两种情景的主要差别表现在调色板上。这项研究提示，柱状图是模型对数据的一种拟合，而不是对历史的直接描述。在此基础上，还可以用检验混合的统计量（Day 086 的 D 统计量）与祖先片段的长度分布等独立证据加以检验。

---

## 4 连续还是离散

距离隔离与离散的类群是两种不同的结构，在主成分图与柱状图上却可能很难区分。在连续的梯度中，主成分呈现梯度与波纹（第 2.3 节），聚类方法则倾向于把梯度切成若干段，并把段与段之间的个体显示为"混合"。取样方式会加剧这一问题：若取样点集中在分布范围中相距较远的几处，连续的梯度在数据中就表现为几个分离的类群。Bradburd、Coop 与 Ralph（2018）指出，距离隔离较强时，模型基聚类倾向于高估离散类群的数目；他们的 conStruct 方法让每个"层"内的亲缘关系随距离衰减，同时估计每个样本在各层中所占的比例，从而在同一个模型中比较连续结构与离散结构。

实践中可以依次考虑：检验遗传距离是否随地理距离增加（第 1 节）；尽量在空间上均匀取样；比较考虑与不考虑空间的模型；检查模型的拟合与残差（第 3.3 节）；用多种方法相互印证。无论用哪种方法，类群的数目与边界都应当被看作需要检验的假说，而不是数据直接给出的事实。

---

## 5 案例研究：野猪的遗传结构

**问题** 野猪（*Sus scrofa*）在以卢森堡为中心的研究区域内连续分布。为了划定疾病管理的单元，Frantz 等（2009）希望知道河流、高速公路等是否把这一群体分隔成了遗传上不同的单元。

**方法** 他们对 697 个个体的多位点基因型，分别用考虑空间位置的贝叶斯聚类程序（BAPS 与 Geneland）与不考虑空间位置的 STRUCTURE 进行分析，检验了数据中的距离隔离，并用模拟研究距离隔离对这些方法的影响。

**结果** 不同程序给出的类群数目与边界并不一致，其中一些类群难以找到生物学上的解释。数据中存在距离隔离；模拟显示，距离隔离本身就可能使这些方法高估群体结构。作者因此无法确定所推断的类群是真实存在的，还是距离隔离造成的假象（Frantz et al. 2009）。

**意义** 第一，在连续分布的物种中，聚类结果需要与距离隔离这一零模型比较（Meirmans 2012）。第二，"无法区分"本身就是重要的结论：作者建议先检验距离隔离，不要依赖单一的方法；若把距离隔离造成的类群当作真实的单元，管理或保护单元就可能被划错。第三，它与第 3、4 节的结论一致：聚类方法总会给出答案，答案是否反映真实的历史，要靠模型检验与独立的证据来判断。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 3 章 Population Structure and Correlations Among Loci](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/03%3A_Population_Structure_and_Correlations_Among_Loci) | 概括与可视化群体结构的部分，约 20 分钟 |
| 必读 | SPG 第 4 章，Liu, Shringarpure, Lange & Novembre（2020）：[Exploring population structure with admixture models and principal component analysis](https://link.springer.com/protocol/10.1007/978-1-0716-0199-0_4) | 开放获取；以人类数据为例的 PCA 与 ADMIXTURE 操作流程及注意事项，约 20 分钟 |
| 精读 | Lawson et al.（2018）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6092366) | 三种情景、badMIXTURE 与解读柱状图时的注意事项 |
| 选读 | Novembre & Stephens（2008）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3989108) | 空间数据的主成分为什么呈正弦形 |
| 选读 | Rousset（1997）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1207888) | 距离隔离下成对分化随距离变化的理论 |
| 选读 | Bradburd et al.（2018）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6116973) | 在同一模型中比较连续与离散的结构 |

---

## 思考与练习

1. **（计算）** 某种植物在二维生境中连续分布，有效密度约为每平方千米 10 株。七对取样点之间的距离与 $F_{ST}$ 为：1 km，0.010；2 km，0.024；4 km，0.042；8 km，0.057；16 km，0.071；32 km，0.086；64 km，0.103。(a) 计算各对的 $F_{ST}/(1 - F_{ST})$，对 $\ln r$ 做最小二乘回归，求斜率、邻域大小 $N_b$ 与扩散参数 $\sigma$。(b) 用回归线预测相距 1 km 与 50 km 的取样点之间的 $F_{ST}$，并按无限岛屿模型换算 $Nm$。两项研究分别以这两种间距取样，会得出什么不同的结论？(c) 若同样的数据来自沿河岸分布的线状生境，应当怎样做回归？(d) 为什么回归只能估计 $D\sigma^{2}$？若用调查得到的个体密度代替有效密度，$\sigma$ 的估计会偏向哪一方向？
2. **（推导与计算）** 二维踏脚石模型：$L \times L$ 个亚群体排成首尾相接的环面，每个亚群体有 $N$ 个二倍体个体；每条谱系以速率 $m$ 迁到四个相邻亚群体之一（各 $m/4$），同一亚群体中的两条谱系以速率 $1/(2N)$ 合并（连续时间近似）。(a) 证明以 $F_{ST} = 1 - T_0/T_r$ 定义时，$F_{ST}/(1 - F_{ST}) = (T_r - T_0)/T_0$。(b) 已知 $T_0 = 2NL^{2}$（Day 036 第 4 节），写出 $T_0$ 满足的首步分析方程，证明相邻亚群体之间 $F_{ST}/(1 - F_{ST}) = (1 - 1/L^{2})/(4Nm)$，并与无限岛屿模型比较。(c) 取 $L = 41$、$N = 50$、$m = 0.1$，用线性方程组求出沿一个坐标轴相距 $r = 1, \ldots, 10$ 的 $T_r$，计算 $F_{ST}$，并对 $r = 2, \ldots, 10$ 做 $F_{ST}/(1 - F_{ST})$ 对 $\ln r$ 的回归。斜率与 $1/(4\pi D\sigma^{2})$ 相比如何（这里 $D = N$，$\sigma^{2} = m/2$）？(d) 把 $L$ 改为 81，$T_0$ 与各 $F_{ST}$ 如何变化？这说明了什么？
3. **（推导与模拟）** (a) 两个大小相同的群体各自从共同祖先漂变 $F$（两群体间的 $F_{ST}$ 约为 $F$）。标准化后，每个个体的基因型向量可以写成"所属群体的均值 + 方差约为 1 的独立噪声"。证明两群体均值之差的平方长度约为 $4Fm$，因而在以个体为观测、以 SNP 为维度的协方差矩阵中形成一个大小约为 $Fm$ 的"尖峰"。已知随机矩阵理论的结论：有 $n$ 个观测、$m$ 个维度时，尖峰超过 $\sqrt{m/n}$ 才能在样本特征值中显现。由此推出阈值 $F \approx 1/\sqrt{nm}$。(b) 100 个个体、$F_{ST}$ 为 0.01 与 0.001 时，大约需要多少个位点？1000 个个体、$F_{ST} = 0.001$ 时呢？(c) 用 Day 036 的 Beta 分布模拟 50 + 50 个个体（祖先频率在 0.05 到 0.95 之间均匀分布），取 1000 与 1 万个位点及不同的 $F$，计算第一主成分得分与群体标签的相关系数的绝对值。(d) 若两组样本为 90 + 10，第一主成分上两组的平均得分有什么关系？推广 (a) 的推导，阈值如何变化？用模拟检验。
4. **（计算与概念）** 两个群体在 20 个祖先信息位点上，等位基因 $A$ 的频率都分别为 0.9 与 0.1，各位点相互独立。(a) 在混合模型下，$q = 0.5$（$q$ 为来自群体 1 的比例）的个体在一个这样的位点上三种基因型的概率各是多少？第一代杂种（两个拷贝分别来自两个群体）呢？与群体 1 回交的后代（期望 $q = 0.75$）与 $q = 0.75$ 的混合模型相比呢？(b) 某个体在 20 个位点上的基因型为 $AA$ 6 个、$Aa$ 8 个、$aa$ 6 个。求 $q$ 的最大似然估计及其近似标准误，并比较数据在"$q = 0.5$ 的混合模型"与"第一代杂种"下的对数似然。(c) 这说明了混合模型的什么局限？若这 20 个位点紧密连锁，模型的哪一条假设被违背？会有什么后果？
5. **（文献评论）** (a) 用表 1 解释，为什么"柱状图显示某群体一半属于成分 A"不等于"该群体由 A 与另一群体混合而成"。badMIXTURE 用什么信息区分这些情景？还有哪些独立的证据可用？(b) Frantz 等（2009）为什么无法判断野猪的类群是否真实？若由你设计后续研究，你会怎样取样与分析？(c) Novembre 与 Stephens（2008）对合成地图的批评是什么？这是否意味着 Menozzi 等（1978）关于农业传播方式的结论是错的？(d) 比较 PCA 与 ADMIXTURE：各需要什么假设？各适合回答什么问题？

<details>
<summary>答案要点</summary>

1. (a) $F_{ST}/(1 - F_{ST})$ 依次约为 0.0101、0.0246、0.0438、0.0604、0.0764、0.0941、0.1148；对 $\ln r$ 回归，斜率约为 0.0250，截距约为 0.0086，$N_b \approx 1/0.0250 \approx 40$；$\sigma^{2} = N_b/(4\pi D) \approx 0.318\ \mathrm{km}^{2}$，$\sigma \approx 0.56$ km（代码验算）。(b) 回归线给出 1 km 处 $F_{ST} \approx 0.0085$，50 km 处约为 0.096；按 $Nm = (1/F_{ST} - 1)/4$ 换算，前者约为 29，后者约为 2.3，相差十倍以上（代码验算）。前一项研究会认为该物种接近随机交配，后一项会认为分化明显、基因流有限。二者都没有算错，描述的是不同空间尺度上的分化；比较不同研究的 $F_{ST}$ 时，必须同时比较取样的空间尺度。(c) 线状生境中应以距离本身而不是其对数为自变量，斜率与 $D\sigma^{2}$ 的换算关系也不同（$D$ 为单位长度上的密度）。(d) 理论预测只依赖于乘积 $D\sigma^{2}$：密度加倍、扩散距离的方差减半，得到的格局相同。有效密度通常低于调查得到的密度（与 Day 031 中 $N_e/N$ 通常小于 1 同理），若代入调查密度，$\sigma$ 会被低估；例如调查密度是有效密度的 3 倍时，$\sigma$ 的估计从约 0.56 km 降到约 0.33 km（代码验算）。
2. (a) $F_{ST}/(1 - F_{ST}) = (1 - T_0/T_r)/(T_0/T_r) = (T_r - T_0)/T_0$。(b) 两条谱系在同一亚群体时，任一谱系迁出的总速率为 $2m$，合并的速率为 $1/(2N)$，迁出后二者成为相邻；因此 $[2m + 1/(2N)]\,T_0 = 1 + 2m\,T_1$。代入 $T_0 = 2NL^{2}$，得 $T_1 - T_0 = (L^{2} - 1)/(2m)$，于是 $F_{ST}/(1 - F_{ST}) = (L^{2} - 1)/(4NmL^{2}) = (1 - 1/L^{2})/(4Nm)$。无限岛屿模型中 $F_{ST} = 1/(1 + 4Nm)$，即 $F_{ST}/(1 - F_{ST}) = 1/(4Nm)$：相邻亚群体之间的分化与以总迁移率 $m$ 计算的岛屿模型几乎相同，区别在于踏脚石模型中分化随距离继续增加。(c) $r$ 为 1、2、5、10 时，$F_{ST}$ 约为 0.048、0.068、0.092、0.108；回归斜率约为 0.0305，理论值 $1/(4\pi \times 50 \times 0.05) \approx 0.0318$；由斜率得到的 $N_b \approx 33$，理论值约为 31（代码验算）。差别主要来自环面的有限大小。(d) $L = 81$ 时 $T_0$ 从 168,100 增加到 656,100，即四倍，但 $F_{ST}$ 依次约为 0.048、0.068、0.093、0.110，几乎不变，回归斜率约为 0.0318（代码验算）。相距一定距离的亚群体之间的分化由邻域大小这样的局部量决定，与物种的总大小无关；总大小只影响亚群体内的多样性（与 $T_0$ 成正比），这与 Day 036 第 4 节 Strobeck 的结论一致。
3. (a) 对第 $l$ 个 SNP，两群体标准化均值之差为 $\delta_l = 2(p_{1l} - p_{2l})/\sqrt{2\bar p_l(1 - \bar p_l)}$。两群体各自独立地从祖先频率 $p_a$ 漂变，$E[(p_{1} - p_{2})^{2}] = 2Fp_a(1 - p_a)$，而 $2\bar p(1 - \bar p) \approx 2p_a(1 - p_a)$，故 $E[\delta_l^{2}] \approx 4F$，$m$ 个位点合计约为 $4Fm$。中心化后两组的均值为 $\pm\delta/2$，协方差矩阵在 $\delta$ 方向上增加 $\lVert\delta\rVert^{2}/4 \approx Fm$。令 $Fm > \sqrt{m/n}$，得 $F > 1/\sqrt{nm}$。(b) 所需位点数约为 $1/(nF^{2})$：100 个个体时依次约为 100 与 1 万个；1000 个个体、$F_{ST} = 0.001$ 时约为 1000 个。(c) 每种组合重复 20 次：1000 个位点时阈值约为 0.0032，$F$ 为 0.001、0.002、0.005、0.01 时相关系数的绝对值依次约为 0.14、0.20、0.68、0.91；1 万个位点时阈值约为 0.001，依次约为 0.34、0.85、0.97、0.99（代码验算）。检测能力在阈值附近迅速上升；样本有限时，过渡不是严格的突变。(d) 得分之和为 0，故 $90\bar x_1 + 10\bar x_2 = 0$，$\bar x_2 = -9\bar x_1$，小的一组离原点远 9 倍。两组比例为 $w$ 与 $1 - w$ 时，尖峰约为 $4w(1 - w)Fm$，阈值变为 $1/[4w(1 - w)\sqrt{nm}]$；$w = 0.1$、$n = 100$、1 万个位点时约为 0.0028，是均衡取样时的 2.8 倍。模拟中 $F$ 为 0.001、0.002、0.003、0.005、0.01 时，相关系数的绝对值依次约为 0.16、0.23、0.41、0.83、0.95（代码验算）。
4. (a) $q = 0.5$ 时，每个拷贝为 $A$ 的概率 $\pi = 0.5$，三种基因型的概率为 0.25、0.50、0.25；第一代杂种为 $AA$ 0.09、$Aa$ 0.82、$aa$ 0.09；回交后代为 0.45、0.50、0.05，而 $q = 0.75$ 的混合模型为 0.49、0.42、0.09（代码验算）。(b) 似然只通过 $\pi = 0.1 + 0.8q$ 依赖于 $q$，$\hat\pi = (2 \times 6 + 8)/40 = 0.5$，故 $\hat q = 0.5$；标准误约为 $\sqrt{0.5 \times 0.5/40}/0.8 \approx 0.099$。对数似然在混合模型（$q = 0.5$）下约为 −22.18，在第一代杂种下约为 −30.48，相差约 8.3，似然比约为 4000（代码验算）。第一代杂种在 20 个位点中期望约有 16.4 个杂合，观察到的 8 个接近混合模型的期望 10 个。(c) 混合模型只描述祖先比例，假定两个拷贝的来源相互独立；第一代杂种、回交后代与多代混合的个体可以有相同或相近的 $q$，却有不同的基因型分布，要区分它们需要对两个拷贝的来源联合建模。若位点紧密连锁，就违背了位点之间相互独立的假设：祖先成片段地遗传，有效的独立位点数少于 20，标准误被低估；但片段的长度本身包含了混合时间的信息（Day 024）。
5. (a) 祖先成分是模型拟合的结果：在幽灵混合中，未取样的群体被表示为与它最接近的已取样群体；在近期瓶颈中，没有任何基因流的姐妹群体也被表示为混合。badMIXTURE 比较由染色体绘图得到的调色板与模型的预测，用残差的模式判断模型在哪里拟合不佳。独立的证据包括检验混合的统计量（Day 086）、祖先片段长度的分布（Day 024）、古 DNA 样本以及明确的人口历史模型。(b) 几种程序的结果不一致，数据中又存在距离隔离，而模拟表明距离隔离本身就能产生类似的类群；现有的取样设计不足以区分两种解释。后续研究可以在空间上均匀取样，并在假定障碍的两侧与同侧以相同的距离成对取样；在距离隔离回归中加入"是否跨越障碍"作为解释变量；使用同时允许连续与离散结构的模型（Bradburd et al. 2018）；用模拟检验方法的表现；并结合遥测或亲子鉴定等直接的扩散数据。(c) 只要遗传相似性随距离衰减，主成分就会呈现梯度与波纹，因此这些格局本身不能区分人群扩散与其他历史。这并不意味着结论一定错误，而是说明主成分的梯度不足以支持它；结论需要由古 DNA、考古年代等独立证据检验。(d) PCA 不需要群体划分与进化模型，给出连续的坐标轴，适合探索数据、展示空间梯度与校正群体分层，但结果受取样影响；ADMIXTURE 假设 $K$ 个群体、群体内的 Hardy–Weinberg 平衡与连锁平衡以及拷贝来源的独立性，给出可以解释为模型比例的祖先成分，适合在模型合理时描述个体与参照群体的关系。两者都是描述性的方法，推断历史还需要明确的人口历史模型（Day 046）。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 距离隔离 | isolation by distance | 由于个体的扩散距离有限，遗传分化随地理距离增加而增加的格局；不需要任何隔离障碍 |
| 邻域大小 | neighborhood size (N_b) | 连续分布群体中局部漂变强度的度量，二维时为 4πDσ²，其中 D 为有效密度，σ² 为亲子间扩散距离在一个坐标轴上的方差 |
| 踏脚石模型 | stepping-stone model | 亚群体排列在一维或二维格子上、迁移只发生在相邻亚群体之间的群体结构模型 |
| 主成分分析 | principal component analysis (PCA) | 求个体间遗传协方差矩阵的特征向量，用少数几个正交轴概括遗传变异的探索性方法；不需要预先划分群体，也不假设进化模型 |
| 相变（群体结构检测） | phase change (detection of population structure) | 给定样本量与位点数时，分化低于某一阈值几乎无法用主成分检测、略高于阈值则容易检测的现象；两个等大群体的阈值约为 F_ST ≈ 1/√(nm) |
| 合成地图 | synthetic map | 把群体等位基因频率的主成分得分在地理空间上插值得到的地图；其中的梯度与波纹可能只是空间数据主成分分析的数学结果 |
| 模型基聚类 | model-based clustering | 用明确的概率模型把个体归入若干类群或估计其祖先成分的方法，如 STRUCTURE 与 ADMIXTURE；结果依赖于模型的假设 |
| 祖先成分 | ancestry proportions (q) | 混合模型中个体的基因拷贝来自 K 个模型群体的比例；是模型拟合的结果，不一定对应真实的历史群体或混合事件 |
| 幽灵群体 | ghost population | 对样本的历史有贡献、但未被取样或已经灭绝的群体；混合模型常把它表示为与之最接近的已取样群体的混合 |

---

## 参考文献

- Alexander, D. H., Novembre, J., & Lange, K. (2009). Fast model-based estimation of ancestry in unrelated individuals. *Genome Research, 19*(9), 1655–1664. https://doi.org/10.1101/gr.094052.109 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2752134)］
- Bradburd, G. S., Coop, G. M., & Ralph, P. L. (2018). Inferring continuous and discrete population genetic structure across space. *Genetics, 210*(1), 33–52. https://doi.org/10.1534/genetics.118.301333 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6116973)］
- Frantz, A. C., Cellina, S., Krier, A., Schley, L., & Burke, T. (2009). Using spatial Bayesian methods to determine the genetic structure of a continuously distributed population: Clusters or isolation by distance? *Journal of Applied Ecology, 46*(2), 493–505. https://doi.org/10.1111/j.1365-2664.2008.01606.x
- Kimura, M., & Weiss, G. H. (1964). The stepping stone model of population structure and the decrease of genetic correlation with distance. *Genetics, 49*(4), 561–576. https://doi.org/10.1093/genetics/49.4.561 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1210594)］
- Lawson, D. J., van Dorp, L., & Falush, D. (2018). A tutorial on how not to over-interpret STRUCTURE and ADMIXTURE bar plots. *Nature Communications, 9*, 3258. https://doi.org/10.1038/s41467-018-05257-7 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6092366)］
- Liu, C.-C., Shringarpure, S., Lange, K., & Novembre, J. (2020). Exploring population structure with admixture models and principal component analysis. In J. Y. Dutheil (Ed.), *Statistical population genomics* (Methods in Molecular Biology, Vol. 2090, pp. 67–86). Humana. https://doi.org/10.1007/978-1-0716-0199-0_4 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8722024)］
- McVean, G. (2009). A genealogical interpretation of principal components analysis. *PLoS Genetics, 5*(10), e1000686. https://doi.org/10.1371/journal.pgen.1000686 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2757795)］
- Meirmans, P. G. (2012). The trouble with isolation by distance. *Molecular Ecology, 21*(12), 2839–2846. https://doi.org/10.1111/j.1365-294X.2012.05578.x
- Menozzi, P., Piazza, A., & Cavalli-Sforza, L. (1978). Synthetic maps of human gene frequencies in Europeans. *Science, 201*(4358), 786–792. https://doi.org/10.1126/science.356262
- Novembre, J., Johnson, T., Bryc, K., Kutalik, Z., Boyko, A. R., Auton, A., Indap, A., King, K. S., Bergmann, S., Nelson, M. R., Stephens, M., & Bustamante, C. D. (2008). Genes mirror geography within Europe. *Nature, 456*(7218), 98–101. https://doi.org/10.1038/nature07331
- Novembre, J., & Stephens, M. (2008). Interpreting principal component analyses of spatial population genetic variation. *Nature Genetics, 40*(5), 646–649. https://doi.org/10.1038/ng.139 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3989108)］
- Patterson, N., Price, A. L., & Reich, D. (2006). Population structure and eigenanalysis. *PLoS Genetics, 2*(12), e190. https://doi.org/10.1371/journal.pgen.0020190 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1713260)］
- Price, A. L., Patterson, N. J., Plenge, R. M., Weinblatt, M. E., Shadick, N. A., & Reich, D. (2006). Principal components analysis corrects for stratification in genome-wide association studies. *Nature Genetics, 38*(8), 904–909. https://doi.org/10.1038/ng1847
- Pritchard, J. K., Stephens, M., & Donnelly, P. (2000). Inference of population structure using multilocus genotype data. *Genetics, 155*(2), 945–959. https://doi.org/10.1093/genetics/155.2.945 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1461096)］
- Rousset, F. (1997). Genetic differentiation and estimation of gene flow from *F*-statistics under isolation by distance. *Genetics, 145*(4), 1219–1228. https://doi.org/10.1093/genetics/145.4.1219 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1207888)］
- Wright, S. (1943). Isolation by distance. *Genetics, 28*(2), 114–138. https://doi.org/10.1093/genetics/28.2.114 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1209196)］
- Wright, S. (1946). Isolation by distance under diverse systems of mating. *Genetics, 31*, 39–59.（DOI 未核实）

**网络资源**（访问日期 2026-12-10）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 3 Population structure and correlations among loci. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/03%3A_Population_Structure_and_Correlations_Among_Loci

---

**上一讲** [Day 037 · F 统计量](day037-f-statistics.md) ｜ **下一讲** [Day 039 · 近交与亲缘：IBD、亲缘系数与 ROH](day039-inbreeding-kinship-ibd-roh.md)
