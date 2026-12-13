# Day 040 · 近交衰退与杂种优势

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 6 周 迁移、群体结构与近交 ｜ **发布日期** 2026-12-12 ｜ **建议用时** 约 120 分钟（讲义 45′ · 主读 40′ · 练习 35′）
> **主读** Merrick 等（2023）*Crop Genetics* 第 7 章 *Inbreeding and Heterosis*；Coop 讲义第 11 章 *The Interaction of Selection, Mutation, and Migration*（突变–选择平衡部分）
> **关键词** inbreeding depression · directional dominance · inbreeding load · lethal equivalents · partial dominance hypothesis · overdominance hypothesis · pseudo-overdominance · purging · drift load · heterosis · hybrid breeding · genetic rescue · outbreeding depression

## 学习目标

完成本讲后，应能够：

1. 由单位点模型推导近交对群体均值的影响，说明近交衰退为什么需要方向性显性，并用致死当量度量近交负荷；
2. 比较部分显性假说与超显性假说的预测，说明假超显性如何混淆二者，并评价现有证据；
3. 推导突变–选择平衡下的近交负荷，解释为什么强有害的隐性突变容易被清除，而轻度有害、部分隐性的突变难以清除；
4. 推导杂种优势与亲本间等位基因频率差的关系，解释杂种优势在 F2 中减半以及杂交育种的原理；
5. 结合佛罗里达美洲狮的案例，说明遗传拯救的依据与风险。

---

## 1 近交衰退

### 1.1 现象与度量

近交后代某一性状的均值低于非近交后代，称为**近交衰退**（inbreeding depression）。Hedrick 与 Garcia-Dorado（2016）把它概括为近交造成的适合度下降，并指出这几乎是普遍的现象；近交衰退及其进化后果的经典综述见 Charlesworth 与 Charlesworth（1987）。植物中常以 $\delta = 1 - w_s/w_o$ 度量，$w_s$ 与 $w_o$ 分别为自交与异交后代的适合度。Husband 与 Schemske（1996）汇总了 79 个群体的估计值：以异交为主的物种，累积的 $\delta$ 平均为 0.53；以自交为主的物种平均只有 0.23，而且 $\delta$ 与自交率负相关。

Morton、Crow 与 Muller（1956）分析人类近亲婚配的数据时，把存活率的对数写成近交系数的线性函数：

$$\ln S = -(A + BF),$$

其中 $S$ 为存活率，$A$ 度量随机交配时的死亡，$B$ 为**近交负荷**（inbreeding load）。他们用**致死当量**（lethal equivalent）表示 $B$：一组有害等位基因若全部处于纯合状态平均造成一次死亡，就构成一个致死当量，例如一个致死等位基因，或两个各使死亡概率为 1/2 的等位基因。$B$ 是每个配子携带的致死当量数，每个二倍体个体携带 $2B$ 个。

### 1.2 单位点模型

设一个位点上 $AA$、$Aa$、$aa$ 的基因型值分别为 $a$、$d$、$-a$（以两种纯合子的中点为原点），$p$ 与 $q$ 为 $A$ 与 $a$ 的频率。近交系数为 $F$ 时，三种基因型的频率分别为 $p^{2} + Fpq$、$2pq(1 - F)$、$q^{2} + Fpq$（Day 023），群体均值为

$$M_F = a(p - q) + 2pqd(1 - F) = M_0 - 2pqdF.$$

由此有三点推论。第一，均值随 $F$ 线性下降。第二，只有存在显性（$d \neq 0$）的位点才有贡献：近交改变基因型频率而不改变等位基因频率，纯加性的性状不会出现近交衰退。第三，对多个位点求和，$M_F = M_0 - 2F\sum_i p_i q_i d_i$；只有当各位点的 $d_i$ 主要朝同一方向，即提高性状值的等位基因倾向于显性时，总和才明显大于 0，这称为**方向性显性**（directional dominance）。适合度的组分正符合这一条件，因为有害等位基因多为隐性或部分隐性（Day 026）。若各位点对适合度的效应相乘，与 $F$ 成线性关系的就是 $\ln w$ 而不是 $w$ 本身，这正是 Morton 等的公式（练习 1）。

---

## 2 部分显性还是超显性

关于近交衰退的遗传基础，长期存在两种假说（Charlesworth & Willis 2009）。**部分显性假说**（partial dominance hypothesis）认为，近交衰退主要来自许多隐性或部分隐性的有害等位基因：它们由突变–选择平衡维持在低频率（Day 034），近交使它们更多地以纯合形式出现。**超显性假说**（overdominance hypothesis）认为，许多位点上存在杂合子优势（Day 026），近交降低杂合度，适合度随之下降。

两种假说的预测不同。按部分显性假说，近交使有害等位基因暴露于选择，长期近交的群体中近交衰退应当减弱（第 3 节）；原则上，在所有位点上都固定了有利等位基因的自交系可以与杂种一样好。按超显性假说，纯合子总是较差，近交衰退无法被清除，任何自交系都不可能达到杂种的水平。

区分二者的一个困难是**假超显性**（pseudo-overdominance）：两个紧密连锁的位点各有一个隐性有害等位基因，且处于互斥相（$Ab/aB$），杂合子掩盖了两个有害等位基因，两种纯合子各表达其中一个；在重组把它们分开之前，这段染色体表现得像一个超显性位点，二者很难区分（Charlesworth & Willis 2009）。分辨率有限的定位研究因此可能把假超显性误认为超显性。

Charlesworth 与 Willis（2009）综合经典遗传学与分子进化的证据，认为近交衰退主要来自许多位点上有害突变的累积效应，少数位点上的超显性可能也有贡献；这是目前的主流观点。单基因的超显性确实存在但很少见，镰状细胞就是一例（Day 026）。Krieger、Lippman 与 Zamir（2010）发现，番茄 *SINGLE FLOWER TRUSS*（*SFT*）功能缺失等位基因的杂合子可使产量提高最多 60%，作者认为这是第一个控制产量的单基因超显性的例子。超显性对作物杂种优势的贡献至今仍有争论。

---

## 3 近交负荷与清除

### 3.1 突变–选择平衡下的近交负荷

设一个位点上三种基因型的适合度为 1、$1 - hs$、$1 - s$，$h$ 为显性度。仿照第 1.2 节可得 $w_F = w_0 - Fpqs(1 - 2h)$，因此 $q$ 很小时，这一位点对近交负荷的贡献约为 $qs(1 - 2h)$。代入 Day 034 的平衡频率，

$$B \approx \frac{u(1 - 2h)}{h} \quad (h > 0), \qquad B \approx \sqrt{us} \quad (h = 0),$$

其中 $u$ 为每个位点每个配子的突变率。部分隐性时，$B$ 只取决于 $u$ 与 $h$，与 $s$ 无关：$u = 10^{-5}$、$h = 0.25$ 时，$s$ 为 0.01 与 0.5 的位点贡献的 $B$ 都约为 $2 \times 10^{-5}$；近乎隐性的致死等位基因（$h = 0.02$）约为 $4.7 \times 10^{-4}$，是前者的 20 多倍（练习 2）。若轻度有害突变的总突变率远高于致死突变，它们合计贡献的近交负荷仍可能超过致死突变。

### 3.2 清除

近交使隐性有害等位基因更多地以纯合形式暴露于选择而更快地被淘汰，近交衰退随之减弱，这称为**清除**（purging）。清除的效率取决于近交额外暴露了多少选择。近乎隐性的致死等位基因在随机交配时几乎只在罕见的纯合子中受到选择，近交使这种选择大大增强；$h = 0.25$ 的轻度有害等位基因主要已经在杂合子中受到选择，纯合子的额外损失 $s(1 - 2h)$ 又很小，近交几乎不能加快它们的清除。在练习 3 的模型中，群体改为完全自交后，致死类的近交负荷 2 代内减半，轻度有害类则需要 23 代。

小群体中还有另一个过程。漂变削弱了对轻度有害等位基因的选择（Day 032），它们可能升到高频率乃至固定，使整个群体的平均适合度下降，这称为**漂变负荷**（drift load）。已固定的等位基因不再造成群体内的近交衰退，因为所有个体都是纯合子；因此近交衰退减弱并不一定意味着群体更健康。与其他群体杂交时，这部分负荷会表现为杂种优势（第 4 节）。

证据与这一图景一致。Husband 与 Schemske（1996）发现，自交物种的近交衰退大多表达在生命周期后期的生长与繁殖阶段（18 种中有 14 种）；他们把早期表达的近交衰退主要归于可被清除的隐性致死等位基因，把后期表达的归于难以清除的弱有害突变。Grossen 等（2020）比较了阿尔卑斯羱羊（*Capra ibex*）与近缘物种的基因组：这一物种曾几近灭绝，经历过约 100 只的瓶颈；与伊比利亚羱羊相比，它的强有害突变明显减少，轻度有害突变则略多，即清除与积累同时发生。Hedrick 与 Garcia-Dorado（2016）指出，清除与遗传拯救都能缓解近交造成的适合度下降，但人为的清除与遗传拯救在短期和中期都有相当的风险，二者都不是万能的。

---

## 4 杂种优势

### 4.1 遗传基础

两个自交系或遗传分化的群体杂交，F1 的均值常常超过双亲的平均值，这称为**杂种优势**（heterosis），也称杂种活力（hybrid vigor）。这一术语由 Shull 于 1914 年提出，是纯粹描述性的（Crow 1998）。设两个亲本群体中 $A$ 的频率分别为 $p_1$ 与 $p_2$，记 $y = p_1 - p_2$，沿用第 1.2 节的基因型值，

$$H_{F_1} = dy^{2}, \qquad H_{F_2} = \frac{dy^{2}}{2},$$

其中 $H_{F_1}$ 与 $H_{F_2}$ 分别为 F1 及其随机交配所得 F2 的均值超出双亲平均值的部分（练习 4）。与近交衰退一样，杂种优势需要方向性显性；它与亲本间等位基因频率差的平方成正比，亲本在显性位点上分化越大，杂种优势越大；F2 中有一半因分离而丧失。二者是同一现象的两面：由同一基础群体得到的完全自交系，均值比基础群体低 $2\sum_i p_i q_i d_i$，随机两系杂交的 F1 平均正好恢复这一数量（练习 4）。按部分显性的解释，不同自交系固定了不同的隐性有害等位基因，F1 中它们相互掩盖；Charlesworth 与 Willis（2009）认为杂种优势与近交衰退一样，主要由隐性有害突变造成。

### 4.2 杂交育种

Shull 在 1908 年报告了玉米自交系的研究：自交使生长势下降，而自交系之间的杂交种恢复了生长势。Crow（1998）把这项工作视为在植物育种中利用杂种优势的开端。杂交玉米随后迅速推广：在美国艾奥瓦州，杂交玉米的种植比例从 1935 年的不足 10% 增至 4 年后的 90% 以上（Crow 1998）。由于 F2 中杂种优势减半且性状分离，农民需要每年购买 F1 种子；育种的重点也因此包括寻找杂交表现最好的自交系组合。

---

## 5 案例研究：佛罗里达美洲狮的遗传拯救

**问题** 佛罗里达美洲狮（*Puma concolor coryi*）孤立地分布在佛罗里达南部。到 1990 年代初，种群只有约 20–25 只成年个体，遗传变异低于其他美洲狮群体，并出现尾部扭结、毛旋、隐睾与心房间隔缺损等与近交相关的性状。引入外来个体能否扭转近交衰退？

**方法** 1995 年，管理者从得克萨斯州引入 8 只雌性美洲狮（*P. c. stanleyana*），以增加遗传多样性、提高种群数量并扭转近交衰退的迹象。Johnson 等（2010）比较了引入前后的种群，以及带有得克萨斯血统的混合个体与原有个体的遗传与适合度指标。

**结果** 种群数量增加到原来的 3 倍，遗传杂合度翻倍，存活与适合度指标改善，与近交相关的性状明显减少（Johnson et al. 2010）。作者同时指出，栖息地的持续丧失、持续的近交、传染病原以及可能的栖息地饱和带来了新的难题。

**意义** 第一，这是杂种优势在保护中的应用，即**遗传拯救**（genetic rescue）：引入的等位基因掩盖了小群体中高频或已固定的隐性有害等位基因，这与部分显性的解释一致。第二，遗传拯救有风险：若来源群体适应于不同的环境，杂交后代可能出现**远交衰退**（outbreeding depression），这与局部适应有关（Day 041）；大量引入还可能淹没本地群体的遗传特征。第三，种群仍然小而孤立，近交会按 $1 - (1 - 1/2N)^{t}$ 重新积累（Day 030），遗传拯救可能需要重复；用纯合片段等基因组度量监测近交（Day 039），可以为这类决策提供依据。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Merrick et al.（2023），*Crop Genetics* 第 7 章：[Inbreeding and Heterosis](https://iastate.pressbooks.pub/cropgenetics/chapter/inbreeding-and-heterosis-2/) | 近交的效应、近交系数、杂种优势及显性与超显性假说，约 25 分钟 |
| 必读 | Coop，*Population and Quantitative Genetics*：[第 11 章 The Interaction of Selection, Mutation, and Migration](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/11%3A_The_Interaction_of_Selection_Mutation_and_Migration) | 突变–选择平衡部分，复习 Day 034 中有害等位基因的平衡频率与负荷，约 15 分钟 |
| 精读 | Grossen et al.（2020）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7035315) | 严重瓶颈中强有害突变被清除、轻度有害突变积累的基因组证据 |
| 选读 | Johnson et al.（2010）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6993177) | 佛罗里达美洲狮遗传拯救的结果 |
| 选读 | Crow（1998）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1460037) | 杂交玉米的起源与杂种优势概念的历史 |
| 选读 | Morton, Crow & Muller（1956）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC528351) | 致死当量概念与估计方法的原始文献 |

---

## 思考与练习

1. **（推导与计算）** (a) 由近交下的基因型频率推导 $M_F = M_0 - 2pqdF$。若 $d = 0$，近交为什么不改变均值？(b) 某动物群体中，近交系数为 0、1/16、1/8、1/4 的后代存活率分别为 0.96、0.90、0.85、0.75。对 $\ln S$ 与 $F$ 做最小二乘回归，估计 $A$、每个配子的致死当量数 $B$ 与每个个体的致死当量数，并预测自交后代（$F = 1/2$）的相对存活率。(c) 若 $B = 1.5$，表亲婚配（$F = 1/16$）与自交所生后代的近交衰退各约为多少？
2. **（推导与计算）** 近交负荷与突变–选择平衡。(a) 设适合度为 1、$1 - hs$、$1 - s$，证明 $w_F = w_0 - Fpqs(1 - 2h)$，并说明 $h = 1/2$ 时为什么没有近交衰退。(b) 由 Day 034 的平衡频率推出 $B \approx u(1 - 2h)/h$ 与 $B \approx \sqrt{us}$。(c) 取 $u = 10^{-5}$，用精确递推求 $(s, h)$ 为 (1, 0)、(1, 0.02)、(0.5, 0.25)、(0.05, 0.25)、(0.01, 0.25) 时的平衡频率与 $qs(1 - 2h)$。(d) 设基因组中有 1000 个致死类位点（$s = 1$、$h = 0.02$）与 5 万个轻度有害类位点（$s = 0.05$、$h = 0.25$），每个位点 $u = 10^{-5}$。两类各贡献多少致死当量？表亲婚配与自交所生后代的近交衰退各约为多少？
3. **（模拟）** 清除。沿用练习 2(d) 的基因组，设群体无限大、各位点独立，原为随机交配并处于平衡，从第 0 代起改为完全自交。(a) 跟踪两类等位基因的频率与 $B_t = nq_t s(1 - 2h)$（$n$ 为该类位点数），各需要多少代降到初始值的一半？平衡时还剩多少？(b) 自交后代相对于异交后代的 $\delta$ 在第 0 代与平衡时各为多少？(c) 群体平均适合度（相对于原来的随机交配群体）如何随时间变化？为什么最终会超过原来的群体？(d) 若群体只有几十个个体，结论会怎样改变？
4. **（推导与计算）** 杂种优势。(a) 证明 $H_{F_1} = dy^{2}$、$H_{F_2} = dy^{2}/2$。(b) 某位点 $a = 1$、$d = 0.5$，两个亲本群体中 $A$ 的频率为 0.9 与 0.3，计算双亲、F1、F2 的均值与杂种优势。(c) 由 $p = 0.5$ 的基础群体得到许多完全自交系，性状由 100 个这样的位点（$a = 1$、$d = 0.5$）决定。计算基础群体与自交系的期望均值，并模拟随机两系杂交，验证 F1 的平均值恢复到基础群体的水平。F1 之间的差异说明了什么？(d) 为什么种植杂交玉米的农民需要每年购买种子？
5. **（文献评论）** (a) 怎样用实验区分部分显性与超显性？假超显性为什么使这一区分困难？Krieger 等（2010）的 *SFT* 结果能否推广为"杂种优势来自超显性"？(b) 用第 3 节的理论解释 Husband 与 Schemske（1996）的发现，并指出这类物种间比较的局限。(c) Grossen 等（2020）的结果对"依靠清除来管理小群体"的设想意味着什么？(d) 佛罗里达美洲狮的遗传拯救取得了成功，是否意味着应当对所有近交的小群体引入外来个体？需要考虑哪些因素？

<details>
<summary>答案要点</summary>

1. (a) $M_F = a(p^{2} + Fpq) + 2pqd(1 - F) - a(q^{2} + Fpq) = a(p - q) + 2pqd - 2pqdF$。$d = 0$ 时 $M_F = a(p - q)$，只取决于等位基因频率，而近交不改变等位基因频率。(b) 回归给出 $A \approx 0.042$、$B \approx 0.98$，每个个体约 1.97 个致死当量；自交后代的相对存活率约为 $e^{-0.98 \times 0.5} \approx 0.61$，即近交衰退约为 0.39（代码验算）。(c) 表亲婚配约为 $1 - e^{-1.5/16} \approx 0.090$，自交约为 $1 - e^{-0.75} \approx 0.53$（代码验算）。
2. (a) $w_F - w_0 = F[pq - 2pq(1 - hs) + pq(1 - s)] = -Fpqs(1 - 2h)$。$h = 1/2$ 时杂合子恰在两种纯合子中间，效应是加性的，近交增加的纯合子损失与减少的杂合子损失恰好抵消。(b) 部分显性时 $q \approx u/(hs)$，$B \approx qs(1 - 2h) = u(1 - 2h)/h$；完全隐性时 $q \approx \sqrt{u/s}$，$B \approx s\sqrt{u/s} = \sqrt{us}$。(c) 平衡频率依次约为 $3.16 \times 10^{-3}$、$4.89 \times 10^{-4}$、$8.00 \times 10^{-5}$、$7.99 \times 10^{-4}$、$3.97 \times 10^{-3}$；$qs(1 - 2h)$ 依次约为 $3.16 \times 10^{-3}$、$4.69 \times 10^{-4}$、$2.00 \times 10^{-5}$、$2.00 \times 10^{-5}$、$1.98 \times 10^{-5}$（代码验算）。后三种情形 $s$ 相差 50 倍，$B$ 却几乎相同。(d) 致死类约 0.47、轻度有害类约 1.00 个致死当量，合计约 1.47；表亲婚配所生后代的近交衰退约为 0.088，自交后代约为 0.52（代码验算）。每个轻度有害类位点的贡献只有致死类的约 1/23，但位点数是后者的 50 倍，合计反而约为后者的两倍。
3. (a) 致死类的 $B_t$ 从 0.469 降到第 1 代的 0.240、第 2 代的 0.127，平衡时只剩约 0.019（初始值的 4%）；轻度有害类第 10 代约为 0.726，第 23 代才降到一半以下，平衡时约为 0.259（初始值的 26%）（代码验算）。(b) 第 0 代约为 0.52（亲本非近交，自交后代 $F = 1/2$）；平衡时约为 0.23，其中致死类只贡献约 0.009，其余来自轻度有害类（代码验算）。平衡时亲本本身高度纯合，自交后代的 $F$ 接近 1，与第 0 代比较的是不同的东西。这两个数值与 Husband 与 Schemske（1996）的平均值接近只是参数选择的巧合，但"清除主要作用于效应大的隐性突变"这一定性格局与他们的解释一致。(c) 自交后代的平均适合度在第 0 代约为原来随机交配群体的 0.48，第 2 代降到约 0.44 的最低点，此后随清除回升，第 23 代超过原来的群体，平衡时约为其 1.65 倍（代码验算）。完全自交时有害突变以纯合形式被淘汰，每次遗传死亡清除两个突变拷贝，负荷约为二倍体基因组突变率 $U$ 的一半，而随机交配时约为 $U$（Day 034）；本例 $U \approx 1.02$，理论比值 $e^{U/2} \approx 1.67$。(d) 在小群体中，对 $N_e s$ 很小的轻度有害等位基因，漂变的作用超过选择（Day 032），它们会随机升高乃至固定而不是被清除，形成漂变负荷；即使致死等位基因被清除，平均适合度也可能持续下降，同时遗传变异的丧失削弱了适应潜力。
4. (a) F1 中 $AA$、$Aa$、$aa$ 的频率为 $p_1p_2$、$p_1q_2 + p_2q_1$、$q_1q_2$，代入基因型值并减去双亲均值的平均，化简得 $dy^{2}$；F2 在等位基因频率 $(p_1 + p_2)/2$ 下处于 Hardy–Weinberg 平衡，同样化简得 $dy^{2}/2$（代码验算）。(b) 双亲均值为 0.89 与 −0.19，平均 0.35；F1 为 0.53，杂种优势 $0.5 \times 0.6^{2} = 0.18$；F2 为 0.44，杂种优势 0.09（代码验算）。(c) 基础群体期望均值为 $100 \times 2 \times 0.25 \times 0.5 = 25$，自交系为 0，近交衰退为 25。模拟 500 个自交系与约 2 万个随机组合：自交系均值约为 −0.6（标准差约 10.1），F1 均值约为 24.4（标准差约 7.6），平均中亲优势约为 25.0，与理论值 25 一致（代码验算）。不同组合的 F1 差异很大，最好的 1% 组合达到 41 以上，这正是育种中筛选杂交组合的依据。(d) F2 的杂种优势减半，而且分离出许多较差的基因型，留种会使产量明显下降。
5. (a) 部分显性预测长期近交并选择的系可以恢复适合度，超显性则预测不能；也可以比较最好的自交系与杂种的表现。精细定位或获得重组个体可以检验：假超显性会分解为两个各自隐性的有害突变，真正的超显性则不会。连锁越紧密、标记越稀疏，二者越难区分。*SFT* 证明单基因超显性确实存在，但它是通过开花素途径改变植株结构而提高产量的特定例子，产量也不等于适合度；一个例子不能说明全基因组的遗传结构。(b) 早期作用的近交衰退可能来自效应大的隐性突变，自交物种中已被清除；后期作用的来自许多效应小、部分隐性的突变，难以清除（练习 3）。局限在于这是相关性证据：物种之间在系统发育、生活史与环境等方面还有许多差异，$\delta$ 的估计依赖测量条件，自交物种的样本也较少；因果关系还可能相反，近交衰退高的物种更不容易演化出自交。(c) 清除只对强有害突变有效，轻度有害突变在小群体中反而会积累，因此不能指望清除使小群体自行恢复；人为近交以求清除的风险很大（Hedrick & Garcia-Dorado 2016），维持足够的群体大小与基因流更为重要。(d) 不一定。需要先测量近交与近交衰退（Day 039），评估来源群体在遗传与生态上的相似性及远交衰退的风险，控制引入的数量以免淹没本地群体的遗传特征，并考虑疾病传播、分类与法律地位。若群体仍然小而孤立、栖息地问题不解决，遗传拯救只能赢得时间，长期还需要恢复栖息地与群体之间的连通。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 近交衰退 | inbreeding depression | 近交后代某一性状（尤其是适合度组分）的均值低于非近交后代的现象；需要显性，且各位点的显性主要朝同一方向 |
| 方向性显性 | directional dominance | 多个位点的显性偏差主要朝同一方向，即提高性状值的等位基因倾向于显性；是近交衰退与杂种优势的前提 |
| 近交负荷 | inbreeding load (B) | 适合度或存活率的对数随近交系数下降的斜率，以每个配子携带的致死当量数表示 |
| 致死当量 | lethal equivalent | 一组有害等位基因，若全部处于纯合状态平均造成一次死亡，例如一个致死等位基因，或两个各使死亡概率为 1/2 的等位基因 |
| 部分显性假说 | partial dominance hypothesis | 认为近交衰退主要来自许多由突变–选择平衡维持的隐性或部分隐性有害等位基因在纯合子中的表达 |
| 超显性假说 | overdominance hypothesis | 认为近交衰退主要来自许多位点上杂合子优势的丧失 |
| 假超显性 | pseudo-overdominance | 两个紧密连锁、处于互斥相的隐性有害等位基因使一段染色体表现得像一个超显性位点的现象 |
| 清除 | purging | 近交使隐性有害等位基因更多地以纯合形式暴露于选择而被淘汰，从而降低近交衰退；对强有害突变有效，对轻度有害、部分隐性的突变效率很低 |
| 漂变负荷 | drift load | 小群体中漂变使轻度有害等位基因频率升高乃至固定而造成的平均适合度下降；已固定的负荷不表现为群体内的近交衰退 |
| 杂种优势 | heterosis (hybrid vigor) | 两个自交系或遗传分化群体杂交所得 F1 的均值超过双亲平均值（或较优亲本）的现象 |
| 遗传拯救 | genetic rescue | 向小而近交的群体引入其他群体的个体或基因，以降低近交衰退、提高适合度与种群增长 |
| 远交衰退 | outbreeding depression | 遗传分化群体之间杂交的后代适合度下降的现象，可能源于局部适应的丧失或共适应的基因组合被重组打破 |

---

## 参考文献

- Charlesworth, D., & Charlesworth, B. (1987). Inbreeding depression and its evolutionary consequences. *Annual Review of Ecology and Systematics, 18*, 237–268.（DOI 未核实）
- Charlesworth, D., & Willis, J. H. (2009). The genetics of inbreeding depression. *Nature Reviews Genetics, 10*(11), 783–796. https://doi.org/10.1038/nrg2664
- Crow, J. F. (1998). 90 years ago: The beginning of hybrid maize. *Genetics, 148*(3), 923–928. https://doi.org/10.1093/genetics/148.3.923 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1460037)］
- Grossen, C., Guillaume, F., Keller, L. F., & Croll, D. (2020). Purging of highly deleterious mutations through severe bottlenecks in Alpine ibex. *Nature Communications, 11*, 1001. https://doi.org/10.1038/s41467-020-14803-1 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7035315)］
- Hedrick, P. W., & Garcia-Dorado, A. (2016). Understanding inbreeding depression, purging, and genetic rescue. *Trends in Ecology & Evolution, 31*(12), 940–952. https://doi.org/10.1016/j.tree.2016.09.005
- Husband, B. C., & Schemske, D. W. (1996). Evolution of the magnitude and timing of inbreeding depression in plants. *Evolution, 50*(1), 54–70. https://doi.org/10.1111/j.1558-5646.1996.tb04472.x
- Johnson, W. E., Onorato, D. P., Roelke, M. E., Land, E. D., Cunningham, M., Belden, R. C., McBride, R., Jansen, D., Lotz, M., Shindle, D., Howard, J., Wildt, D. E., Penfold, L. M., Hostetler, J. A., Oli, M. K., & O'Brien, S. J. (2010). Genetic restoration of the Florida panther. *Science, 329*(5999), 1641–1645. https://doi.org/10.1126/science.1192891 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6993177)］
- Krieger, U., Lippman, Z. B., & Zamir, D. (2010). The flowering gene *SINGLE FLOWER TRUSS* drives heterosis for yield in tomato. *Nature Genetics, 42*(5), 459–463. https://doi.org/10.1038/ng.550
- Morton, N. E., Crow, J. F., & Muller, H. J. (1956). An estimate of the mutational damage in man from data on consanguineous marriages. *Proceedings of the National Academy of Sciences of the United States of America, 42*(11), 855–863. https://doi.org/10.1073/pnas.42.11.855 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC528351)］

**网络资源**（访问日期 2026-12-12）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 11 The interaction of selection, mutation, and migration. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/11%3A_The_Interaction_of_Selection_Mutation_and_Migration
- Merrick, L., Edwards, J., Lübberstedt, T., Campbell, A., Muenchrath, D., Fei, S.-Z., & Beavis, W. (2023). Chapter 7: Inbreeding and heterosis. In W. Suza & K. Lamkey (Eds.), *Crop genetics*. Iowa State University Digital Press. https://iastate.pressbooks.pub/cropgenetics/chapter/inbreeding-and-heterosis-2/

---

**上一讲** [Day 039 · 近交与亲缘：IBD、亲缘系数与 ROH](day039-inbreeding-kinship-ibd-roh.md) ｜ **下一讲** [Day 041 · 迁移–选择平衡与局部适应](day041-migration-selection-local-adaptation.md)
