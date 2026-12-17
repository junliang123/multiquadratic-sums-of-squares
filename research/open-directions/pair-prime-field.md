# 由两个不同素数乘积的平方根生成的域

令 $`E=\mathbb Q(\sqrt p:p\text{ 为素数})`$，
$`K=\mathbb Q(\sqrt{pq}:p,q\text{ 为不同素数})`$。对任意 $`n\ge1`$，下面构造
$`\alpha_n\in\mathcal O_K`$，使其在 $`\mathcal O_K`$ 中的平方长度恰好为 $`n`$。
因此 $`P(\mathcal O_K)=\infty`$。

Daans、Gajović、Man、Yatsyna 在《Pythagoras numbers for infinite algebraic fields》的 Remark 3.4 中明确列出这个域，
指出原文的证明方法无法处理；其第 4 节对任意无限实多二次域提出更广的猜想。以下推导使用其 Lemma 3.1
及 Lemma 3.2 的归纳办法，改变被表示的元素，再用一个代数整数单位把每个平方项转入 $`K`$。
截至 2026-12-02，以论文标题、作者、multiquadratic、prime pairs、pq 与 Pythagoras number
为关键词的公开检索中，未找到直接给出此例结论的后续论文。此为有范围的文献核查；下文为项目内部数学推导。
[期刊原文，§3.1 与 §4](https://link.springer.com/article/10.1007/s13163-026-00562-y) ·
[作者预印本](https://arxiv.org/abs/2502.11222)

## 将平方项放入目标域

逐一选取素数 $`p_i\equiv1\pmod4`$，避开 $`5,13,17`$，并要求
$$
 p_j>2\Bigl(5+\sum_{i<j}(5+p_i)\Bigr).
$$
由于模四余一的素数无穷多，每一步都有选择。令
$$
 t_i=\frac{\sqrt5+\sqrt{p_i}}2,\qquad
 u=\frac{\sqrt{17}+\sqrt{13}}2,\qquad
 S_n=\sum_{i=1}^nt_i^2,\qquad \alpha_n=u^2 S_n.
$$
这几个半和都是代数整数，因为每个被开方素数 $`q\equiv1\pmod4`$，
而 $`(1+\sqrt q)/2`$ 是代数整数。同理 $`(\sqrt{17}-\sqrt{13})/2`$ 也是代数整数，
它与 $`u`$ 的乘积为一。特别地 $`u\in\mathcal O_E^\times`$。
每个 $`ut_i`$ 展开为四个两两相异素数乘积的正平方根之和除以四，故落在 $`K`$，
同时在 $`\mathcal O_E`$ 中，因而在 $`\mathcal O_K`$ 中。
现在 $`\alpha_n=\sum(ut_i)^2`$ 给出所需的上界。

## 在整个实多二次域中排除较短表示

我们证明 $`S_n`$ 在 $`\mathcal O_E`$ 中的长度为 $`n`$。设有任一表示
$`S_n=\sum_{j=1}^m x_j^2`$。选取由有限多个素数平方根生成的域 $`L\subset E`$，
容纳该表示和 $`\sqrt5,\sqrt{p_1},\ldots,\sqrt{p_n}`$。
把 $`p=p_n`$ 从生成素数中删除得到 $`M`$。于是 $`L=M(\sqrt p)`$，
$`p`$ 在 $`M`$ 中不分歧。由原文 Lemma 3.1（或互素判别式的整基乘积），可唯一写
$$
 x_j=a_j+b_j(1+\sqrt p)/2,\qquad a_j,b_j\in\mathcal O_M.
$$
令 $`T(x)=\operatorname{Tr}_{L/\mathbb Q}(x)/[L:\mathbb Q]`$。在更大的有限域计算同一元素，
该归一化迹不变。由于不同素数平方根的乘积迹为零，有
$$
 T(S_n)=\tfrac14\sum_{i\le n}(5+p_i)<\tfrac{3p}{8}.
$$
由两共轭求和，$`T(x_j^2)=T((a_j+b_j/2)^2)+(p/4)T(b_j^2)`$。
原文 Lemma 3.1(2) 保证：若 $`b_j\ne0`$，此迹至少为 $`p/4`$；若 $`b_j\notin\{0,1,-1\}`$，
至少为 $`3p/8`$（后一界使用 Siegel 关于全正代数整数的迹下界）。各平方的迹非负。
因此至多一个 $`b_j\ne0`$，且它等于 $`\pm1`$。又 $`S_n`$ 相对 $`M`$ 的 $`\sqrt p`$
系数为 $`\sqrt5/2\ne0`$，故恰有一个。调整这一个平方根的符号，使 $`b_j=1`$。
比较两边的 $`\sqrt p`$ 系数得 $`a_j+1/2=\sqrt5/2`$，即 $`x_j=t_n`$。
删去这一平方得到 $`S_{n-1}`$ 的 $`m-1`$ 平方表示。自 $`S_0=0`$ 归纳便得 $`m\ge n`$。

若 $`\alpha_n`$ 在 $`\mathcal O_K`$ 有少于 $`n`$ 项的平方表示，以单位 $`u^{-1}`$
乘每个平方根即给出 $`S_n`$ 在 $`\mathcal O_E`$ 的同样短的表示。因此所构造元素的长度恰好为 $`n`$。
证明适用于每个 $`n`$，且允许候选表示使用任意多其他素数的平方根。

例如满足条件的一组起始素数是 $`29,89,269,821,2473,7433,22349,67021`$。
相应 $`4T(S_n)`$ 的前八项为 $`34,128,402,1228,3706,11144,33498,100524`$。
这些整数用于核对迹预算；任意长度的结论来自上面的归纳。
