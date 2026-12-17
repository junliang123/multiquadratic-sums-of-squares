# 复用素数比值趋于无穷即足够

2026 年 12 月 17 日。项目内 AI 辅助研究稿。[英文稿第 3 节](../../papers/mq-private-descent/main.tex) · [全局降层引理](mq-private-descent.md) · [非单调例](mq-private-examples.md) · [复审](../../audits/mq-private-descent/review.md) · [八层核验](../../verification/mq-private-descent/limit.py)

## 1. 问题与结论

设 $K=\mathbb Q(\sqrt{w_i}:i\ge1)$ 为无限实多二次域，$w_i$ 为正平方自由数。令 $Q_0=C_0=1$，
$$
\begin{gathered}
 P_i=w_i/\gcd(w_i,Q_{i-1}),\qquad Q_i=Q_{i-1}P_i,\qquad
 H_i=\prod_{\substack{p\mid P_i\\\exists j>i:\ p\mid w_j}}p,
 \qquad C_i=C_{i-1}H_i,\\
 J_i=P_i/H_i,\qquad A_i=w_i/J_i,\qquad
 \Phi_i=P_i/C_i=J_i/C_{i-1}.
\end{gathered}
$$
也就是说，$C_i$ 是截至该层已见的、在整列中至少出现两次的素数积。$J_i$ 是只在第 $i$ 字出现的私有素数积。

**定理二。** 只要
$$
                         \boxed{\Phi_i\longrightarrow\infty ,}
\tag{1}
$$
就有[私有素数稿定理一](mq-private-descent.md)中 $m=D/2$ 的全部结论。给定有限指数子域 $K_*\subseteq K$ 和全实代数域 $B$，仍要求 $B$ 的每个有限子域在塔的奇支撑素数处不分歧。每个充分大的二幂 $D$ 有无穷多个可选的 $D$ 次域 $F\subseteq K_*$，每个这样的 $F$ 中有 $n\gg D^2/\log^2D$ 个整元。它们的每个子集平方和在 $\mathcal O_{BK}$ 上只有原表示，允许变号、换序和零项，最短长度等于子集大小。各子集和的迹互异，一切非空差积完全正规。定量输入仍是[原矩阵稿](mq-exact-length.md)第 1 节，尚待独立同行评审与形式化验证。

[原复用稿](mq-reused-primes.md)要求附加的双分母界，[后续补稿](mq-reuse-split.md)给出另两种充分条件。这里将三项附加条件一并去掉。允许 $\Phi_i$ 任意反复下降，只须其尾部最小值趋于无穷。[例子稿](mq-private-examples.md)第 3 节说明，满足 (1) 的展示即使允许纯重排，也可能始终不满足这三条附加条件中的任何一条。

## 2. 按私有部分与累计复用部分的比值分类

仍用固定前缀修正以后各字为奇、模四余一且根式属于 $K_*$。后面的 $P_i,H_i,J_i$ 不变，$C_i$ 只乘一个固定因子。修正后设
$$
             \Psi_i=\frac{J_i}{C_i}=\frac{\Phi_i}{H_i},
             \qquad \phi_l=\min_{k\ge l}\Phi_k .
$$
因 (1)，$\phi_l$ 存在并趋于无穷。

* 若 $\Psi_i\to\infty$，因 $A_i\mid C_i$，有 $J_i/A_i\ge\Psi_i$。此时用[全局降层](mq-private-descent.md)，先控制第二列的全部实像并将它降回固定前缀，随后才恢复平方范数。
* 否则存在常数 $L\ge1$ 和无穷集 $\mathcal I$，在其上 $\Psi_i\le L$。因 $\Phi_i\to\infty$，沿此集有 $H_i\to\infty$。**下文的伙伴层和主层都从同一个 $\mathcal I$ 选择。** 这样可以要求两字在任意给定前缀上同投影，且无需要求其中任何一个是后缀极小层。

## 3. 每个间隔真正需要的条件

现在改用[配对稿的局部类型](mq-balanced-gaps.md)。在 $E_l=B(\sqrt{w_j}:j\le l)$ 中，列的 $S$ 型要求 $M_l(S)x^2$ 对各条目整，其中 $M_l(S)=\gcd(S,Q_l)$，$S$ 为任意奇平方自由数。$H$ 是最大绝对共轭，$H_{\rm geo}$ 是归一化绝对范数。对所有行子集规定的每个平方列范数 $g$ 保持
$$
 H(g)\le Q_l^3,\qquad 4M_l(S)H_{\rm geo}(g)<C_l\phi_l .
\tag{2}
$$
右端不超过 $P_l$。对从 $l$ 到下一主层 $i$ 的两个输入，只需验证
$$
 4M_l(S)H_{\rm geo}(g)\prod_{l<v\le k}\gcd(S,P_v)<P_k
                         \qquad(l<k<i).
\tag{3}
$$
事实上若竞争列的最小定义层为 $k$，取末层翻号 $\tau$，用规定输入保证 $M_{k-1}(S)g$ 整。竞争列 $X$ 的差列 $Z=X-\tau X$ 非零。由和列的旧类型，
$$
 M_{k-1}(S)Z\cdot Z=M_{k-1}(S)(4g-(X+\tau X)\cdot(X+\tau X))
$$
为非零整元，被 $P_k/\gcd(S,P_k)$ 整除。逐嵌入上界取几何平均即与 (3) 矛盾。尤其当每个间隔投影整除 $H_v$ 时，(3) 左边严格小于 $\phi_l C_k\le P_k$。

设 $D=2^b$。按私有素数稿第 3 节将输入矩阵统一幺模换列。起点 $r$ 取到足够晚即可满足 $Q_r\ge100D$ 和整类型下的 (2)。依次取 $b-1$ 个主层。记上次下标为 $l$，初次为 $r$，置 $q=Q_l$。在 $\mathcal I$ 上先按 $Q_l$ 的投影取无穷同色类，从中先选 $s>l$ 使 $\phi_s>Lq$，然后选 $i>s$ 充分大。主字取
$$
                           d_i=w_s\oplus w_i .
$$
它避开 $Q_l$，含有 $J_s$。故所有主字两两互素。

将每次的 $J_s$ 相乘得 $\Lambda$，后面将用辅助字整化。按剩余主层子集 $U$ 标记列，类型为 $S(U)=\Lambda\oplus\bigoplus_{j\in U}d_j$。初始每列都是整类型，无须复制。合并 $U,U\cup\{i\}$，其中 $U$ 只含在 $i$ 以上的主层。

* 第一列在间隔中只用 $J_s$，在 $k<s$ 时直接用 (2)。对所有 $s\le k<i$，
  $$
  4M_l(S)H_{\rm geo}(g)J_s<P_l J_s\le qL C_s<\phi_s C_k\le P_k .
  $$
  这里关键是 $J_s\le L C_s$，没有用 $P_k\ge P_s$。
* 第二列在间隔里用 $d_i$ 去掉 $J_s$ 的部分。$v<s$ 时来自两个严格后字，$v=s$ 时私有素数已去掉，$v>s$ 时只来自 $w_i$。因此各处投影均整除 $H_v$。

两边都得到 (3)。

## 4. 把主层归纳量除以 $C_i$

写 $P=P_i,\ Q=Q_{i-1},\ W=d_i/P$，
$$
           a=M_{i-1}(S),\quad c=M_{i-1}(S\oplus d_i).
$$
由间隔选择，
$$
         \gcd(S,P)=1,\quad a\le q J_s,\quad
         c\le q C_{i-1},\quad ac\le q^2 Q_s C_{i-1}.
\tag{4}
$$
用[前稿第 2 节的合并](../../papers/mq-balanced-gaps/main.tex)。斜率 $t=\sqrt{d_i}/\gcd(a,W)$ 满足 $t^2=Pc/a$，输入平方范数界取 $q^3$，平移误差界 $q^6$。恢复第二列需要
$$
            4q^9\big(\sqrt{ac/P}+q^6a/P\big)<1 .
$$
由于 $P/C_{i-1}=\Phi_i H_i\to\infty$，在 $q,Q_s$ 已定后可由 (4) 达到。用两支比较恢复第二列平方范数，由 (3) 降层后清分母，再恢复第一列、降层并比较所有混合内积。这里的恢复次序与第 2 节第一种情形不同。

在选定 $s$ 后令 $Q\ge q^{1000}$。对输出平方范数 $g'$ 有
$$
 \begin{aligned}
 H(g')&\le2q^3(q^{12}+PQ)\le Q_i^3,\\
 \frac{4a H_{\rm geo}(g')}{C_i}
 &\le4q^{15}\frac{a+\sqrt{Pac}}{C_i}\\
 &\le4q^{15}\big(qQ_s+q\sqrt{Q_s L}\big).
 \end{aligned}
\tag{5}
$$
最关键的等式为
$$
               \frac{P_i C_{i-1}}{C_i^2}=\frac{\Phi_i}{H_i}=\Psi_i .
$$
所以 (5) 的右端在 $s$ 选好后是常数，与 $i$ 无关。取同色类中足够晚的 $i$，就能让 $\phi_i$ 严格大于这个常数。这建立了下一主层的 (2)，没有要求 $\Phi_i=\phi_i$。

## 5. 最后一次整化

最后主层 $l$ 留下 $\Lambda$ 型的 $X$，记 $q=Q_l,\ g=X\cdot X$。现在才用满足 $\phi_j=\Phi_j$ 的无穷下标集。选 $l<t<u$，两字在 $Q_l$ 上同投影，先定 $t$ 再使 $u$ 任意大。令
$$
 P=P_u,\quad R=Q_t,\qquad
 PW=w_t\oplus w_u\oplus\bigoplus_{i\ {\rm 主层}}d_i .
$$
有 $\Lambda\mid W,\ W\le R C_{u-1}$。令 $\sqrt{P/W}>100q^4R$，在 $c\equiv\Lambda\bmod 2R$ 中取最接近 $\sqrt{PW}$ 的整数。于是 $c$ 为正奇数且 $|c^2-PW|\le3R\sqrt{PW}$。

按[辅助乘子证明](mq-reuse-split.md)第 5 节，$Y=(c+\sqrt{PW})X/2$ 整。由 $4H_{\rm geo}(Y\cdot Y)=|c^2-PW|H_{\rm geo}(g)<P_u$ 且更高层 $P_v\ge P_u$，上面不再有新表示。竞争者在 $u$ 层的和列与归一化差列记为 $Z,V$。与原表示比较得到
$$
 Z\cdot V=cg,\qquad Z\cdot Z+PW V\cdot V=(c^2+PW)g .
$$
由两列 Gram 行列式，$W(V\cdot V-g)$ 是高度至多 $3Rq^3\sqrt{W/P}<1$ 的整元。故 $V\cdot V=g$，$Z=cV$。此时 $V$ 具有 $\gcd(c,W)$ 型，截至 $t$ 正是 $\Lambda$，在 $t$ 以后均为复用素数。用 (2)、(3) 从 $l$ 控制整个间隔即可降层，不要求最后主层本身取到后缀极小值。

所选根式恰为 $b-1$ 个主字和一个辅助字，均有新素数。故得到的 $F$ 次数恰为 $D$。其余逐行数逆射、同号 Gram 差、完全正规性与不同子域的推理见[私有素数稿第 4 节](mq-private-descent.md)。证毕。

[脚本](../../verification/mq-private-descent/limit.py)与[记录](../../verification/mq-private-descent/limit.json)在实际素数块上检验伙伴和主层均非后缀极小层的情形。有限算例不能证明 (1) 的无限族结论。
