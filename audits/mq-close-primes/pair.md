# 近素数对的局部整性、负平移与交叉内积

2026 年 12 月 17 日。项目内 AI 辅助推导与核查。[主稿](../../research/open-directions/mq-close-primes.md) · [有限核验程序](../../verification/mq-close-primes/pair.py) · [记录](../../verification/mq-close-primes/pair.json)。本篇证明单轮列合并的充分条件。整环上的唯一矩阵输入、选取无穷多个块和整棵树的转移另行处理。尚未外部同行评审或形式化验证。

## 1. 结论与可检验的参数

令 $p<q$ 为同余模四的两个奇素数，$w=pq$，$g=q-p$。记
$$
 \xi=g/4,\qquad h=(p+q)/2,\qquad r=\sqrt w,\qquad
 \theta=(h+\sqrt w)/2,\qquad \theta_\pm=(h\pm r)/2 ,
$$
其中 $r$ 指正实值。$h$ 是奇数，$\xi$ 是正整数。由 $h^2-w=4\xi^2$ 有 $\theta^2=h\theta-\xi^2$，故 $\theta$ 是整元。令 $\Omega$ 为全部正整数平方根的合成域，$E$ 为其内不含 $p,q$ 的素根生成的子域，即
$$
                 E=\mathbb Q(\sqrt l\mid l\text{ 素数},\ l\ne p,q).
$$
用 $V^2=V\cdot V$ 记列的平方范数，实嵌入后的欧氏范数记为 $\|V\|$。

给定等长的两列 $X,Z\in\mathcal O_E^d$，两列平方范数在每个嵌入下都不超过 $N\ge1$。令 $k=-K$ 为负整数，合并为
$$
                             Y=X+(\theta-K)Z .
$$
下列条件足够。
$$
 \begin{gathered}
 K>N,\qquad \theta_-\le K<\theta_+,\\
 2\sqrt N\left(\frac1{\sqrt p}+\frac{K+\xi}{\sqrt q}\right)<1,\qquad
 2N\left(1+K+\frac{2\theta_-}{r}\right)^2<\xi^2 .
 \end{gathered}                                                   \tag{1}
$$
任意有限行数的列 $Y'\in\mathcal O_\Omega^{d'}$ 若满足 $Y'^2=Y^2$，则必有
$$
 \begin{gathered}
       Y'=X'+(\theta-K)Z',\qquad X',Z'\in\mathcal O_E^{d'},\\
              \operatorname{Gram}(X',Z')=\operatorname{Gram}(X,Z).
 \end{gathered}                                                   \tag{2}
$$
分解由 $Y'$ 唯一决定，行数 $d'$ 无须预先有界。下面还会核对 $K=N$ 的边界。

较简洁的一组充分条件为
$$
          K>N,\qquad p>4N(1+K+\xi)^2,\qquad \xi^2>2N(K+2)^2 .     \tag{3}
$$
事实上
$$
 \theta_+=\frac{(\sqrt p+\sqrt q)^2}{4}>p,\qquad
               0<\theta_-=\xi^2/\theta_+<\xi^2/p<1 ,
$$
且 $2\theta_-/r<1$。于是 (3) 蕴含 (1)。对固定有限个 $K>N$，若 $g\to\infty$ 且 $g=o(\sqrt p)$，(3) 最终同时成立。这里先固定列界和平移，再取足够晚的素数对。

## 2. 四个系数和二处的约束

在 $p$ 和 $q$ 处，$E$ 的每个有限子域都不分歧。确实，在这些奇素位只合成了单位的平方根，逐次所取二次多项式的判别式是单位。归一赋值使有理素数自身赋值为一，则 $E$ 中这些赋值均为整数。因而 $p,q,pq$ 在 $E$ 中均非平方，有独立翻号 $\sigma_p,\sigma_q$，各自只改变相应素根的符号。论证涉及的元素可随时放在一个有限子域及其有限扩张内。

唯一地写
$$
                       Y'=A+B\sqrt w+c\sqrt p+d\sqrt q
$$
其中四列的条目在 $E$。四个翻号像按特征带符号求和，得到 $4A,4B\sqrt w,4c\sqrt p,4d\sqrt q$ 各整。除去根式时，只会在相应奇素位损失半步，系数又在不分歧域内，所以 $4A,4B,4c,4d$ 都整。

还有更强的
$$
                           2(c-d)\in\mathcal O_E^{d'}.            \tag{4}
$$
因为 $(\sqrt p+\sqrt q)/2$ 的平方是整元 $\theta$，它本身也整。于是
$$
   2(c-d)\sqrt p=Y'-\sigma_p\sigma_qY'-
                         4d\,\frac{\sqrt p+\sqrt q}{2}
$$
整，除去 $\sqrt p$ 后仍整。这里对两个素数都余三的情形同样成立。不能将理由改为每个 $(1+\sqrt p)/2$ 都整。

## 3. 由两支界强迫 $c=d$

固定 $E$ 的任一实嵌入，向上取四个翻号像。写 $u=\sqrt p,v=\sqrt q$ 为正实值。同号两支、异号两支的竞争列欧氏范数分别至多
$$
                M_+=\sqrt N(1+\theta_+-K),\qquad
                M_-=\sqrt N(1+K-\theta_-).
$$
对应两支的半和与半差各有相同上界。特别有
$$
             \|cu+dv\|\le M_+,\qquad \|cu-dv\|\le M_- .
$$
由 $v>u$ 和 $uv=r$，
$$
 \begin{aligned}
  2\|c-d\|&\le\frac{(v-u)M_++(v+u)M_-}{uv}\\
           &=2\sqrt N\left(\frac1u+\frac{K+\xi}{v}\right).
 \end{aligned}                                                   \tag{5}
$$
代入 $\theta_\pm=(v\pm u)^2/4$ 即得第二行。由 (1)、(4)，整列 $2(c-d)$ 在所有共轭下逐项绝对值小于一，故为零。只用每行的实界而不顾其余共轭，不能推出这一结论。

## 4. 先恢复平方范数，再消去最后的分量

记
$$
                U=A-hB,\qquad V=2B,\qquad C=c=d,\qquad S=X-KZ .
$$
于是 $Y'=U+\theta V+(\sqrt p+\sqrt q)C$。由同时翻号下 $Y'^2$ 不变，得 $(U+\theta V)\cdot C=0$。由于 $1,\theta$ 在 $E$ 上线性无关，
$$
                         U\cdot C=V\cdot C=0 .                    \tag{6}
$$
比较 $Y'^2=Y^2$ 在 $1,\theta$ 下的系数，使用 $(\sqrt p+\sqrt q)^2=4\theta$，得到
$$
 \begin{aligned}
 U^2-\xi^2 V^2&=S^2-\xi^2 Z^2,\\
 2U\cdot V+h V^2+4C^2&=2S\cdot Z+h Z^2.
 \end{aligned}                                                   \tag{7}
$$

**分母次序。** 在任何系数比较前已有 $2V=4B$ 整，故 $4V^2$ 无条件整。还可用 (6) 证明 $2V^2$ 整。令
$$
                      F=2C+\sqrt q\,V .
$$
由 $\sqrt p\,F=Y'-\sigma_pY'$，在二处 $F$ 整。其余处由已知的二幂分母，$F$ 也整。由 (6) 得 $(2V)\cdot F=2\sqrt q\,V^2$ 整，故 $2V^2$ 在二处整，其他素位已无分母。一般不能把 $V^2$ 本身预设为整。例如 $p,q$ 均余一时，取两行 $(1+\sqrt p)(1+\sqrt q)/4$ 及其同时翻号像，满足 (6)，但 $V^2=4C^2=1/2$。此例只用于核查中间推论，未指定相同平方范数的输入。

**常数项。** 同号两支的半和为 $U+\theta_+V$，异号两支的半和为 $U+\theta_-V$。故
$$
 \begin{aligned}
 \|V\|&\le(M_++M_-)/r=\sqrt N(1+2/r),\\
 \|U\|&\le M_-+\theta_-\|V\|
             \le\sqrt N(1+K+2\theta_-/r).
 \end{aligned}
$$
同一嵌入下 $U^2,S^2$ 都落在 $[0,N(1+K+2\theta_-/r)^2]$ 内。由 (7) 第一式，
$$
      \left|2(V^2-Z^2)\right|
         \le\frac{2N(1+K+2\theta_-/r)^2}{\xi^2}<1 .
$$
左侧绝对值内的数为整元，界对每个共轭成立，故 $V^2=Z^2$，进而 $U^2=S^2$。若只用无条件的 $4V^2$ 整性，把 (1) 最后一式中的 $2N$ 换成 $4N$ 也足够。

**负平移。** 此时由 $F^2=4C^2+qV^2$ 才得到 $4C^2$ 整。由 (7) 第二式，
$$
     U\cdot V=S\cdot Z-2C^2,\qquad
                   (U+KV)^2=X^2-4K C^2.                         \tag{8}
$$
所以 $4C^2$ 的每个共轭在 $[0,N/K]$ 中。$K>N$ 给出 $C=0$。实际上 $K=N$ 也可用。若此时 $C\ne0$，范数迫使 $4C^2=1$，继而 $U+KV=0$。代回 (8) 的第一式得到 $X\cdot Z=1/2$，与整性矛盾。

**恢复整列。** 现在 $Y'=U+\theta V$，且 $V=(Y'-\sigma_pY')/\sqrt w$。在二处 $\sqrt w$ 为单位，其他素位用 $2V$ 整，故 $V$ 整，继而 $U$ 整。令 $Z'=V,\ X'=U+KV$，由 (7)、(8) 得 (2)。这一步在消去 $C$ 后才逐项恢复整性。

上面使用了负号和足够大的 $\xi$。例如 $X=0,Z=(1)$，若 $K\ge\xi$ 且 $h>2K$，恒等式
$$
             (\theta-K)^2=(K^2-\xi^2)
                    +(h-2K)\left((\sqrt p+\sqrt q)/2\right)^2
$$
可通过重复平方项构造额外表示。取 $K=\xi$ 时后一项的系数是 $p$。这说明不能把任意大的负平移不加限制地用到固定间距。

## 5. 不同列对的混合项

在同一轮使用同一 $p,q$，给每一对选满足 (1) 的 $K_i$。若合并后的各列内积全部相同，可先逐对按 (2) 恢复。对 $i\ne j$，再记 $\alpha,\beta,\gamma,\delta$ 为竞争者和原列之间 $X_iX_j,Z_iX_j,X_iZ_j,Z_iZ_j$ 四个内积之差。这些量均为 $E$ 内整元，由柯西不等式，每个共轭的绝对值至多 $2N$。比较 $1,\theta$ 两项给出
$$
 \begin{aligned}
 \alpha-K_i\beta-K_j\gamma+(K_iK_j-\xi^2)\delta&=0,\\
 \beta+\gamma+(h-K_i-K_j)\delta&=0 .
 \end{aligned}                                                   \tag{9}
$$
若 $h-K_i-K_j>4N$，由第二式及整元范数得 $\delta=0$，故 $\gamma=-\beta$。第一式成为 $\alpha=(K_i-K_j)\beta$。若 $|K_i-K_j|>2N$，同理 $\beta=0$，所有变化为零。这两个条件对给定有限列对都可预先满足。先以大于 $2N$ 的步长选固定整数 $K_i>N$，最后令 $p$ 足够大，使 $h$ 的界及 (3) 成立。各行子集均沿用同一上界。

## 6. 有限核验及其限制

[程序](../../verification/mq-close-primes/pair.py)用 Python 3.10 以上标准库计算。无参数重建[记录](../../verification/mq-close-primes/pair.json)，加上 `--check` 按字节复核，记录脚本原始字节的 SHA-256。

* 在 $(5,13),(3,7),(7,19),(13,17)$ 四组素数下，对 $4Y'$ 的四个有理根式系数各取从 $-3$ 到 $4$ 的整数，逐个用四次特征多项式检验整性。每组 4096 点，共有 640 个整元。程序先取翻 $\sqrt p$ 的二次范数，再对 $\sqrt q$ 取二次范数，得到 $4Y'$ 的特征多项式。它的第 $i$ 个非首项系数应被 $4^i$ 整除，由此判定 $Y'$ 整。
* 其中 192 个元素满足 $c=d$，各与同时翻号像组成两行，64 组的 $V^2$ 恰有分母二。程序核查两行展开、$2V^2$ 整及 $V^2$ 整时 $4C^2$ 整。对四种平移合计核对 768 个保留常数项差和线性项差的逆平移等式。没有把这些行认作真实的竞争表示。
* 另取 $N=1,2,6$，各用两种模四余类生成一对满足 (3) 的素数，用试除法核验素性。每对验三个平移，共 18 组，计算 (5) 的根式恒等式和 (3) 所需整数界。在 4,386 组有界整数 $(\beta,\delta)$ 上用 (9) 解出其余两个量，核对没有非零的有界整数解。若 $|K_i-K_j|=2N$，纯标量界允许 $(\alpha,\beta,\gamma,\delta)=(-2N,1,-1,0)$，这里 $K_j>K_i$。这只是方程边界，未证明相应列存在。

这些检查没有遍历 $\Omega$ 上的所有系数域、行数或竞争列。它们与前述依靠所有共轭和整元范数的证明分开。
