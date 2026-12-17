# 两支恢复的拼接与间隔反例

2026 年 12 月 17 日。项目内 AI 辅助独立复核及精确计算，待外部同行评审和形式化验证。[原有的可用位置定义](../../research/open-directions/mq-density-blocks.md) · [局部整性](../mq-density-blocks/lattice.md) · [核验程序](../../verification/mq-hereditary/glue.py) · [记录](../../verification/mq-hereditary/glue.json)

## 1. 要恢复的是哪两列

记 $\Omega=\mathbb Q(\sqrt d\mid d\in\mathbb Z_{>0})$，$L_D$ 由不整除 $D$ 的所有素数平方根生成，$L_1=\Omega$。对模四余一的平方自由整数 $D>1$，$m_D$ 是严格小于 $\sqrt D$ 的最大奇数。把旧稿的偏移 $K_D\ge0$ 写成奇数 $u=m_D-2K_D$。称 $u$ 对输入界 $Q\ge1$ **可用**，若对 $L_D$ 上任意等长整列 $X,Z$，只要其各实嵌入下的平方范数均至多 $Q$，任意行数的整列 $Y\in\mathcal O_\Omega^l$ 满足
$$
                Y^2=\left(X+\frac{u+\sqrt D}{2} Z\right)^2
$$
时，都能写成 $Y=X'+(u+\sqrt D)Z'/2$，其中 $X',Z'$ 为 $L_D$ 上整列，且 $\operatorname{Gram}(X',Z')=\operatorname{Gram}(X,Z)$。列平方表示自内积。

取互素、模四余一的正平方自由整数 $A,B$，其中 $B>1$，令 $w=AB$。设 $X,Z$ 为上述输入界下的 $L_w$ 上整列，$n=m_w-2K$。假定对某个竞争整列 $Y'$ 已有
$$
  2Y'=V+(n+\sqrt w)W,\qquad
  V,W\text{ 在 }L_B\text{ 中},\qquad
  \operatorname{Gram}(V,W)=\operatorname{Gram}(2X,Z).
  \tag{1}
$$
目前不要求 $V,W$ 整。若 $A>1$，假设 $h=m_A-2K_A$ 对 $Q$ 可用，且
$$
             n\equiv h\pmod{2A},\qquad
             \sqrt A-|h|\ge2\sqrt{2Q}.                            \tag{2}
$$
则 $V/2,W$ 是 $L_w$ 上的整列。因此只要对所有竞争列都得到 (1)，则 $n$ 对 $Q$ 可用。条件 $|h|<\sqrt A-4\sqrt Q$ 当然足够。若 $A=1$，无须旧位置和 (2)。

## 2. 先去掉新块的根式

令 $U=V+nW,\ T=\sqrt A W$，均在 $L_B$ 中。翻转 $B$ 中任一枚素数的平方根，记该自同构为 $\sigma$。它固定 $L_B$，由 (1)
$$
                  U=Y'+\sigma Y',\qquad \sqrt B\,T=Y'-\sigma Y'.
$$
故 $U,\sqrt B\,T$ 整。各 $p\mid B$ 都是奇素数，$L_B$ 的有限层在这些素位不分歧。除去 $\sqrt B$ 至多损失半步，而 $T$ 在底域的赋值为整数。故 $T$ 也整。又因 $(\sqrt B\pm1)/2$ 整，
$$
                 (U\pm T)/2=Y'-(\sqrt B\mp1)T/2
$$
两列都整。以上论证只需在有限定义域中进行，不要求 $B$ 是素数。

若 $A=1$，则 $T=W$，且 $V/2=(U-W)/2+(1-n)W/2$ 整，结论已得。以下设 $A>1$。由 $n-h\in 2A\mathbb Z$ 和 $A W=\sqrt A\,T$ 整，
$$
            Y_\pm=\frac{V+(h\pm\sqrt A)W}{2}
                 =\frac{U\pm T}{2}+\frac{h-n}{2}W
$$
仍为整列。由 (1) 的 Gram 等式，
$$
               Y_\pm^2=\left(X+\frac{h\pm\sqrt A}{2}Z\right)^2 .
$$

## 3. 交叉内积使两份恢复一致

正支直接用旧点。负支先翻转 $A$ 中一枚素数的平方根，用旧点后再翻回，恢复列在 $L_A$ 中，翻回时固定。于是
$$
 Y_+=X_1+\frac{h+\sqrt A}{2} Z_1,\qquad
 Y_-=X_2+\frac{h-\sqrt A}{2} Z_2 ,
$$
其中 $X_i,Z_i$ 均为 $L_A$ 上整列，每对的 Gram 矩阵都是原来的 $\operatorname{Gram}(X,Z)$。两次恢复沿用 $Y'$ 的行顺序，未另行排列。

置 $P_i=2X_i+hZ_i$，$\Delta X=X_1-X_2,\ \Delta Z=Z_1-Z_2$。一方面，
$$
 4Y_+\cdot Y_-=(2X+hZ)^2-AZ^2\in L_w .
$$
另一方面，将 $P_1+\sqrt A Z_1$ 和 $P_2-\sqrt A Z_2$ 取内积。因 $\sqrt A\notin L_A$，比较系数给出
$$
 \begin{aligned}
 X_1\cdot Z_2&=X_2\cdot Z_1,\\
 P_1\cdot P_2-A Z_1\cdot Z_2&=(2X+hZ)^2-AZ^2.
 \end{aligned}
$$
用 $P_i^2=(2X+hZ)^2$、$Z_i^2=Z^2$，第二式等价于
$$
               \|2\Delta X+h\Delta Z\|^2=A\|\Delta Z\|^2           \tag{3}
$$
在每个实嵌入下成立。

假定 $\Delta Z\ne0$。若有至少两个非零坐标，在一个共同有限定义域内各自取所有共轭的平方平均，每项至少为一，由范数和算术几何平均不等式即得。故某一嵌入下 $\|\Delta Z\|\ge\sqrt2$。若只有一个非零坐标，$Z_1^2=Z_2^2$ 使该差是一个非零整元的二倍，此时可取 $\|\Delta Z\|\ge2$。在选定的嵌入下，由 (3)
$$
        (\sqrt A-|h|)\|\Delta Z\|\le2\|\Delta X\|\le4\sqrt Q .
$$
由 (2) 只能处处取等，三角不等式取等使 $\Delta X=c\Delta Z$。取非零坐标之比知 $c$ 属该嵌入下的 $L_A$，而 $(2c+h)^2=A$ 不可能。故 $\Delta Z=0$，再由 (3) 得 $\Delta X=0$。

正负支相减给出 $W=Z_1$，再代回得 $V=2X_1$。这两列的系数既在 $L_A$ 又在 $L_B$。在任一有限素根合成域的根式基中，属于两域交集的项不能涉及 $A$ 或 $B$ 的素因子，故 $L_A\cap L_B=L_w$，拼接完成。

## 4. 如何构造真实的不同恢复

设两对有理整列 $(X_i,Z_i)$ 的 Gram 矩阵相同，满足 (3) 及 $X_1\cdot Z_2=X_2\cdot Z_1$，但 $\Delta Z\ne0$。取 $X=X_1,\ Z=Z_1$，按第 3 节写出 $Y_\pm$，再置
$$
 T=Y_+-Y_-,\qquad W=T/\sqrt A,\qquad V=Y_++Y_--hW .
$$
这两列在 $\mathbb Q(\sqrt A)\subset L_B$ 中。由 (3) 和交叉对称性，$Y_+,Y_-$ 的交叉内积与用原来一对列构造时相同，两个自内积也相同。因从 $(V,W)$ 到 $(Y_+,Y_-)$ 的换列可逆，得到 (1) 的 Gram 等式。对任意整数 $j$ 取 $n=h+2Aj$，有
$$
 Y'=\frac{V+(n+\sqrt w)W}{2}
      =Y_++j\sqrt A\,T+\frac{\sqrt B-1}{2}T .
$$
右边各项整，故得到实际的同平方范数竞争列。然而
$$
             W=\frac{Z_1+Z_2}{2}+
                        \frac{2\Delta X+h\Delta Z}{2\sqrt A}
$$
的根式部分由 (3) 非零。于是 $W\notin L_w^l$，且任一 $L_w$ 上恢复的第二列由 $(Y'-\sigma Y')/\sqrt w$ 唯一决定，必为这个 $W$。所以新位置确实失败。

为证明下面的旧点对**所有**竞争列可用，先给一个素数检验。若 $A$ 是模四余一的素数，$0<h<\sqrt A$ 为奇数，令 $d=(A-h^2)/4$。任一 $\Omega$ 上整列唯一写成 $X'+(h+\sqrt A)Z'/2$，其中 $X',Z'$ 在 $L_A$ 上整。事实上 $\Omega=L_A(\sqrt A)$，对翻号取差除以 $\sqrt A$ 得 $Z'$，如第 2 节在奇素位用不分歧性，再减去整项得 $X'$。若平方范数与输入相同，比较系数得到
$$
 X'^2+dZ'^2=X^2+dZ^2\le (1+d)Q,\qquad
 h(Z'^2-Z^2)=2(X\cdot Z-X'\cdot Z').
$$
所以
$$
                 h>Q\left(2+\frac{1+d}{\sqrt d}\right)            \tag{4}
$$
就足够。此时由 $2\sqrt d\,|X'\cdot Z'|\le X'^2+dZ'^2$，整元 $Z'^2-Z^2$ 的每个绝对共轭均小于一，必须为零，继而恢复全部 Gram 条目。

### 4.1 输入界一，任意大的新偏移

取 $Q=1,\ A=29,\ h=5$，有 $d=1$，满足 (4)。取
$$
          X_1=(1,0)^{\mathsf T},\quad Z_1=(0,1)^{\mathsf T},
          \qquad X_2=-X_1,\quad Z_2=-Z_1 .
$$
两对 Gram 均为单位阵，交叉对称，且 $2\Delta X+h\Delta Z=(4,10)^{\mathsf T}$，平方范数为 $29\cdot4$。此时
$$
 W=\frac{(2,5)^{\mathsf T}}{\sqrt{29}},\qquad
 Y'=\left(\sqrt B,\frac{\sqrt{29}+5\sqrt B}{2}\right)^{\mathsf T}
             + j\sqrt{29}\,(2,5)^{\mathsf T}.
$$

任给整数 $R\ge0$，取充分大的允许块 $B$，使 $m_{29B}\ge2(R+28)+5$。在 $[R,R+28]$ 中恰有一个整数 $K\equiv(m_{29B}-5)/2\pmod{29}$，于是 $n=m_{29B}-2K=5+58j\ge5$。故 $n$ 可为正且新偏移可任意大。$B$ 可取任意大的模四余一素数。例如 $B=10009$ 时 $m_{29B}=537$，取 $R=64,\ K=92$，得 $n=353$、$j=6$。

### 4.2 系数 $2.82$ 仍不足

取 $Q=201,\ h=1000007$，并取
$$
       A=(h+40)^2+8=1000094002217,\qquad d=20000542 .
$$
试除至 $1000047$ 可验证 $A$ 是素数，且 $h>2Q$、$d(h-2Q)^2>Q^2(1+d)^2$，故 (4) 成立。取
$$
 X_1=(10,-10,1)^{\mathsf T},\quad X_2=-X_1,\qquad Z_1=e_1,\quad Z_2=e_2 .
$$
两对的 Gram 条目均为 $(201,10,1)$，交叉内积均为 $-10$。向量 $2\Delta X+h\Delta Z=(h+40,-h-40,4)^{\mathsf T}$ 的平方范数为 $2A$，满足 (3)，所以仍能构造实际失败位置。此时 $\sqrt A-h>40>2.82\sqrt Q$。结合第 3 节，统一充分条件中的系数可以取 $2\sqrt2$，取 $2.82$ 已有反例。本篇没有判定最优常数。

**全称前提。** 两例的具体 $B$ 用于核对竞争列。要同时满足相对恢复对所有输入和所有竞争者成立的前提，可在两例中分别固定 $A,h,Q$，另取充分大的模四余一素数 $B$。由[相对引理](relative.md)的 $t=1$ 情形，所有足够大的这类 $B$ 都有至少 $A$ 个连续的相对可用偏移，界至少 $Q$。其中取一个令 $m_{AB}-2K\equiv h\bmod 2A$，就兼得相对可用和完整恢复失败。全称相对恢复只在引理给出的窗口内使用。

## 5. 精确复算的范围

[程序](../../verification/mq-hereditary/glue.py)使用 Python 3.10 以上标准库，无参数重建[记录](../../verification/mq-hereditary/glue.json)，传入 `--check` 逐字节复核。摘要按脚本原始字节计算。

* 取三行整数列，各项在 $\{-1,0,1\}$ 中，按两列平方范数界筛选。对每组同 Gram 的两份有序表示逐一核对交叉对称性和 (3)。$(A,h,Q)=(173,9,1),(1237,29,2),(29,5,1)$ 三组分别检查 721、9,937 和 721 对。前两组只留下相同的表示，末组有 24 对不同的表示。脚本将这 24 对全部拼成竞争列，并抽查相同的情形。
* 对第 4 节的两组反例，脚本在 $1,\sqrt A,\sqrt B,\sqrt{AB}$ 基上独立核对平方和、部分恢复、交叉内积和第二列不属于 $L_w$。把系数换到由 $(1+\sqrt A)/2,(1+\sqrt B)/2$ 及其乘积和一组成的基上，整数坐标给出保整证据。第二例取 $B=10009\cdot10037\cdot10061\cdot10093$，新偏移为 $498445504624$。
* 另在 $A=1,B=65$ 上核对 810 个样本的二处整性。

有限枚举不覆盖任意全实整元。旧点的全称量词来自 (4) 的证明。反例限定于丢掉或过度削弱拼接间隔的断言，不排除同一块的其他偏移可用。
