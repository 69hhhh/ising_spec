# 第二质量比与黄金分割

[31 页证明稿](output/pdf/golden_proof.pdf) · [292 页审阅合订本](output/pdf/golden_review.pdf) · [主稿源文件](golden.tex) · [精确消元复算](golden.py)

这是基于本目录及相邻目录平面构造、局部荷、谱估计和有限矩阵比较的计算机辅助研究稿。原始存在性稿 [m2_plane.tex](m2_plane.tex) 保持不变。以下各历史段落中提到的待证事项描述各稿写作时的进度。最终论证以本节和主稿为准。

设 $A=m_1,\ B=m_2,\ u=B/A$。关键的新论证是用同一个归一化混合三点函数 $\mathcal L$ 的两种估计，证明 $r_A\ne0$ 且 $r_B,r_D$ 不同时为零。这里 $r_M$ 表示在 $s=M^2$ 处的留数，$D$ 是第四个候选极点对应的质量。两种可能分别用七阶荷、七阶与十一阶荷推出 $u^4-3u^2+1=0$。由 $u>1$ 得

\[
  u=2\cos(\pi/5)=(1+\sqrt5)/2 .
\]

**阅读顺序**。两份合订本的前 31 页相同，书签分篇。每篇保留自己的公式编号和页脚。

| 合订本页码 | 源码 | 内容 |
|---|---|---|
| 1–10 | [golden.tex](golden.tex) | 第 3 至 5 节给出两粒子投影和谱上界。第 6 节比较上下界，第 7、8 节用十四级内积与精确结式消元。 |
| 11–21 | [vertex.tex](vertex.tex) | 从欧氏三点函数、推迟交换子和两插入解算子得到割平面延拓、增长和边界识别。 |
| 22–31 | [response.tex](response.tex) | 圆柱混合矩阵元、平面系数下界 $\mathcal L((B-A)^2)>.082$ 和加权谱尾 $J<.000329$。 |
| 32–104 | 存在性到第二壳 | [原稿](m2_plane.tex)、[初步估计](mass_ratio.tex)、[三点延拓](bba_strip.tex)、[荷替换](shell_pairing.tex)、[单重性](second_shell.tex)。 |
| 105–192 | 欧氏估计与荷 | [应力张量零点](mixed_shell.tex)、[三点热迹](transition.tex)、[阈下响应](subthreshold.tex)、[手征荷](shell_charge.tex)、[半周长衰减](mixed_poles.tex)、[斜环面](twist.tex)。 |
| 193–246 | 混合三点函数 | [壳投影](isolate.tex)、[荷的相容性](fusion.tex)、[实区间延拓](continuation.tex)。只需后两稿中单次荷作用、等长腿公式及第一个双粒子阈值以上的延拓和极点限制。 |
| 247–292 | 相邻目录的基础稿 | [最低质量](../ising_spec/ising_mass.tex)、[局部比较与候选质量](../ising_spec/ising_e8.tex)、[守恒流](../ising_spec/ising_currents.tex)。候选质量表和精确散射矩阵未被作为输入。 |

**复核重点**。单凭 $m_2$ 存在不能推出等式。主稿使用前稿中的解析结果和舍入误差模型。建议分别核查物理空间与局部荷的构造、带源热迹比较、两插入向量界、割平面的拼接与单壳分布极限。复算程序只覆盖有限计算。这份推导还没有经过独立审阅。

---

# 平面磁化场的第二个阈下原子

[13 页证明稿](output/pdf/m2_plane.pdf) · [XeLaTeX 源文件](m2_plane.tex) · [矩阵复算](verify_plane.py) · [标量区间复算](scalar_bounds.py)

本稿讨论第二小的磁化可见质量是否满足 $m_1<m_2<2m_1$。取临界二点振幅为一，选物理圆周 $2\pi$ 和场强 $9/(2\pi)$。任意非零场由标度律恢复。原始存在性稿未求精确质量比。

## 阅读顺序

1. 第 1、2 页给出平面反证。先用三个时刻约束反设下的最低质量，再用 0.84、1.06、1.28、1.50 四个时刻的正定性排除反设。
2. 第 3、4 页用环面轴交换和热迹递推控制圆柱到平面的误差。这里的圆柱已取格距趋零极限。原有三个小周长格点证书未作为输入。
3. 第 5 至 9 页用临界自旋矩、圆柱谱计数、Virasoro 递推构造有场圆柱，推导可用于 Schur 补的高层求和公式。
4. 第 10 至 12 页给出有限维比较、无限维重叠和舍入误差。第 13 页说明如何使用原稿的分歧簇估计和动量计数，把开区间正谱权提升为孤立原子。

## 复算

本次在 Windows、Python 3.12、NumPy 2.2.6、SciPy 1.18.0、python-flint 0.9.0 上执行。python-flint 装在此目录的 _deps 内。下列命令在本目录运行。

~~~powershell
$env:OPENBLAS_NUM_THREADS='2'
$env:OMP_NUM_THREADS='2'
python -B verify_plane.py
python -B scalar_bounds.py
python -B crosscheck.py
~~~

- [verify_plane.log](verify_plane.log) 记录总计 11554 维的有限比较。脚本调用 [virasoro.py](virasoro.py) 的有理 Gram 矩阵消元与 [plane.py](plane.py) 的尾和矩阵。矩阵部分采用普通 binary64 点积以及残差检查，误差预算见第 12 页。
- [scalar_bounds.log](scalar_bounds.log) 记录 Arb 标量区间核算。两个热迹余项的上界分别约为 0.059414 和 $7.737\times10^{-12}$。按稿中较宽的界代入，四时刻损失占比低于 0.768。
- [crosscheck.log](crosscheck.log) 为可选浮点交叉检查。用 [tcs.py](tcs.py) 的费米子基与 Virasoro 基比较七个截断矩阵。它不参与证明。

在新环境中可用 python -m pip install numpy scipy python-flint 安装依赖。编译时在本目录执行两次以下命令。

~~~powershell
xelatex -interaction=nonstopmode -halt-on-error -output-directory=output/pdf m2_plane.tex
~~~

## 审阅范围

这是计算机辅助研究证明稿。数值复算无法验证连续极限和解析推导。特别建议独立审查第 5 节的真空生成空间完备性和带源热迹识别、第 7 节的手征生成函数、第 10 节的浮点误差传播，以及 [原稿](../ising_spec/ising_mass.tex) 引理 2、3、5、8。原有的 [二点函数笔记](m2_euclidean.md) 和 [小圆柱笔记](euclidean_cylinder.md) 均保留。

## 续稿 · 第二质量比

[18 页研究稿](output/pdf/mass_ratio.pdf) · [XeLaTeX 源文件](mass_ratio.tex)

沿用本稿和相邻目录中的质量谱、守恒流工作稿。第 2 至 4 节推导 $5.31<m_1<5.37$、$7.70<m_2<9.15$。第 5、6 节讨论第一质量壳上的荷作用，并在原有坐标证书的归一化下推导 $.605<a_7(m_1)/m_1^7<.765$。第 7 节给出 $AAB$ 三点留数及其 Ward 关系。第 8、9 节给出黄金比的条件推导。**精确比值尚未无条件证明**。这一版把三点留数的非零性、第二壳上的换点和 $BBA$ 延拓列作缺口。后两项的进展见下面两份补稿。

用上面的环境复算原稿后，另需 SymPy。在本目录运行以下命令。

~~~powershell
python -B ratio_cylinders.py
python -B ratio_bounds.py
python -B ratio_charge.py
xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs mass_ratio.tex
xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs mass_ratio.tex
~~~

[圆柱记录](ratio_cylinders.log) · [区间记录](ratio_bounds.log) · [自旋 7 有理数记录](ratio_charge.log)。复算不覆盖解析证明和连续极限。

## 三点留数与第二质量的重数

1. [BBA 复平移补稿](output/pdf/bba_strip.pdf) · [源文件](bba_strip.tex)。沿三角形基边对第三点作复平移，在条带上取对数模的调和上界。第 4 节的几何比较给出 $1.653$，覆盖 $\sqrt{u^2-1/4}<1.650$。第 5 节将 $BBA$ 的三重留数写成绝对收敛积分。
2. [第二质量空间补稿](output/pdf/shell_pairing.pdf) · [源文件](shell_pairing.tex)。允许第二质量简并，先构造有限维厄米矩阵，再合并两种三点留数的 Ward 等式。在前几份工作稿成立的前提下得到
   \[
   (u^2-u-1)\mathcal J=0,\qquad
   \mathcal J=\|D(\ell,\cdot)\|^2,\qquad u=m_2/m_1 .
   \]
   这里 $\ell$ 代表 $AAB$ 留数的线性型，$D$ 为 $BBA$ 留数的双线性型。**仍需从模型证明 $\mathcal J>0$。** 第 6 节给出只用欧氏配对的表达式，并说明只选一个磁化方向时的局限。

[几何常数与代数复核](check_pairing.py) · [记录](check_pairing.log)。脚本用 Arb 核算标量不等式，用 SymPy 核算因式分解和一个复基变换例子。它不验证解析延拓、算子定义域、连续极限或 $\mathcal J>0$。建议重点复核条带补稿第 2、3 节的近似与解析拼接，以及第二质量空间补稿第 3、4 节的有限维闭性和碰撞处理。

~~~powershell
python -B check_pairing.py
foreach ($name in 'bba_strip','shell_pairing') {
    foreach ($pass in 1..2) {
        xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs "$name.tex"
    }
    Copy-Item -LiteralPath "tmp/pdfs/$name.pdf" -Destination "output/pdf/$name.pdf"
}
~~~

## 第二壳单重性、质量界与双壳函数

[25 页研究补稿](output/pdf/second_shell.pdf) · [XeLaTeX 源文件](second_shell.tex)

沿用上面几份研究稿的谱、径向场、圆柱比较与误差约定。第 2 至 4 节用十四级手征后裔的两个矩阵给出质量平方的变分上界。第 5 至 7 节对独立质量方向做热迹计数，包含不能由磁化场检出的方向。第 8 节用试探空间和应力张量的重叠，排除更低的隐藏质量占据第二个变分方向的可能。结论为
\[
5.322<m_1<5.34,\qquad 8.33<m_2<8.645,\qquad 1.559<u=m_2/m_1<1.625 .
\]
在所考察的局部场族中，前两壳均单重，至 $8.68$ 未留出额外方向。结合前两份三点补稿，
\[
 (u^2-u-1)\mathcal R_{AAB}\mathcal R_{BBA}=0 .
\]
第 9 节把这两个普通磁化三点留数写成绝对收敛积分与收敛级数，给出零动量转移归一化。**尚需证明两个级数在目标点都不抵消。** 零转移归一化本身不能推出三重留数非零。

[有理矩阵](chiral_variation.py) · [有理复核记录](chiral_variation.log) · [圆柱区间](shell_cylinders.py) · [圆柱记录](shell_cylinders.log) · [标量检查](shell_bounds.py) · [标量记录](shell_trace.log)

~~~powershell
$env:OPENBLAS_NUM_THREADS='2'
python -B chiral_variation.py
python -B shell_cylinders.py
python -B shell_bounds.py
foreach ($pass in 1..2) {
    xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs second_shell.tex
}
Copy-Item -LiteralPath tmp/pdfs/second_shell.pdf -Destination output/pdf/second_shell.pdf
~~~

第二条 Python 命令生成第三条所需的圆柱区间表。数值检查涵盖有限矩阵的惯性指数、重叠、热迹误差、动量下和、隐藏质量假设下的投影估计与延拓常数。手征混合短距离极限、联合谱及低能计数、恒场变分、解析延拓仍需独立审阅。

## 固定两条不同质量的外腿

[10 页研究补稿](output/pdf/mixed_shell.pdf) · [XeLaTeX 源文件](mixed_shell.tex) · [椭圆与余项区间复核](mixed_ellipse.py) · [记录](mixed_ellipse.log)

固定 $k_1^2=A^2$ 和 $k_2^2=B^2$，让第三条腿的质量平方等于 $A^2(1+u^2-2x)$。两种目标留数分别对应同一个解析分子 $N$ 在 $u^2/2$ 和 $1/2$ 的取值。第 4 节证明应力张量恒等式迫使 $N((1+u^2)/2)=0$。除去这个已知零点后，第 5、6 节给出同一组 Chebyshev 系数及显式的归一化截断误差 $3.2\cdot10^{15}(3/8)^{n+1}$。

**剩余检验**是同时给两个目标有限和定出严格的正模下界，计入全部积分、质量和滤波多项式误差。多项式 $P$ 涉及 $1.99995 A$ 以下全部可见质量，此稿没有给出完整列表。余项表不能当作留数非零的数值证书。

~~~powershell
python -B mixed_ellipse.py
foreach ($pass in 1..2) {
    xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs mixed_shell.tex
}
Copy-Item -LiteralPath tmp/pdfs/mixed_shell.pdf -Destination output/pdf/mixed_shell.pdf
~~~

标量复核覆盖椭圆和尾界中的数值不等式，尚需独立检查条带拼接、碰撞项的壳因子、应力张量插入和有限截面估计。

## 平面三点函数中的第一壳响应

[20 页证明补稿](output/pdf/transition.pdf) · [XeLaTeX 源文件](transition.tex) · [混合矩阵元](mixed_cylinder.py) · [记录](mixed_cylinder.log) · [标量区间复核](transition_bounds.py) · [记录](transition_bounds.log)

沿用原稿和上述续稿的工作假设。令 $K(t,s)$ 为三个磁化场的截断期望，按两个空间变量积分后除以 $(2\pi)^2$，时间为 $-t,0,s$。第 3 节用转轴后空间源的复微扰比较三阶热迹，得到首次换柱误差 $<1.11\cdot10^{-10}$。第 4 节证明固定圆周上真空到两激发的定向三点系数 $>.001349$。第 5、6 节将左端投到第一壳，给出
\[
 D_A(s)=\lim_{t\to\infty}e^{At}K(t,s),\qquad
 g(A)=0,\qquad D_A(g)>.00046 .
\]
这里 $g$ 是第 5 节表中的指数多项式。该结果排除了响应全部由第一质量对角项产生的可能。

第 7 节给出 $D_A(s)=a_A e^{-As}+a_B e^{-Bs}+O(e^{-8.66s})$，并将 $a_B$ 与上份补稿的 $N(u)$ 精确对应。**尚未排除高于第二壳的谱承担全部非对角信号。** 即使 $N(u)$ 非零，仍需另外证明 $N(u^2/2),N(1/2)$ 非零才能使用黄金比判据。

~~~powershell
$env:OPENBLAS_NUM_THREADS='2'
python -B mixed_cylinder.py
python -B transition_bounds.py
foreach ($pass in 1..2) {
    xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs transition.tex
}
Copy-Item -LiteralPath tmp/pdfs/transition.pdf -Destination output/pdf/transition.pdf
~~~

建议独立检查第 3 节的光滑源极限、复最低本征值分离与余迹，第 6 节的两个极限次序，以及第 7 节的谱泛函与逆变换。

## 阈下离散质量的非零响应

[18 页补稿](output/pdf/subthreshold.pdf) · [源文件](subthreshold.tex) · [复算脚本](subthreshold.py) · [复算记录](subthreshold.log)

仍使用上述前稿的假设。对每个阈下质量 $M$，以 $a_M$ 表示 $D_A(s)$ 中 $e^{-Ms}$ 的系数。新的紧支检验在阈值 $2A>10.644$ 之前截断，给出

\[
 \sum_{M\in\mathrm{supp}\,\nu,\ B\le M<10.55} q(M)a_M > .000044,\qquad q(M)>0 .
\]

在参与求和的质量中，至少有一个满足 $a_M>0$。这排除了全部非对角信号来自双粒子阈值及其以上的可能。若 $a_B\le0$，则必须有另一可见质量落在 $(8.78,10.55)$ 且与 $A$ 的响应系数为正。当前尚未排除这种情形，黄金比判据所需的两种三重留数也仍待证明非零。

第 8 节的双侧 Schur 估计和热迹比较将区间改进到 $5.32729<A<5.3371$，$8.385<B<8.640$，$1.571<B/A<1.622$，并排除至 $8.78$ 的第三个独立方向。

[圆柱上、下界](gap_cylinder.py) · [圆柱记录](gap_cylinder.log) · [谱区间计算](gap_bounds.py) · [计算记录](gap_bounds.log)

~~~powershell
$env:OPENBLAS_NUM_THREADS='2'
python -B shell_cylinders.py
python -B subthreshold.py
python -B gap_cylinder.py
python -B gap_bounds.py
foreach ($pass in 1..2) {
    xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs subthreshold.tex
}
Copy-Item -LiteralPath tmp/pdfs/subthreshold.pdf -Destination output/pdf/subthreshold.pdf
~~~

脚本使用原稿的短圆周有限矩阵误差约定，并用 Arb 复核相位平均、低能配对、各次谱截断和余项常数。任意外场协方差比较、复微扰的热迹界、离散谱识别及前稿分析输入仍需独立审阅。


## 前两个质量壳的七阶荷

[13 页补稿](output/pdf/shell_charge.pdf) · [源文件](shell_charge.tex) · [有理数检验](shell_charge.py) · [记录](shell_charge.log)

沿用前稿的归一化，令 $R_M=q_M/M^7$。第 2 至 4 节把闭算子 $Q_7$ 对正时间手征后裔的作用化为临界留数，得到两个同自旋场在质量壳上的比例。第 5 至 7 节用二十四级的两个整数检验列得到
\[
 |R_A-.72478146|<.0000016,\qquad |R_B+.01542786|<.0000033 .
\]
这两条界不需要三重留数非零。第 8 节在各自的附加条件下给出

* 若 $\mathcal R_{AAB}\ne0$，则 $1.618016<u<1.618052$。
* 若 $\mathcal R_{BBA}\ne0$，则 $1.61798<u<1.61809$。
* 若两者同时非零，则 $u=(1+\sqrt5)/2$。

**两项非零性仍待证明。** 程序只复核有限矩阵和有理不等式。闭图极限、双插入径向误差和前稿的热迹输入需要独立审阅。

~~~powershell
$env:OPENBLAS_NUM_THREADS='2'
python -B shell_charge.py
foreach ($pass in 1..2) {
    xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs shell_charge.tex
}
Copy-Item -LiteralPath tmp/pdfs/shell_charge.pdf -Destination output/pdf/shell_charge.pdf
~~~


## 三点函数的半周长衰减与混合极点

[13 页补稿](output/pdf/mixed_poles.pdf) · [源文件](mixed_poles.tex) · [复算脚本](mixed_poles.py) · [记录](mixed_poles.log)

第 2 节用两个时间坐标的同步复变形和最大模原理，把消去 $b$ 以下质量后的衰减长度从三点直径改进为三角形周长的一半。这给出 $A\le M<2A$ 的 $ABM$ 与 $AAM$ 三重留数的绝对收敛表示。

第 4、5 节用第三壳上七阶荷的厄米性，导出 $(M/A)^2$ 的六次必要方程。在 $M\ne A,B$ 时，阈下只有一个候选质量值，且 $1.935<M/A<1.994$。因此前两腿取 $A,B$ 壳后的磁化三点函数在 $0\le s<4A^2$ 上至多有三个极点。

第 6 节独立地用二十四级质量二次型的三个负方向检出 $8.78<C_0<10.622<2A$ 的额外质量。这个方向尚未确认为磁化可见，也未证明它在 $AB$ 混合三点函数中给出极点。第 7 节证明，若 $AA$ 与 $AB$ 两种三重留数在一个额外的 $M$ 壳上配对非零，且 $BBA$ 留数非零，则同时得到 $B/A=2\cos(\pi/5)$ 与 $M/A=2\cos(\pi/30)$。这些非零性仍未确定。

~~~powershell
$env:OPENBLAS_NUM_THREADS='2'
python -B mixed_poles.py
foreach ($pass in 1..2) {
    xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs mixed_poles.tex
}
Copy-Item -LiteralPath tmp/pdfs/mixed_poles.pdf -Destination output/pdf/mixed_poles.pdf
~~~



## 带空间平移的热迹与第二质量下界

[14 页补稿](output/pdf/twist.pdf) · [源文件](twist.tex) · [斜环面计算](twist_cylinder.py) · [热迹计算](twist.py) · [荷和极点](twist_charge.py)

在前稿的分析输入和有限矩阵误差约定下，通过带动量的正权热迹得到

\[
5.32729<A<5.33658,\qquad 8.583<B<8.63702,\qquad 1.6083<B/A<1.6213 .
\]

局部场族在 $9.11$ 以下无第三个正质量方向。第二壳的零动量谱权满足 $\nu(\{B\})>.001915$。对于固定前两腿为 $A,B$ 的混合三点函数，$0\le s\le 10.55^2$ 上只允许 $A^2,B^2$ 两处极点。更高的唯一额外阈下候选极点若存在，其质量在 $(10.553,10.618)$。第 7 节说明为什么这还不能从已有的三点响应加权和推得两个极点实际存在。

复算记录为 [短圆周](twist_cylinder.log)、[热迹](twist.log)、[有理数比较](twist_charge.log)。若已有前稿的两张能量表，直接运行下列命令。

~~~powershell
$env:OPENBLAS_NUM_THREADS='2'
python -B twist_cylinder.py
python -B twist.py
python -B twist_charge.py
foreach ($pass in 1..2) {
    xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs twist.tex
}
Copy-Item -LiteralPath tmp/pdfs/twist.pdf -Destination output/pdf/twist.pdf
~~~



## 单独检出第一壳与第二壳之间的三点响应

[18 页补稿](output/pdf/isolate.pdf) · [源文件](isolate.tex) · [中间圆周](isolate_cylinder.py) · [区间计算](isolate.py)

沿用前述研究稿的分析输入及有限矩阵误差约定，现在对
\[
 D_A(s)=a_A e^{-As}+a_B e^{-Bs}+O(e^{-8.66s})
\]
中的第二项单独得到 $a_B>.000050$。证明先在周长 $1.55w$ 的圆柱上令两检验之差在第二能级消失，再在另一列周长上对平面第二质量插值。原来的加权和结论允许其他阈下质量贡献全部正项，这里已排除这种可能性。

按第 8 节归一化，混合三点函数满足 $\mathcal F((B-A)^2)>.36$，从而 $N(u)\ne0$。此取值与 $N(u^2/2)$、$N(1/2)$ 仍有区别，黄金比结论还缺少两个留数的非零性。

复算记录为 [零动量矩阵](isolate_cylinder.log) 和 [标量比较](isolate.log)。解析部分仍需独立审阅。

~~~powershell
$env:OPENBLAS_NUM_THREADS='4'
python -B isolate_cylinder.py
python -B isolate.py
foreach ($pass in 1..2) {
    xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs isolate.tex
}
Copy-Item -LiteralPath tmp/pdfs/isolate.pdf -Destination output/pdf/isolate.pdf
~~~


## 联合守恒荷与混合三点留数

[16 页补稿](output/pdf/fusion.pdf) · [源文件](fusion.tex) · [精确消元](fusion.py) · [有理 Gram 矩阵](fusion_gram.py) · [区间算术](fusion_bounds.py)

沿用前稿的平面构造和计算输入。记 $A=m_1,B=m_2$，$C$ 是混合双壳函数唯一可能的额外阈下极点质量，$r_M$ 是在 $s=M^2$ 的留数，可去或不存在时记为零。现有

\[
 |r_B|^2(|r_A|^2+|r_C|^2)>0\quad\Longrightarrow\quad B/A=(1+\sqrt5)/2 .
\]

新增的 $r_B r_C\ne0$ 情形用自旋 7、11 消元，不要求 $AA$ 与 $C$ 有耦合。还证明了前两个质量壳上自旋 7、11、13、17、19、23、29 的七个荷均非零，这一步没有三点假设。若三个留数中至少一个非零，则 $|B/A-(1+\sqrt5)/2|<1.05\cdot10^{-8}$。若 $r_B\ne0$，界为 $3.90\cdot10^{-10}$。

第 7 节给出偏离黄金比的代数数据，通过 $A,C$ 两组荷关系和本稿使用的第 40 层正矩阵检验。它说明有限组约束的局限。三点留数的实际非零性仍需证明，连续极限与局部荷作用仍待独立审阅。

复算记录见 [消元](fusion.log)、[有限矩阵](fusion_gram.log)、[区间比较](fusion_bounds.log)。第二个程序在本机约用 148 秒，写入 tmp/fusion_gram.json，供第三个程序读取。

~~~powershell
python -B fusion.py
python -B fusion_gram.py
python -B fusion_bounds.py
foreach ($pass in 1..2) {
    xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs fusion.tex
}
Copy-Item -LiteralPath tmp/pdfs/fusion.pdf -Destination output/pdf/fusion.pdf
~~~


## 跨过第一双粒子阈值的解析延拓

[20 页补稿](output/pdf/continuation.pdf) · [源文件](continuation.tex) · [第四个候选极点复算](next_pole.py) · [日志](next_pole.log)

在前稿输入下，将混合双壳函数沿实区间 $0\le s<(A+B)^2$ 作亚纯延拓。第 2 节通过反射四点核得到两个插入的向量衰减。第 3、4 节将奇性部分写成谱积分，再用环带分部积分将守恒荷作用传递到整个谱窗。不假设 $2A$ 以上的二点谱离散。

除 $A,B,C$ 外只多出一个候选 $D$，若它是实际极点，磁化二点测度在 $D>2A$ 有原子，且 $|B/A-(1+\sqrt5)/2|<7\cdot10^{-10}$。用 $r_M$ 表示 $s=M^2$ 处的留数，不存在时取零。现在只要

\[
 (|r_A|^2+|r_C|^2)(|r_B|^2+|r_D|^2)>0 ,
\]

就能推出精确黄金比。这一步对 $A,D$ 使用两角的局部唯一性，对 $C,D$ 先用积化和差消去相同中心角造成的导数退化。两组分别至少有一个非零留数仍待证明。请独立复核向量全纯延拓、解算子中的谱参数分离和荷的闭图极限。区间程序只验证有限代数与数值部分。

复用前稿 tmp/fusion_gram.json。为支持新角度中心，fusion_bounds.py 的检验函数增加了角度参数，旧例的输出逐行一致。

~~~powershell
python -B fusion_bounds.py
python -B next_pole.py
foreach ($pass in 1..2) {
    xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs continuation.tex
}
Copy-Item -LiteralPath tmp/pdfs/continuation.pdf -Destination output/pdf/continuation.pdf
~~~


## 混合三点响应与割平面估计

[10 页研究补稿](output/pdf/response.pdf) · [源文件](response.tex) · [中间圆周矩阵](response_cylinder.py) · [标量复算](response.py) · [五个检验的系数](response_filters.json)

沿用前稿输入和有限矩阵误差约定，设 $\nu_A,\nu_B$ 为零动量磁化测度的两原子，$\mathcal L(s)=\mathcal F(s)/(4ABw^2\sqrt{\nu_A\nu_B})$。在不加三点留数假设下得到
\[
 \mathcal L((B-A)^2)=a_B/\sqrt{\nu_A\nu_B}>.082 .
\]
又若第 2 节的割平面解析性、增长和分布边界谱界成立，则缺少第二组极点给出上界 $.0712$，缺少第一组给出 $.0081$。这两个上界都与上述下界矛盾。分析条件在本稿中单列，证明见下述割平面补稿及主稿第 3 至 5 节。

[有限矩阵记录](response_cylinder.log) · [Arb 记录](response.log)

~~~powershell
$env:OPENBLAS_NUM_THREADS='5'
python -B response_cylinder.py
python -B response.py
foreach ($pass in 1..2) {
    xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs response.tex
}
Copy-Item -LiteralPath tmp/pdfs/response.pdf -Destination output/pdf/response.pdf
~~~


## 割平面延拓、两粒子谱界与最终消元

[11 页割平面补稿](output/pdf/vertex.pdf) · [10 页主稿](output/pdf/golden.pdf) · [几何区间复算](vertex_cover.py) · [精确消元复算](golden.py) · [合订程序](golden_packet.py)

主稿用到的较强圆盘估计为

\[
 r_A=0\ \Longrightarrow\ |\mathcal L((B-A)^2)|<.0417,\qquad
 r_B=r_D=0\ \Longrightarrow\ |\mathcal L((B-A)^2)|<.0712 .
\]

结合欧氏下界，第一质量处必有极点。若第四个候选极点出现，令 $x=(A/B)^2,\ y=(D/B)^2$，对 $j=7,11$ 消去 $y$，由结式和区间符号得到 $x^2-3x+1=0$。这一步只需第一壳上 $q_{7,A}q_{11,A}\ne0$。程序直接用 Virasoro 对易关系和 [手征证书](../ising_spec/ising_currents_certificate.json) 的两列重算第十四级内积。无需运行第四十级的联合矩阵和角度逼近便可重算主稿消元。

在本目录用前述 Python 环境运行以下命令。仅生成合订本另需 pypdf 和各前稿的已有 PDF。

~~~powershell
$env:OPENBLAS_NUM_THREADS='5'
foreach ($name in 'response_cylinder','response','vertex_cover','golden') {
    python -X utf8 -B "$name.py"
    if ($LASTEXITCODE -ne 0) { throw "$name failed" }
}
foreach ($name in 'golden','vertex','response') {
    foreach ($pass in 1..2) {
        xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs "$name.tex"
        if ($LASTEXITCODE -ne 0) { throw "$name failed" }
    }
    Copy-Item -LiteralPath "tmp/pdfs/$name.pdf" -Destination "output/pdf/$name.pdf"
}
python -X utf8 -B golden_packet.py
~~~

[矩阵记录](response_cylinder.log) · [球算术记录](response.log) · [区域覆盖](vertex_cover.log) · [有理数与多项式](golden.log) · [书签和跳转校验](golden_packet.log)

