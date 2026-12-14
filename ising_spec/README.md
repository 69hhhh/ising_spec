# 临界温度二维 Ising 模型的磁性近临界质量谱

[10 页证明稿](output/pdf/ising_mass.pdf) · [独立 LaTeX 源文件](ising_mass.tex) · [有限图检查](check_finite.py)

格点磁场取 \(H_a=h a^{15/8}\)，固定 \(h\ne0\)。正文讨论平面磁化场截断二点函数的谱测度。第 1 页给出定理，第 9 页由支撑局部有限推出孤立原子，第 10 页汇总极限次序与参考文献。这是一份待独立审阅的研究证明稿。

## 续稿二 · 八个欧氏 Ward 恒等式与质量矩

[23 页研究稿](output/pdf/ising_currents.pdf) · [LaTeX 源文件](ising_currents.tex) · [精确计算](check_ising_currents.py) · [坐标证书](ising_currents_certificate.json) · [独立复算](verify_ising_overlaps.py) · [排版脚本](build_currents.py)

**八个质量原子的无条件证明仍未完成。** 这份续稿从原模型的临界自旋矩出发，不采用上一份续稿的 S1–S3 或 F1–F4。以下区分已经过精确计算的代数事实、待独立审查的分析推导和仍缺的谱论输入。

- 第 5 至 7 页与第 18 页。逐一计算 \(1\le s\le29\) 的临界留数映射，非零核恰在 \(1,7,11,13,17,19,23,29\)，各为一维。两个独立算法都给出非零的磁化场二点系数。这里的 \(s\) 是自旋。
- 第 2 至 4 页与第 8 至 13 页。用径向插入界、同心圆磁场级数和反演后的协方差估计推导非零场下的局部及整体 Ward 恒等式。重点核对第 8 页最内段的能量、第 10 页两个不同的边界幂，以及第 13 页反演场的比较方向。
- 第 14 至 18 页。给出由局部多项式逼近构造对称算子的论证。第 15 页用两种范数控制物理向量的收敛。压缩到单个磁化场生成的闭子空间后得到 \(a_s(m)e^{-s\theta}\)。短距离系数只给出无界支撑，尚未证明高自旋的 \(a_s(m_1)\ne0\)。
- 第 19 至 21 页。单用自旋 1 的恒等式推导两个质量矩。以格点外场 \(\eta a^{15/8}\) 计，\(\int m^{-3}\rho_\eta(\mathrm dm)=4/(675\pi\eta^2)\)。式 (19.2) 是检测第二个阈下质量的充分条件，正号尚未验证。
- 第 22 页。即使另假定两条融合的可加性，八个自旋仍同时允许黄金比与 \(\sqrt{2+\sqrt3}\)。尚缺确定粒子谱、排除另一质量比、证明阈上五个稳定原子及其非零磁化场权重的步骤。

在本目录中执行以下命令。第一条使用 SymPy 重建 JSON 证书，第二条只用 Python 标准库复算八个重叠系数，第三条使用与上一份续稿相同的排版依赖。脚本没有自动验证分析部分。

~~~powershell
python check_ising_currents.py
python verify_ising_overlaps.py
python build_currents.py
~~~

## 续稿 · 八个候选原子与 E₈ 质量比

[13 页续稿](output/pdf/ising_e8.pdf) · [LaTeX 源文件](ising_e8.tex) · [精确代数检查](check_e8.py) · [排版脚本](build_e8.py)

**目前没有从正方格 Ising 模型无条件证明八个原子。** 续稿讨论至少八个指定原子，不主张排除了其他原子，也不把阈上原子当作孤立谱点。

- 第 2 至 7 页在散射假设 S1–S3 和形状因子假设 F1–F4 下给出条件定理。比较两条融合路径，消去未知耦合常数，用模 601 计算排除七个新增单粒子矩阵元为零。第 2 页的 S3 包含尚未建立的阈上稳定性。
- 第 8 至 10 页沿用前稿的平面估计，用零场临界关联函数的有限阶积分提取单点权重。这里尚缺七个极限的严格正下界。
- 第 11 至 12 页给出另一种等价判据。以两个支撑分离的测试函数构造质量平方矩，目标等价于所有阶数共享的矩阵下界 \(B_d\succeq cJ_d\)，其中 \(c>0\)。第 13 页另给出低于两粒子阈值的有限阶检验。

在本目录运行下列命令即可复核续稿。第一条只需 Python 标准库，第二条另需 SymPy，第三条使用 XeLaTeX、pdftotext、pypdf 及原有的 ReportLab 依赖。

```powershell
python check_e8.py
python check_e8.py --exact
python build_e8.py
```

精确模式在 \(\mathbb Q(e^{i\pi/30})\) 上复算两条四次方程的最大公因式。该计算检验条件推导中的代数步骤，不能证明实际 Ising 极限满足这些假设。

## 原稿 · 孤立最低质量

### 建议核查的三步

1. 第 3 至 6 页。引理 3 在固定长宽比控制整个圆柱转移核。引理 4、5 从分歧簇的局部穿越取得平面谱底的精确指数。命题 6 合并二者。
2. 第 6 至 7 页。命题 7 使用环面的轴交换和二项分布尾多项式，将任一固定阈值 \(u<2m_1\) 下的能态数控制在 \(C_u w\) 以内。
3. 第 8 至 9 页。引理 8 证明检验函数积分在固定动量带上一致收敛。每个支撑点在每个允许动量上至少占用一个态，即使还不知道该点有原子。

### 复现

在本目录对 `ising_mass.tex` 运行两至三次 XeLaTeX 即可得到正文、交叉引用和基本页眉页脚。发布版页眉页脚由 ReportLab 另行排版。保留在 `tmp/pdfs` 中的排版脚本、入口和本地依赖仅用于复现发布版样式。

```powershell
xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs tmp/pdfs/master.tex
xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs tmp/pdfs/master.tex
xelatex -interaction=nonstopmode -halt-on-error -output-directory=tmp/pdfs tmp/pdfs/master.tex
python tmp/pdfs/finish.py
```

运行 `python check_finite.py` 需要 NumPy。它穷举四格点方形的两副本及分歧边，检查式 (3.1)、(3.2)，并计算小周期转移矩阵以检查式 (5.2)、(5.4)、(6.1)。本次最大绝对误差约为 \(1.4\times10^{-14}\)。这只核对有限图恒等式，连续极限和谱支撑结论由正文证明。
