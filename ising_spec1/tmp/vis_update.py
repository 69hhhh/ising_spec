from pathlib import Path
p=Path('second_shell.tex')
s=p.read_text(encoding="utf-8-sig")
s=s.replace(r"\newpage"+"\n"+r"\newpage"+"\n"+r"\section{两条腿",Path('tmp/visibility.tex').read_text(encoding="utf-8-sig")+"\n"+r"\newpage"+"\n"+r"\section{两条腿")
s=s.replace("5.31<A<5.34,\\qquad 7.70<B<8.91,\\qquad \\dim V=1 .","5.322<A<5.34,\\qquad 8.33<B<8.645,\\qquad \\dim V=1 .")
s=s.replace(r"均与第三项输入冲突。这证明定理 \ref{th}。这里没有用变分法直接对可见的 $B$ 作上界。",r"""均与第三项输入冲突。这已证明单重性。第 \ref{vis} 节再用试探向量与应力张量的重叠，
把变分上界转给可见的 $B$，补全定理 \ref{th} 的质量界。""")
s=s.replace("0,\\qquad n_-(H-12.675G)","0,\\qquad n_-(H-12.675G)")
s=s.replace(r"由 $B/A<8.91/5.31<1.679$",r"由 $B/A<8.645/5.322<1.625$")
s=s.replace("1.679,R=1.03","1.625,R=1.07").replace("R_B=1.03 A","R_B=1.07 A").replace(r"\tau_A<.901,\quad \tau_B<.943",r"\tau_A<.843,\quad \tau_B<.874")
s=s.replace(r"\subsection{一个只含磁化场的收敛级数}",r"""\newpage
\subsection{一个只含磁化场的收敛级数}""")
s=s.replace("第一项用有理数检验 $G,H$ 和负指数。","第一项用有理数检验 $G,H$、负指数和应力张量重叠。")
s=s.replace("使用 Arb 和整数复核指数多项式、热迹误差和动量下和。","使用 Arb 和整数复核指数多项式、热迹误差、动量下和、投影界及延拓常数。")
s=s.replace(r"\bottomrule",r"""第一质量下界检验的损失比例&$<.57$\\
隐藏质量假设下，$w_2$ 投影到 $[B,\infty)$ 上的范数平方&$>.4108$\\
隐藏质量与可见第二质量所需的最低总计&$>.9628$\\
\bottomrule""")
p.write_text(s,encoding='utf-8')
