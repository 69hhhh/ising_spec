from pathlib import Path
def edit(name,*pairs):
    p=Path(name);t=p.read_text(encoding='utf-8-sig')
    for a,b in pairs:
        assert a in t,a
        t=t.replace(a,b)
    p.write_text(t.strip()+'\n',encoding='utf-8')
edit('main.tex',(r'\end{itemize}',r'''\item 第 \ref{poles7} 节排除上述八项中七项的极点。剩余 $BF$ 只需检验一族 $AAY$。
\end{itemize}'''),
     (r'\end{document}',r'''\clearpage
\input{pole_reduction}
\end{document}'''))
edit('pole_check.py',
  ('''    for i,b in channels:
        if m(i)+m(b)>2+m(2):
            c=2 if b==2 and i==5 else 1
            for j in (7,11):assert m(i)**j*es(c,j)!=m(i,j)''',
   '''    for j in (7,11):
        for i in range(1,7):
            for k in range(1,i):
                assert abs(es(i,j)-es(k,j))>0'''),
  ('    assert a(\'5.15\').exp()>170',"""    assert a('5.15').exp()>170 and m(2)+m(5)-2<a('2.575')
    g=a.pi()/30
    assert 2*g.cos()>a('.06') and (7*g).sin()/g>a('2.30')
    from itertools import combinations_with_replacement
    for i,b in channels:
        cut=m(i)+m(b)
        known=set()
        for n in [3,4]:
            for out in combinations_with_replacement(range(1,6),n):
                diff=sum(m(l) if l!=5 else a('2.418') for l in out)-cut
                assert diff>0 or diff<0
                if diff<0:known.add(''.join(' ABCDY'[l] for l in out))
        expected={s for s,t in [('AAA',3),('AAB',2+m(2)),('AAC',2+m(3)),
                  ('AAD',2+m(4)),('ABB',1+2*m(2)),('AAAA',4),('AAY',2+a('2.418'))] if cut>t}
        assert known==expected"""),
  ('u=u/u[0] if hasattr(u,\'__truediv__\') else u*(1/u[0])','u=u*(1/u[0])'),
  ('def norm(p):\n    return sum(abs(p[k])*rho**k for k in range(p.degree()+1))\ndef unit(p):\n    return 2*abs(p[0])-norm(p)\n',''),
  ('(1+Rz), multiply P_n by (1+Rz)^n.', '(m+Rz), multiply P_n by (m+Rz)^n.'))
edit('reproduce.ps1',('"higher_cut", "amplitudes"','"higher_cut", "pole_check", "amplitudes"'))
edit('README.md',
  ('该无极点条件尚未从物理亚纯延拓中推出。第 14、15 节不依赖它。','第 19 节排除了其中前七项的极点。第 25 项 BF 尚需排除阈值不超过 B+F 的 AAY 复荷像在式 (19.1) 处重合，未知质量满足 2.418 < Y ≤ B+F−2 < 2.575。即使这一点解决，分类仍允许非平凡的有限因子。'),
  ('第四粒子旁观得到第 45、46 项 |','第四粒子旁观得到第 45、46 项 |\n| [pole_reduction.tex](pole_reduction.tex) | 第 19 节分析第 5 节中的两个分母，在角宽 π/30 的区域排除七项的极点 |'),
  ('全套使用 Python 3.10 以上、','全套使用 Python 3.10 以上、SymPy、'),
  ('python -X utf8 -B higher_cut.py','python -X utf8 -B higher_cut.py\npython -X utf8 -B pole_check.py'),
  ('[日志](higher_cut.log)。','[日志](higher_cut.log)。\n- [pole_check.py](pole_check.py) 检查二次接触、双支所需的虚部下界和已知多体结式的根。使用 SymPy 符号次数检查与 Arb、Acb 球算术。输出见 [日志](pole_check.log)。'))
edit('cone.tex',(r'还须排除所列八项在角宽 $\gamma$ 内的',r'须排除所列八项在角宽 $\gamma$ 内的'),
   ('非虚轴极点。由实轴取值等距不能自动推出此结论。',r'非虚轴极点。第 \ref{poles7} 节将此问题缩至第 $25$ 项的一族三体。'))

