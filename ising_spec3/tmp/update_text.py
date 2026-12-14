from pathlib import Path
def edit(name,*pairs):
    p=Path(name)
    t=p.read_text(encoding='utf-8-sig')
    for a,b in pairs:
        assert a in t,a
        t=t.replace(a,b)
    p.write_text(t,encoding='utf-8')
edit('amplitudes.py',("'44','36'","'44','36','45','46'"),
     ("mass[i]+mass[j]<5.23","mass[i]+mass[j]<5.645 and (i,j)!=(2,7)"),
     ('spec3_draft_with_CDD=10','spec3_draft_with_CDD=12'),('formal_bootstrap=19','formal_bootstrap=17'))
edit('reproduce.ps1',('"large_cut", "amplitudes"','"large_cut", "higher_cut", "amplitudes"'))
edit('matrix.tex',
     (r'合并命题 \ref{p:phys} 与后文命题 \ref{p:cg} 后仍须处理下列 $20$',r'合并命题 \ref{p:phys}、\ref{p:cg}、\ref{p:higher} 后仍须处理下列 $18$'),
     (' F&D,F',' F&F'),(' G&D,F,G',' G&F,G'),('上表其余十九个','上表其余十七个'))
edit('main.tex',
     (r'\end{itemize}',r'''\item 第 \ref{ext2}--\ref{higher} 节加入 $AB$ 双列，将谱窗推到 $5.645$，用 $D$ 旁观得到 $DF,DG$，共十八个无序对。
\end{itemize}'''),
     (r'\end{document}',r'''\clearpage
\input{seam_extra}
\clearpage
\input{higher_cut}
\end{document}'''))
edit('README.md',
     ('40 页研究稿','研究稿'),('16 个无序对','18 个无序对'),('其余 19 个','其余 17 个'),
     ('本卷续推 10 项','本卷续推 12 项'),('35，44，36 |','35，44，36，45，46 |'),
     ('仅有代数公式的 19 项 | 45，55，46，56','仅有代数公式的 17 项 | 55，56'),
     ('上三角表 |\n\n| [extension','上三角表 |\n| [extension'),
     ('## 复算', '''| [seam_extra.tex](seam_extra.tex) | 第 17 节纳入 AB、BA 双列的圆柱低能计数。将有限谱窗由 5.23 延伸到严格 5.645 以下 |
| [higher_cut.tex](higher_cut.tex) | 第 18 节分离 DF、DG 的双输入与 ACD、BBD 的三输入，包括未知 AAAY。第四粒子旁观得到第 45、46 项 |

## 复算'''),
     ('零点列分类 |\n\n| [seam_extra','零点列分类 |\n| [seam_extra'),
     ('python -X utf8 -B large_cut.py','python -X utf8 -B large_cut.py\npython -X utf8 -B higher_cut.py'),
     ('[日志](large_cut.log)。','[日志](large_cut.log)。\n- [higher_cut.py](higher_cut.py) 核对两组新增通道的阈值、首项提升、导数秩、四项商代数的维数及剩余系统。AAAAB 系统在加权次数 27 得到常数。输出见 [日志](higher_cut.log)。'))

