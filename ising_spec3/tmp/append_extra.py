from pathlib import Path
p=Path('pole_check.py')
s=p.read_text(encoding='utf-8')
s=s.replace('def checks():',"""def extended_cone():
    import cone
    R=cone.R
    assert R(5)[0]==cone.I[7]
    assert R(2)[3]==R(3)[1]==R(5)[0]
    assert R(1)[3]==cone.I[3] and R(2)[1]==cone.I[5] and R(4)[0]==cone.I[6]
    assert cone.A[7]==(0,0,0,1,0,1,1,0)
    for k in range(30):
        assert sum(R(k)[0][j] for j in (3,5,6))-R(k+1)[0][7]==(R(k-1)[0][7] if k else 0)
        assert sum(R(k+1)[0][j] for j in (3,5,6))-R(k)[0][7]==R(k+2)[0][7]
    angles=[k for k in range(1,30) for _ in range(R(k)[0][7])]
    assert angles==[5,7,9,11,13,15,15,17,19,21,23,25]
    g=a.pi()/30
    q=2*(2*g).cos()*sum((k*g).sin() for k in angles)
    bound=a('19.05369')
    assert 2*(3*g).cos()>a('.06') and q>bound
    assert 100*bound>1905 and (100*bound).log()>a('7.55') and 100*bound**2>36304
    print('Extended column checks PASS, lower estimate',q.str(13))

def checks():""").replace('    degree_four()\n','    extended_cone()\n    degree_four()\n')
s=s.replace('zero=P([])\n','').replace('    from math import ceil,log2','    from math import ceil,log2')
p.write_text(s,encoding='utf-8')
p=Path('pole_reduction.tex')
s=p.read_text(encoding='utf-8').replace('19.0536','19.05369').replace('第八行最小、最大角标为','这里按递推 $R_{-1}=-1$。第八行最小、最大角标为')
p.write_text(s,encoding='utf-8')
p=Path('README.md')
s=p.read_text(encoding='utf-8').replace('即使这一点解决，分类仍允许非平凡的有限因子。','即使保留此例外，必要形式也只多出第八行按 ±(1+d) 成对平移，其中 0<d<1。这要求列实部大于 7.55 且式 (19.1) 里的 |z|<1/1905。分类仍允许非平凡的有限因子。')
p.write_text(s,encoding='utf-8')

