from pathlib import Path
p=Path('by_lower.py')
s=p.read_text(encoding="utf-8-sig").replace("from math import isqrt\n","")
s=s[:s.index("    m=10**8")]+'''    end=[12310,12570,12750,12905][ix]
    m=min(at(rng(i,i+1)/1000).lower() for i in range(11840,end))-ell
    print("extra through",end,"minimum",m.str(15),flush=True)
    return m
'''+s[s.index('if __name__'):].replace("1,13.86]","1,13.87]")
s=s.replace("654,13.86]","654,13.87]")
s=s.rstrip()+'''
    need(u0>a(["1826775.037","1534938.281","1460430.099","1539036.272"][ix]))
    need(T>a(["3.243","1.903","1.353",".974"][ix]))
    need(ah*2*g*(7*gamma).cos()<a("12.84") and al*2*g*(7*gamma).cos()>a("12.8"))
    need(al*(1+g)>a("13.87") and al*2*g>a("17.16"))
    need(2*g*al*a(".31").cosh()>a("18.07"))
    need(ah*(g+2*g*gamma.cos())/2<a("12.905"))
'''
p.write_text(s,encoding="utf-8")
p=Path('by_upper.py')
s=p.read_text(encoding="utf-8-sig").replace("import estimate, getHV, schur, diag, w","import estimate")
s=s.rstrip()+'''
    need(U<a(["1826777.403","1534939.924","1460431.342","1539037.059"][ix]))
'''
p.write_text(s,encoding="utf-8")
p=Path('by_test.py')
s=p.read_text(encoding="utf-8-sig").replace('    top=a("6000000")','''    Y=(2*exp(-s*(cut-e0))-1).acos()
    Y0=(2*exp(-s*(cut-a(".18")-e0))-1).acos()
    need(Y-Y0>a(".01132") and Y<a("2.18"))
    need(((a("2.18")+.06)/2).cos()**2>exp(a("-1.68")))
    need((1+2*exp(s*e0)).acosh()<a("2.24"))
    first=4*exp(a("1.68")*8)/(35*A.pi()*(a("9.75")*2048*a(".000156"))**35)
    need(first*6000000*exp(a("1.03")*9+s*e0*8)*4/2048<a(".0026"))
    top=a("6000000")''').replace('2.18")+.06','2.18")+a(".06")')
p.write_text(s,encoding="utf-8")
p=Path('reproduce.ps1')
s=p.read_text(encoding="utf-8-sig").replace("'vir8_lower'){","'vir8_lower','by_twist'){").replace("    if($Typeset){",'''    foreach($case in 'a','b','c','d'){
        foreach($item in 'by_test','by_upper','by_lower'){
            Invoke-IsingProofCheck "$item.py" "${item}_$case.log" @($case)
        }
    }
    if($Typeset){''')
p.write_text(s,encoding="utf-8-sig")

