from pathlib import Path
base=Path("vir8_test.py").read_text(encoding="utf-8-sig")
base=base[:base.index('def verify():')]
base=base.replace("The heat polynomial and two Jacobi factors for the extended virial count.","Tests for the three-particle bound. Argument a, b or c.").replace("t.s0,t.x0=a(9),a('.28')",'''import sys
tag=sys.argv[1] if len(sys.argv)>1 else "a"
ix="abc".index(tag)
name="by"+tag+"2"
cut=a(["17.14","17.62","17.88"][ix])
limit=cut-a(".54")
t.s0,t.x0,t.dt,t.t0=a(9),a('.205'),a('.16'),a('1.03')''').replace("'data/vir8_f.txt'","('data/'+name+'_f.txt')").replace("'data/vir8_v%d.txt'%j","'data/'+name+'_v%d.txt'%j").replace('==6 and','==8 and').replace('while len(v)<6','while len(v)<8').replace('bernstein(5)','bernstein(7)').replace('range(6)','range(8)').replace('L[:32]','L[:34]')
base=base[:base.index('b0=a(')]+'''b0=a(['.0000081','.00000265','.00000141'][ix])
b1=dummy=a('.000002')
b2=a('.000002')
d1=a(['.00418','.00228','.00159'][ix])
d2=a(['.00439','.00276','.00212'][ix])
b3=a(['.00000175','.00000096','.00000071'][ix])
'''+base[base.index('X=Poly'):]
base=base.replace('b1=dummy=','b1=')
Path("by_test.py").write_text(base,encoding="utf-8")

