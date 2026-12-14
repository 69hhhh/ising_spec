"""Two possible extra atoms tested jointly using the last bycount row.
Run in ising_spec3. Only the new inequalities are checked here.
"""
import sys
from pathlib import Path
base=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(base/'ising_spec1'/'_deps'),str(base/'ising_spec2'),str(base/'ising_spec1')]
sys.argv[1:]=['d']
from by_lower import a, at, rng, need, g, gamma, ah, al, loss

def check():
    err=a('.015754')
    need(loss()<err)
    small=a('12.905')
    long=a('4.96')
    need(ah*long<a('26.47'))
    need(al>0 and ah>al and ah*long-small<a('13.87'))
    j=12905
    cap=26470
    # Grid index of the rightmost possible interval, with both left endpoints counted.
    vals=[(at(rng(i,i+1)/1000)-err).lower() for i in range(j,cap-j+1)]
    low=[vals[0]]
    for b in vals[1:]:low.append(low[-1].min(b))
    single=low[13002-j-1]
    double=min(b+low[-1-i] for i,b in enumerate(vals))
    need(single>a('.795') and double>a('.961'))
    need(a('1539037.059')-a('1539036.272')<a('.795'))
    need(a('13.002')>a('2.436')*ah)
    print('Single and joint strict lower bounds:',single.str(8),double.str(8))
    print('No extra atom <= 13.002. Any two distinct extra directions have mass sum > 4.96 A.')
    B=g;C=2*gamma.cos();D=2*B*(7*gamma).cos();F=1+2*(2*gamma).cos()
    t=a('5.95');c=a('2.976');d=long;eps=a('.00001')
    need(2*c>t and t-1+eps<d and d<5 and t<6*(1-eps))
    need(a('2.978')+10*eps<a('2.98') and a('2.98')<1+C)
    need(2*F<1+C+F and 1+C+F<t and t<4+C and d<4+1 and d-1<4)
    need(d-2<1+C and 2*D+2>t and D+B+2>t and B+2*D>t)
    need(D<a('2.436') and 1+D+a('2.436')<t)
    print('Cut widths and FF thresholds:',(2*F).str(11),(1+C+F).str(11),' < 5.95')

if __name__=='__main__':check()

