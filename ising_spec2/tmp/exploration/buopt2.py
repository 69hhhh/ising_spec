from pathlib import Path
src2=Path('tmp/exploration/buopt.py').read_text(encoding='utf-8-sig').rsplit("if __name__",1)[0]
src2=src2.replace("n2,14,8,.12,c2,p2,8","n2,14,8,.12,c2,p2,6").replace('240,63','231,49').replace('730,175','710,118').replace('13500','12600').replace('.5,140,0','.31,127,0').replace('exploration/op','exploration/op2_')
exec(src2)
if __name__=='__main__':
    for c1,c2 in [(14.12,14.10),(14.25,14.125),(14.15,14.2),(14.2,14.05)]:
        run(10.68,c1,c2,.25,p2=0)


