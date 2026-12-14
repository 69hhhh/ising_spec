from PIL import Image
from pathlib import Path
d=Path('tmp/pdfs')
pages=sorted(d.glob('virial_countPage-*.png'))
for j in range(0,len(pages),9):
    y=Image.new('RGB',(1440,680*((len(pages[j:j+9])+2)//3)),(210,217,216))
    for k,f in enumerate(pages[j:j+9]):
        i=Image.open(f)
        y.paste(i,(480*(k%3),680*(k//3)))
    y.save(d/('virial_countsheet%d.png'%(j//9)))


