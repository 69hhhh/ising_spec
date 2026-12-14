from io import BytesIO
from pathlib import Path
import sys
import subprocess
from pypdf import PdfReader,PdfWriter
sys.path.insert(0,str(Path('tmp/pdfs/lib').resolve()))
from reportlab.pdfgen.canvas import Canvas
from PIL import Image, ImageDraw
tmp=Path('tmp/pdfs')
final=Path('output/pdf/ising_mass.pdf')
doc=PdfReader(tmp/'master.pdf')
writer=PdfWriter(clone_from=doc)
for i,pg in enumerate(writer.pages,1):
    w,h=float(pg.mediabox.width),float(pg.mediabox.height)
    data=BytesIO()
    c=Canvas(data,pagesize=(w,h))
    c.setLineWidth(.55)
    c.setStrokeColorRGB(.63,.75,.76)
    c.setFillColorRGB(.14,.29,.37)
    if i>1:
        c.line(71,h-49,w-71,h-49)
        c.setFont('Helvetica-Bold',8)
        c.drawString(71,h-41,'ISING   /   MASS SPECTRUM')
        c.setFont('Helvetica',8)
        c.drawRightString(w-71,h-41,'NEAR-CRITICAL SCALING LIMIT')
    c.line(71,48,w-71,48)
    c.setFont('Helvetica',8)
    c.drawString(71,34,'RESEARCH DRAFT      /      2026-12-13')
    c.setFont('Helvetica-Bold',9)
    c.drawRightString(w-71,34,'%02d    /    %02d'%(i,len(writer.pages)))
    c.showPage()
    c.save()
    data.seek(0)
    pg.merge_page(PdfReader(data).pages[0])
writer.write(final)
t=PdfReader(final)
print(len(t.pages),'pages,',len(t.outline),'outline entries,',sum((len(p['/Annots']) if '/Annots' in p else 0) for p in t.pages),'annotations')
subprocess.run(['pdftoppm','-r','95','-png',str(final),str(tmp/'sheet')],check=True)
subprocess.run(['pdftotext','-layout','-enc','UTF-8',str(final),str(tmp/'content.txt')],check=True)
s=(tmp/'content.txt').read_text('utf-8')
assert '孤立最低质量' in s and '定理 1' in s and '??' not in s
for group in (0,1):
    contact=Image.new('RGB',(3*433,2*610),'#d1dbdf')
    for j in range(5):
        page=1+5*group+j
        im=Image.open(tmp/f'sheet-{page:02}.png')
        im.thumbnail((426,603),Image.Resampling.LANCZOS)
        contact.paste(im,(433*(j%3)+3,610*(j//3)+3))
    contact.save(tmp/f'contact{group}.png')

