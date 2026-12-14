"""Build the typeset companion. Dependencies as in tmp/pdfs/finish.py."""
from io import BytesIO
from pathlib import Path
import os
import subprocess
import sys
from tempfile import TemporaryDirectory

from pypdf import PdfReader, PdfWriter

BASE = Path(__file__).resolve().parent
os.chdir(BASE)
TMP = BASE/'tmp'/'pdfs'
TMP.mkdir(exist_ok=True,parents=True)
sys.path.insert(0,str(TMP/'lib'))
from reportlab.pdfgen.canvas import Canvas

OUT = BASE/'output'/'pdf'/'ising_currents.pdf'
OUT.parent.mkdir(exist_ok=True,parents=True)


def compile_source(temp):
    (temp/'main.tex').write_text(r'\def\OverlayPDF{1}\input{ising_currents.tex}',encoding='utf-8')
    for _ in range(3):
        proc = subprocess.run(['xelatex','-interaction=nonstopmode','-halt-on-error',
                               '-output-directory='+str(temp),str(temp/'main.tex')],
                              stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        if proc.returncode:
            raise RuntimeError(proc.stdout.decode('utf-8',errors='replace')[-1900:])
    log = (temp/'main.log').read_text('utf8',errors='replace')
    for term in ['Overfull','Missing character','undefined references','undefined citations','multiply defined']:
        if term in log:
            start = log.index(term)
            raise ValueError(log[start:start+500])
    return PdfReader(temp/'main.pdf')


def publish(doc,temp):
    writer = PdfWriter(clone_from=doc)
    n = len(writer.pages)
    if n != 23:
        raise RuntimeError(f'Expected 23 pages, found {n}. Inspect pagination.')
    for i,page in enumerate(writer.pages,1):
        w,h = float(page.mediabox.width),float(page.mediabox.height)
        data = BytesIO()
        c = Canvas(data,pagesize=(w,h))
        c.setLineWidth(.55)
        c.setStrokeColorRGB(.63,.75,.76)
        c.setFillColorRGB(.14,.29,.37)
        if i>1:
            c.line(68,h-47,w-68,h-47)
            c.setFont('Helvetica-Bold',8)
            c.drawString(68,h-39,'ISING   /   EUCLIDEAN WARD IDENTITIES')
            c.setFont('Helvetica',8)
            label = ('CRITICAL SPIN FIELD' if i <= 7 else 'MAGNETIC PERTURBATION' if i <= 13 else 'SPECTRAL ANALYSIS' if i <= 21 else 'SCOPE AND REFERENCES')
            c.drawRightString(w-68,h-39,label)
        c.line(68,47,w-68,47)
        c.setFont('Helvetica',8)
        c.drawString(68,33,'RESEARCH DRAFT      /      2026-12-13')
        c.setFont('Helvetica-Bold',9)
        c.drawRightString(w-68,33,f'{i:02d}    /    {n:02d}')
        c.showPage()
        c.save()
        data.seek(0)
        page.merge_page(PdfReader(data).pages[0])
    candidate = temp/'checked.pdf'
    writer.write(candidate)
    doc = PdfReader(candidate)
    subprocess.run(['pdftotext','-layout','-enc','UTF-8',str(candidate),str(temp/'checked.txt')],check=True)
    txt = (temp/'checked.txt').read_text('utf8')
    for phrase in ('八个欧氏','两种次序的留数','从径向误差到时间反射范数','严格上界'):
        if phrase not in txt:
            raise ValueError(f'Missing {phrase}')
    if '??' in txt or len(doc.pages)!=n:
        raise ValueError('Check cross-references and page count.')
    print('Pages:',n,'outline items:',len(doc.outline),'annotations:',sum((len(p['/Annots']) if '/Annots' in p else 0) for p in doc.pages))
    candidate.replace(OUT)


if __name__ == '__main__':
    with TemporaryDirectory(dir=TMP) as d:
        publish(compile_source(Path(d)),Path(d))
    print(OUT)
