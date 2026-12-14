"""Bundle the compiled drafts, with chapter outlines and isolated link targets."""
from pathlib import Path
from pypdf import PdfReader, PdfWriter
from pypdf.generic import NameObject, TextStringObject

pdf = Path(__file__).resolve().parent / 'output' / 'pdf'
main = ['golden', 'vertex', 'response']
earlier = ['m2_plane','mass_ratio','bba_strip','shell_pairing','second_shell',
           'mixed_shell','transition','subthreshold','shell_charge','mixed_poles',
           'twist','isolate','fusion','continuation']
basis = ['ising_mass','ising_e8','ising_currents']


def prefix_targets(r, prefix):
    def rename(node):
        node = node.get_object()
        for child in node.get('/Kids', []):
            rename(child)
        if '/Names' in node:
            names=node['/Names']
            for j in range(0, len(names), 2):
                names[j] = TextStringObject(prefix+str(names[j]))
        if '/Limits' in node:
            limits=node['/Limits']
            for j in range(len(limits)):
                limits[j]=TextStringObject(prefix+str(limits[j]))

    def action(node):
        node=node.get_object()
        if '/Dest' in node and isinstance(node['/Dest'],str):
            node[NameObject('/Dest')]=TextStringObject(prefix+node['/Dest'])
        if '/A' in node:
            a=node['/A']
            if a.get('/S')=='/GoTo' and isinstance(a['/D'],str):
                a[NameObject('/D')]=TextStringObject(prefix+a['/D'])

    def bookmark(node):
        while node:
            node=node.get_object()
            action(node)
            if '/First' in node:
                bookmark(node['/First'])
            node=node.get('/Next')
    root=r.trailer['/Root']
    rename(root['/Names']['/Dests'])
    if '/Outlines' in root:
        bookmark(root['/Outlines'].get('/First'))
    for page in r.pages:
        for link in page.get('/Annots', []):
            action(link)


def internal(r):
    named=r.named_destinations
    pages={p.indirect_reference.idnum:i for i,p in enumerate(r.pages)}
    links=[]
    for i,p in enumerate(r.pages):
        for obj in p.get('/Annots', []):
            obj=obj.get_object()
            d=obj.get('/Dest')
            if '/A' in obj and obj['/A'].get('/S')=='/GoTo':
                d=obj['/A']['/D']
            if d is not None:
                if isinstance(d,str):
                    d=named[d].dest_array
                links.append((i,pages[d[0].idnum]))
    return sorted(links)


def make(keys, output, title):
    writer=PdfWriter()
    writer.add_metadata({'/Title':title, '/Subject':'磁性近临界 Ising 模型，计算机辅助研究稿，待独立审阅'})
    expected=[]
    chapters=[]
    for i,key in enumerate(keys):
        base=pdf if key not in basis else pdf.parents[2]/'ising_spec'/'output'/'pdf'
        r=PdfReader(base/(key+'.pdf'))
        prefix=f'doc{i+1:02d}-'
        prefix_targets(r,prefix)
        page0=len(writer.pages)
        chapters.append(page0)
        expected.extend((a+page0,b+page0) for a,b in internal(r))
        part=['主稿','补稿一','补稿二'][i] if i<3 else ('基础稿' if key in basis else '前稿')
        caption=f'{part}  ·  {r.metadata.title}'
        writer.append(r, outline_item=caption)
        if len(writer.pages)!=page0+len(r.pages):
            raise ArithmeticError(key)
    writer.page_mode='/UseOutlines'
    path=pdf/output
    with path.open('wb') as f:
        writer.write(f)
    check=PdfReader(path)
    if internal(check)!=sorted(expected):
        raise ArithmeticError('unexpected link target')
    if [check.get_destination_page_number(z) for z in check.outline if not isinstance(z,list)]!=chapters:
        raise ArithmeticError('unexpected outline')
    print(output, len(check.pages), 'pages;',len(expected),'links checked; chapter start pages',
          [k+1 for k in chapters])


if __name__=='__main__':
    make(main,'golden_proof.pdf','第二质量比与黄金分割 · 主稿及两篇补稿')
    make(main+earlier+basis,'golden_review.pdf','第二质量比与黄金分割 · 含历次前稿的审阅合订本')

