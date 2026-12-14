"""Assemble the review edition, retain the original page contents and resolve links locally."""
from pathlib import Path
import re
from hashlib import sha256
from pypdf import PdfReader, PdfWriter
from pypdf.generic import ArrayObject, NameObject, DictionaryObject

home=Path(__file__).resolve().parent
out=home/'output'/'pdf'
order=next(t for t in (home/'reproduce.ps1').read_text(encoding='utf-8-sig').splitlines() if 'foreach($paper in ' in t)
papers=re.findall(r'"([a-z0-9_]+)"',order)
assert papers[-1]=='eight_masses' and len(set(papers))==len(papers)
papers=['eight_masses']+papers[:-1]+['golden_review']
groups={
    'eight_masses':'总证明与核查说明',
    'spectrum':'一　前四个磁化原子',
    'two_channels':'二　混合函数与第一粒子散射',
    'ad4_region':'三　物理谱投影与阈值',
    'abb':'四　第五、第六个磁化原子',
    'ab_global':'五　相位与第三质量外腿',
    'noise':'六　四倍阈值以下的谱分解',
    'acf':'七　第七个磁化原子',
    'seam2':'八　五倍阈值以下的谱分解与计数',
    'bb_phase':'九　第二与第六质量的融合和极点判据',
    'bg_known':'十　非实极点与第八个磁化原子',
    'golden_review':'附录　黄金分割、最低质量与局部守恒流'
}
main={'spectrum','third_pole','visible4','visible5','visible6','visible7','visible8','bg_strip','bg_anchors','bg_dd','dd_eight'}
def copy_outline(reader,writer,entries,parent,start):
    prev=parent
    for it in entries:
        if isinstance(it,list):
            copy_outline(reader,writer,it,prev,start)
        else:
            page=reader.get_destination_page_number(it)
            assert page>=0
            prev=writer.add_outline_item(it.title,start+page,parent=parent,is_open=False)
def build():
    writer=PdfWriter()
    writer.add_metadata({'/Title':'磁性 Ising 标度极限的八个质量原子 · 审阅合订本',
                         '/Subject':'研究证明及其所引分篇，尚待独立复核'})
    writer.page_mode='/UseOutlines'
    sections=[]
    bounds=[]
    content_hash=[]
    links=0
    for i,paper in enumerate(papers):
        appendix=paper=='golden_review'
        name=('../ising_spec1/' if appendix else '')+'output/pdf/'+paper+'.pdf'
        reader=PdfReader(home/name)
        start=len(writer.pages)
        stop=start+len(reader.pages)
        title=reader.metadata.title
        if paper in groups:
            h=groups[paper]
            group=writer.add_outline_item(h,start,is_open=(i==0),bold=True,color=(.02,.35,.33))
            sections+=['','## '+h,'','| 合订本页序 | 篇名与分篇 PDF | 原稿 |','|---:|---|---|']
        node=group
        if not appendix and i:
            node=writer.add_outline_item(f'{i:03d}　{title} · {paper}',start,parent=group,bold=paper in main,is_open=False)
        source='[原目录](../ising_spec1/README.md)' if appendix else f'[{paper}.tex]({paper}.tex)'
        sections.append(f'| {start+1}–{stop} | [{title}]({name}) | {source} |')
        # Clone pages first. Hyperref repeats Doc-Start and equation names across documents.
        # Replace named actions with physical destinations prior to copying their annotations.
        copies=[writer.add_page(p,excluded_keys=['/Annots']) for p in reader.pages]
        targets=reader.named_destinations
        for old,new in zip(reader.pages,copies):
            content_hash.append(sha256(old.get_contents().get_data()).digest())
            anns=ArrayObject()
            for ref in old.get('/Annots') or []:
                src=ref.get_object()
                assert src['/Subtype']=='/Link'
                item=DictionaryObject({key:value for key,value in src.items() if key not in ['/P','/A','/Dest']})
                action=src['/A']
                if action['/S']=='/GoTo':
                    d=targets[action['/D']]
                    j=reader.get_destination_page_number(d)
                    assert 0<=j<len(copies)
                    item[NameObject('/Dest')]=ArrayObject([copies[j].indirect_reference,*d.dest_array[1:]])
                    links+=1
                else:
                    assert action['/S']=='/URI'
                    item[NameObject('/A')]=action
                anns.append(writer._add_object(item.clone(writer)))
            if anns:new[NameObject('/Annots')]=anns
        copy_outline(reader,writer,reader.outline,node,start)
        bounds.append((start,stop))
        if i in (0,1) or paper in main or appendix:print(paper,start+1,stop,flush=True)
    path=out/'eight_review.pdf'
    with path.open('wb') as f:writer.write(f)
    check=PdfReader(path)
    assert len(check.pages)==stop and len(check.outline)>=len(groups)
    ids={p.indirect_reference.idnum:i for i,p in enumerate(check.pages)}
    count=0
    for a,b in bounds:
        for j in range(a,b):
            assert content_hash[j]==sha256(check.pages[j].get_contents().get_data()).digest()
            for ref in check.pages[j].get('/Annots') or []:
                link=ref.get_object()
                if '/Dest' in link:
                    dst=ids[link['/Dest'][0].idnum]
                    assert a<=dst<b
                    count+=1
    assert links==count
    print('pages verified',stop,'internal links checked',count,'PASS')
    idx=['# 八个质量原子审阅本索引','',
         f'[审阅合订本](output/pdf/eight_review.pdf) 共 {stop} 页。表中为 PDF 页序，各篇保留独立页码和公式号。历史稿的进度说明仅适用于该篇。',
         '', '[总证明](output/pdf/eight_masses.pdf) · [复算说明](README.md) · [合订脚本](build_eight_review.py)']
    (home/'eight_review_index.md').write_text(chr(10).join(idx+sections)+chr(10),encoding='utf-8')
if __name__=='__main__':build()



