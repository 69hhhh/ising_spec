from pathlib import Path
p=Path("vir8_lower.py").read_text(encoding="utf-8-sig").replace("vir8_test","by_test")
p=p[:p.index('    need(h-a(')]+"    return p,e\n"+p[p.index('@lru_cache'):p.index('def extra')].replace('26)','30)')
Path("by_lower.py").write_text(p,encoding='utf-8')

