from pathlib import Path
import hashlib,subprocess as s,zipfile,json,os,shutil
os.chdir(Path(__file__).resolve().parent)
exe=shutil.which('openssl') or r'D:\Program Files\Git\usr\bin\openssl.exe'
def openssl(*args):
    return s.check_output([exe,'ts',*args]).decode()
def sha(b):return hashlib.sha256(b).hexdigest()
def check(d):
    m=d+'.json'
    for flag,f in [('-queryfile',d+'.tsq'),('-data',m)]:
        print(openssl('-verify',flag,f,'-in',d+'.tsr','-CAfile','roots.pem').strip())
    files=json.loads(Path(m).read_bytes())
    with zipfile.ZipFile(d+'.zip') as z:
        if {n:sha(z.read(n)) for n in z.namelist()}!=files:raise ValueError(d)
    print(d,len(files),'files OK',sha(Path(m).read_bytes()))
if __name__=='__main__':
    for d in ['ising_spec','ising_spec1','ising_spec2','ising_spec3','ising_spec4','ising_spec5']:check(d)
