"""Round 6 replay. The default only checks the archive and local arithmetic."""
from pathlib import Path
import hashlib, argparse, subprocess, sys

if not __debug__: raise RuntimeError("Python assertions are required")
here=Path(__file__).resolve().parent
out=here/'recomputed'
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def run(args,log=None):
    print('>',*map(str,args),flush=True)
    if log is None:
        subprocess.run(args,cwd=here,check=True)
    else:
        with log.open('wb') as fp:
            p=subprocess.Popen(args,cwd=here,stdout=subprocess.PIPE)
            for line in p.stdout:
                sys.stdout.buffer.write(line);sys.stdout.buffer.flush()
                fp.write(line)
            if p.wait()!=0:raise RuntimeError('nonzero exit code')
def py(name,*args):
    run([sys.executable,'-B',here/name,*args])
def build(name):
    exe=out/(name+'.exe')
    flags=['-std=c++20','-O3','-march=native','-DVALIDATE',
           '-fsanitize=signed-integer-overflow','-fsanitize-undefined-trap-on-error']
    if name=='inner':flags.append('-fopenmp')
    run(['g++',*flags,here/(name+'.cpp'),'-o',exe])
    return exe

ap=argparse.ArgumentParser()
ap.add_argument('--full',action='store_true',help='redo both continuous covers')
ap.add_argument('--regular',action='store_true',help='also compile the regular control')
ap.add_argument('--threads',type=int,default=5)
cfg=ap.parse_args()
assert 1<=cfg.threads<=64
for row in (here/'SHA256.txt').read_text(encoding='utf-8-sig').splitlines():
    h,path=row.split(maxsplit=1)
    assert digest(here/path)==h.lower(),path
print("PASS archive SHA256",flush=True)
py('constants.py')
py('trace.py')
if cfg.full or cfg.regular:
    out.mkdir(exist_ok=True)
    py('regular.py',out)
if cfg.full:
    run([build('outer'),out/'outer.tree'],out/'outer.log')
    run([build('inner'),out/'outer.tree',out/'inner.tree',str(cfg.threads)],out/'inner.log')
    py('trace.py',out)
    for name in ('outer.tree','inner.tree'):
        old=(here/name).read_text(encoding='ascii').splitlines()
        new=(out/name).read_text(encoding='ascii').splitlines()
        if old!=new: raise RuntimeError(f'{name} differs, inspect the new run before accepting it')
    print("PASS full rerun including both manifests")
else:
    print("QUICK PASS. Local arithmetic and saved parameter trees checked. Global geometry NOT rerun.")

