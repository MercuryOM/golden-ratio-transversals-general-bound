"""Audit5 standalone proof replay. --archive checks stored counts only for the global stage."""
import sys,os,subprocess as sp,hashlib
from pathlib import Path
if not __debug__:raise RuntimeError("Python assertions must be enabled")
base=Path(__file__).resolve().parent
os.chdir(base)
def verify(log):
    lines=log.strip().splitlines()
    summary=lines.pop()
    prev=18496
    boxes=nodes=near=0
    for level,line in enumerate(lines,5):
        r=line.split()
        assert r[::2]==['level','input','nodes','near','stop','thin','left','maxdepth']
        j,n,t,c,b,f,l,d=map(int,r[1::2])
        assert j==level<=28 and 0<n==prev and l==b+f<=n and 0<=c<=t and d<=150
        boxes+=n;nodes+=t;near+=c;prev=8*l
    assert not prev and near>0
    assert summary==f'PASS S 536870912 target 868675383 radius 532 boxes {boxes} nodes {nodes} local calls {near}'
    print('verified',summary)
if (base/'proof.sha256').exists():
    for line in Path('proof.sha256').read_text(encoding='utf-8-sig').splitlines():
        h,f=line.split(maxsplit=1)
        assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==h,f
sp.run([sys.executable,'-B','check.py','--proof'],check=True)
archive=Path('cover.log').read_text(encoding='utf-8-sig')
verify(archive)
if '--archive' in sys.argv:
    print('Archive mode: no C++ replay. Local arithmetic and stored ledger verified.')
else:
    temp=base/'verify'
    temp.mkdir(exist_ok=True)
    os.environ.update(TMP=str(temp),TEMP=str(temp))
    os.environ.setdefault('OMP_NUM_THREADS','6')
    exe=temp/'verify.exe'
    sp.run(['g++','-std=c++20','-O3','-Wall','-Wextra','-fopenmp','-fsanitize=signed-integer-overflow','-fsanitize-undefined-trap-on-error','cover.cpp','-o',exe],check=True)
    log=sp.run([exe],stdout=sp.PIPE,check=True,text=True).stdout
    (temp/'cover.log').write_text(log,encoding='utf8')
    verify(log)
    print('same per-level counts as reference:',archive.splitlines()==log.splitlines())
    print('PASS full computation. The written geometric arguments require a separate review.')
