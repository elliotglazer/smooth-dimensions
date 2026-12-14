"""Recompute the integral E2 page and the certified applications at three."""
from hashlib import sha256
from pathlib import Path
import os, subprocess, sys, time

if not __debug__:
    raise SystemExit('Run with assertions on')
base=Path(__file__).resolve().parent
tmp=Path.cwd()
if base==tmp or any(tmp.iterdir()):
    raise SystemExit('Run from an empty scratch directory')
threads=str(int(os.environ.get('CHECK_THREADS','2')))
start=time.monotonic()
def run(*args):
    print('running',*(str(x) for x in args),flush=True)
    subprocess.run(args,check=True)
def check(name,expect):
    got=sha256(Path(name).read_bytes()).hexdigest()
    print(name,got,flush=True)
    assert got==expect,(name,got,expect)
def py(name,*args):
    run(sys.executable,'-B',base/(name+'.py'),*args)
print(sys.version,flush=True)
run('g++','--version')
for f in ['res','smith']:
    run('g++','-std=c++20','-O3','-Wall','-Wextra','-fopenmp',base/(f+'.cpp'),'-o',f)
py('law')
check('law.dat','5db1bec5b809421d376813621eb1673ca7d84ba970a273ba6da257d1dd133d53')
run('./res','304',threads,'data')
run('./smith','data',threads)
check('data/coh.dat','fddd8056a261d8db61ab7aa4fd8f5a94b799faa938e5a400d1121edccfc8f3d9')
py('convert','data')
check('data/fast.json','7c7f8afc741317dbf346c925b517f7f37658800519eb231d0dfaf7a5cdfbd67a')
for test in ['products','rank140','rank284']:
    py(test,'data/fast.json')
print('BP checks finished, seconds',round(time.monotonic()-start,1),flush=True)
