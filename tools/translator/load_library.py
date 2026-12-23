import sys, glob, os, collections
from emit import *
base = os.path.join(os.environ.get('SLATEC_HOME', 'slatec'), '')
lib = Lib(); err = []
for f in sorted(glob.glob(base+'src/*.f'))+sorted(glob.glob(base+'chk/*.f')):
    try:
        for u in parse_file(open(f, errors='replace').read()): u.file = f; lib.add(u)
    except Exception as e: err.append((os.path.basename(f), type(e).__name__, str(e)[:150]))
print(len(lib.units), 'units; parse errors', len(err)); print(*err[:25], sep='\n')
m = 0
for u in lib.units.values(): restructure(u.body); 
print('restructured', sum(1 for u in lib.units.values() if any(refs(u.body).values())), 'still have gotos')
lib.analyse()
