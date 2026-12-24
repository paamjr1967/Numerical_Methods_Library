import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__)); HOME = _os.path.abspath(_os.environ.get('GSL_HOME', 'gsl-2.9')); W = _os.path.abspath(_os.environ.get('GSL_WORK', 'gsl-work'))
import re,os,glob,json
os.chdir(HOME)
dirs=[d for d in sorted(os.listdir('.')) if os.path.isdir(d) and d not in('gsl','gslinc','doc','m4','test','autom4te.cache')]
fs=[f for d in dirs for f in glob.glob(d+'/**/*.c',recursive=True)]
inc=set()
for f in fs+glob.glob('*/**/*.h',recursive=True):
    for m in re.findall(r'^\s*#\s*include\s*"([^"]+\.c)"',open(f,errors='ignore').read(),re.M):
        for b in (os.path.dirname(f),'.', os.path.dirname(os.path.dirname(f))):
            p=os.path.normpath(os.path.join(b,m))
            if os.path.exists(p): inc.add(p); break
tu=[f for f in fs if f not in inc and not os.path.basename(f).startswith('test') and not f.endswith('_source.c')]
json.dump(tu,open(W + '/tus.json','w')); print(len(tu)); print([f for f in tu if 'fallback' in f or 'ieee' in f or 'kernels' in f])
