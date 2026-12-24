import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__)); HOME = _os.path.abspath(_os.environ.get('GSL_HOME', 'gsl-2.9')); W = _os.path.abspath(_os.environ.get('GSL_WORK', 'gsl-work'))
import json,os,subprocess,sys,pickle
from concurrent.futures import ProcessPoolExecutor
os.chdir(HOME)
def pre(f,extra=()):
    d=os.path.dirname(f) or '.'
    r=subprocess.run(['gcc','-E','-nostdinc','-D__extension__=','-D__attribute__(x)=','-D__inline__=','-D__volatile__=','-DHAVE_CONFIG_H',*extra,'-I' + HERE + '/fake','-I.','-Igslinc','-I'+d,'-Ispecfunc',f],capture_output=True,text=True)
    if r.returncode: return None,r.stderr[:300]
    return r.stdout,None
def go(f):
    from pycparser import c_parser
    t,e=pre(f)
    if e: return f,'PP '+e
    try: ast=c_parser.CParser().parse(t,f)
    except Exception as x: return f,'PARSE '+str(x)[:200]
    p=W + '/ast/'+f.replace('/','_')+'.pkl'; sys.setrecursionlimit(100000); pickle.dump(ast,open(p,'wb')); return f,None
if __name__=='__main__':
    os.makedirs(W + '/ast',exist_ok=True); L=sys.argv[1:] or json.load(open(W + '/tus.json'))
    with ProcessPoolExecutor(3) as ex: R=list(ex.map(go,L,chunksize=8))
    bad=[r for r in R if r[1]]; print(len(R),'bad',len(bad)); [print(b) for b in bad[:15]]
