import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__)); HOME = _os.path.abspath(_os.environ.get('GSL_HOME', 'gsl-2.9')); W = _os.path.abspath(_os.environ.get('GSL_WORK', 'gsl-work'))
import sys,os,json,re,pickle,subprocess
sys.path.insert(0,HERE); from gen import *; import pp
os.chdir(HOME)
TH={n:'_test.c' for n in 'gsl_test gsl_test_rel gsl_test_abs gsl_test_factor gsl_test_int gsl_test_str gsl_test_verbose gsl_test_summary'.split()}
import glob
def dirs():
    inc=set(); r={}
    import glob
    for f in glob.glob('*/**/*.[ch]',recursive=True):
        for m in re.findall(r'^\s*#\s*include\s*"([^"]+\.c)"',open(f,errors='ignore').read(),re.M):
            p=os.path.normpath(os.path.join(os.path.dirname(f),m)); (inc.add(p) if not m=='test.c' else None)
    for f in sorted(glob.glob('*/**/test*.c',recursive=True)):
        d=f.split('/')[0]
        if d in('gsl','gslinc','doc','test','bst','cblas','ntuple','const','ieee-utils','err','block') or f in inc or f.endswith(('_source.c','test_static.c')): continue
        r.setdefault(d,[]).append(f)
    r['multifit']=[f for f in r['multifit'] if f=='multifit/test.c' or 'main' in f] if 'multifit' in r else []
    return r
def go(d,fs,own,L):
    ext=dict(own); ext.update(TH); lst=[]
    for f in fs:
        _,e=pp.go(f)
        if e: print(f,e); continue
        lst.append(f)
    o2,_=owners(lst); ext.update({k:v for k,v in o2.items() if k not in HAND})
    types={}; n=0; mut=set(MUT)
    for f in lst:
        for q in load(f).ext:
            if isinstance(q,A.Decl) and 'extern' in (q.storage or []) and isinstance(q.type,A.TypeDecl) and q.name in o2 and 'const' not in (q.quals or []): mut.add(q.name)
    for f in lst:
        u=Unit(f,load(f),ext,{'skip':lambda n:False if n in o2 else skip(n),'mutable':mut,'testing':True}).run()
        if u.skipped: print('SKIP',f,u.skipped[:6])
        try: t=source(u,f,types)
        except SyntaxError as e: print('SYNTAX',e); continue
        p=modpath(f); q=os.path.join(W + '/out/gsl',*p[:-1]); os.makedirs(q,exist_ok=True); open(os.path.join(q,p[-1]+'.py'),'w').write(t); n+=len(u.fcode)
        for i in range(len(p)):
            z=os.path.join(W + '/out/gsl',*p[:i],'__init__.py'); os.path.exists(z) or open(z,'w').write('')
    # structures seen only in tests stay local
    return n
if __name__=='__main__':
    own,L=pickle.load(open(W + '/own.pkl','rb')); shutil.copy(HERE + '/_test.py',W + '/out/gsl/_test.py')
    R=dirs(); sel=sys.argv[1:] or list(R); json.dump(R,open(W + '/testfiles.json','w'))
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(2) as ex:
        fu={d:ex.submit(go,d,R[d],own,L) for d in sel}
        for d in sel:
            try: print(d,len(R[d]),fu[d].result())
            except Exception as e: import traceback; print(d,'ERR',repr(e)[:300])
