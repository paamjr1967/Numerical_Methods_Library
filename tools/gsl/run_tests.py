import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__)); HOME = _os.path.abspath(_os.environ.get('GSL_HOME', 'gsl-2.9')); W = _os.path.abspath(_os.environ.get('GSL_WORK', 'gsl-work'))
import sys,importlib,types,time,builtins,json,traceback,signal
sys.path.insert(0,W + '/out'); sys.setrecursionlimit(5000)
d=sys.argv[1]; lim=int(sys.argv[2]) if len(sys.argv)>2 else 280
R=json.load(open(W + '/testfiles.json'))[d]; from gsl import _test,_err,_rt
ms=[]; miss=set(); bad={}
def imp(f):
    p=f[:-2].replace('-','_').split('/'); p=p if len(p)==1 else p[:1]+[x+'_' for x in p[1:-1]]+p[-1:]; return importlib.import_module('gsl.'+'.'.join(p))
for f in R: ms.append(imp(f))
def names(c):
    s=set(c.co_names)
    for k in c.co_consts:
        if isinstance(k,types.CodeType): s|=names(k)
    return s
def noop(*a): return None
for m in ms:
    for v in list(vars(m).values()):
        if isinstance(v,types.FunctionType) and v.__module__==m.__name__:
            import dis
            for i in dis.get_instructions(v):
                if i.opname=='LOAD_GLOBAL' and not hasattr(m,i.argval) and not hasattr(builtins,i.argval): miss.add(i.argval); bad.setdefault(v.__name__,m)
for m in ms:
    for x in miss:
        if not hasattr(m,x): setattr(m,x,noop)
main=[m for m in ms if hasattr(m,'main')]; t=time.time()
class TO(BaseException): pass
def al(*a): raise TO()
signal.signal(signal.SIGALRM,al); signal.alarm(lim); st='ok'
dropped=[]
def run():
    f=main[0].main; f(*([1,(['test'],0)] if f.__code__.co_argcount else []))
def loop():
    while True:
        try: return run()
        except (SystemExit,TO): raise
        except Exception as e:
            tb=e.__traceback__; hit=None
            while tb: 
                n=tb.tb_frame.f_code.co_name
                if n in bad and n!='main' and n not in dropped: hit=n
                tb=tb.tb_next
            if not hit: raise
            dropped.append(hit)
            for m in ms:
                if hasattr(m,hit): setattr(m,hit,noop)
            _test.count[:]=[0,0]; _test.failures.clear()
try: loop()
except SystemExit as e: st='exit %s'%e.code
except TO: st='TIMEOUT'+''.join(traceback.format_exc().splitlines()[-6:-1])[:400]
except BaseException as e: st='CRASH '+'\n'.join(traceback.format_exc().splitlines()[-7:])
signal.alarm(0)
print('%-20s %6d checks %5d failed %6.1fs %s'%(d,_test.count[0],_test.count[1],time.time()-t,st),'dropped',dropped if dropped else ''); 
if len(sys.argv)>3: print('missing',sorted(miss)[:12]); [print('   ',x[:260]) for x in _test.failures[:int(sys.argv[3])]]
