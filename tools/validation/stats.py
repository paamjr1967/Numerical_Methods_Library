import json,glob,pickle,sys,os
C=json.load(open('../../src/nmlib/data/catalog.json')); done={}
for f in glob.glob('/tmp/replay?.txt'):
    for l in open(f):
        p=l.split()
        if p[1]=='DONE' and int(p[2]): done[p[0]]=float(p[3])
cs=json.load(open('/tmp/cases_res.json')); u=dict(cs)
for n,e in done.items(): u[n]=max(e,u.get(n,0)) if n not in cs or cs[n]>0 else max(e,cs[n])
sg=lambda n: C[n]['ret'] in('R','C') or any(a['t'] in 'RC' for a in C[n]['args'])
D={n:e for n,e in u.items() if not sg(n)}; S={n:e for n,e in u.items() if sg(n)}
print('compared',len(u),'double/int',len(D),'identical',sum(e==0 for e in D.values()),'single',len(S),'identical',sum(e==0 for e in S.values()))
print('nonzero',sorted((n,e) for n,e in u.items() if e))
seen,_=pickle.load(open('/tmp/trace_all.pkl','rb')); base={n for n in seen if n in C}
sys.path.insert(0, '../../src'); from nmlib import engine as E
hit=set()
def prof(fr,ev,a):
    if ev=='call' and '/nmlib/routines/' in fr.f_code.co_filename: hit.add(fr.f_code.co_name)
ex=json.load(open('../../src/nmlib/data/examples.json')); sys.setprofile(prof)
for n,v in ex.items():
    try: E.call(n,v)
    except Exception as e: pass
from cases import VARIANTS
for n,v in VARIANTS:
    try: E.call(n,v)
    except Exception as e: pass
sys.setprofile(None); hit&=set(C)
print('checks cover',len(base),'examples cover',len(hit),'union',len(base|hit),'never run',sorted(set(C)-base-hit))
json.dump({'u':u,'checks':sorted(base),'ex':sorted(hit)},open('stats.json','w'))
