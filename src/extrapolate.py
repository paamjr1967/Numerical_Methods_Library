"""Reduced QUADPACK interfaces for infinite tails, singularities and breakpoints."""
import heapq
import math
import numpy as np
from quad import integrate

OPS={'QAGI':'Infinite intervals','QAGIE':'Infinite intervals with panels',
     'QAGS':'Endpoint singularities','QAGSE':'Endpoint singularities with panels',
     'QAGP':'Interior breakpoints','QAGPE':'Interior breakpoints with panels',
     'QELG':'Wynn epsilon acceleration'}
NAMES=[p+k for p in ('','D') for k in OPS]

def epsilon(seq,eps):
    """Latest even Wynn extrapolate, truncating before a near-zero denominator."""
    row=list(map(float,seq[-15:]))
    best=row[-1]
    prev=[0.]*(len(row)+1)
    for k in range(1,len(row)):
        out=[]
        for i,(a,b) in enumerate(zip(row,row[1:])):
            if abs(b-a)<=eps*max(abs(a),abs(b)): return best
            v=prev[i+1]+1/(b-a)
            if not math.isfinite(v): return best
            out.append(v)
        if k%2==0: best=out[-1]
        prev,row=row,out
    return best

def adaptive(f,a,b,points,mode,bound,atol,rtol,limit,T):
    eps=float(np.finfo(T).eps)
    if min(atol,rtol)<0 or (atol==0 and rtol<50*eps): raise ValueError('Invalid tolerance.')
    sign=1 if b>=a else -1
    lo,hi=sorted((T(a),T(b)))
    cuts=sorted(map(T,points))
    if len(set(cuts))!=len(cuts) or any(not lo<x<hi for x in cuts):
        raise ValueError('Breakpoints must be distinct and strictly interior.')
    if len(cuts)+1>limit: raise ValueError('Increase panel limit.')
    cuts=[lo,*cuts,hi]
    name='DQK15I' if mode else 'DQK21'
    if len(cuts)>2:
        # Give each smooth piece its own extrapolation history.
        rows=[]
        values=[]
        errors=[]
        statuses=[]
        calls=0
        for i,(l,r) in enumerate(zip(cuts,cuts[1:])):
            budget=limit-len(rows)-(len(cuts)-i-2)
            part,out=adaptive(f,l,r,[],0,0,atol/(len(cuts)-1),rtol,budget,T)
            values.append(part['Integral'])
            errors.append(part['Estimated error'])
            statuses.append(part['Status'])
            calls+=part['Evaluations']
            rows.extend([[u,v,sign*w,e] for u,v,w,e in out])
        val=math.fsum(values)
        err=math.fsum(errors)
        status=next((t for t in statuses if not t.endswith('met')),None)
        if not status:
            status='Extrapolated tolerance met' if 'Extrapolated tolerance met' in statuses else 'Tolerance met'
            if err>max(atol,rtol*abs(val)): status='Combined tolerance not met'
        return {'Status':status,'Integral':sign*val,'Estimated error':err,'Evaluations':calls,'Panels':len(rows)},rows
    count=0
    def panel(l,r):
        nonlocal count
        count+=30 if mode==2 else 15 if mode else 21
        v,e,ab,_=integrate(name,f,l,r,bound=bound,inf=mode or 1)
        return (-max(float(e),50*eps*float(ab)),float(l),float(r),float(T(v)),float(ab))
    panels=[panel(l,r) for l,r in zip(cuts,cuts[1:])]
    heapq.heapify(panels)
    partial=[]
    accelerated=[]
    status='Panel limit reached'
    while True:
        area=math.fsum(z[3] for z in panels)
        err=-math.fsum(z[0] for z in panels)
        goal=max(atol,rtol*abs(area))
        if err<=goal:
            status='Tolerance met'
            break
        partial.append(area)
        if len(partial)>=3:
            # Keep extrapolation local to recent refinements.
            v=epsilon(partial[-3:],eps)
            accelerated.append(v)
            if len(accelerated)>=4:
                floor=50*eps*math.fsum(z[4] for z in panels)
                ee=max(floor,sum(abs(v-w) for w in accelerated[-4:-1]))
                changes=[abs(x-y) for x,y in zip(partial[-5:-1],partial[-4:])]
                # Require contracting differences and a single dominant error source.
                if (all(0<y<.99*x for x,y in zip(changes,changes[1:])) and
                    abs(v-area)<=err and ee<err and ee+max(0,err+panels[0][0])<=max(atol,rtol*abs(v))):
                    status='Extrapolated tolerance met'
                    area,err=v,ee+max(0,err+panels[0][0])
                    break
        if len(panels)>=limit: break
        _,l,r,_,_=panels[0]
        mid=float(T(.5*l+.5*r))
        if mid in (l,r) or (r-l)*.001<=eps*max(abs(l),abs(r)):
            status='Interval below resolution'
            break
        left,right=panel(l,mid),panel(mid,r)
        heapq.heapreplace(panels,left)
        heapq.heappush(panels,right)
    return {'Status':status,'Integral':sign*area,'Estimated error':err,'Evaluations':count,'Panels':len(panels)},[
        [l,r,sign*v,-e] for e,l,r,v,_ in sorted(panels,key=lambda z:z[1])]

def register(api):
    for name in NAMES:
        op=name.removeprefix('D')
        T=np.float64 if name.startswith('D') else np.float32
        F=api.F
        tol=1e-8 if T==np.float64 else 2e-5
        desc='Check status and repeat at a tighter tolerance. Error estimates are heuristic.'
        if op=='QELG':
            fields=[api.T('seq','Successive estimates',[[.5],[.75],[.875],[.9375],[.96875]],['Estimate'])]
            desc='Supply at least three successive approximations to one limit.'
        else:
            if op.startswith('QAGI'):
                fields=[api.expression('exp(-x)'),F('bound','Finite bound (0 for both tails)',0),F('mode','Tail (-1 left, 1 right, 2 both)',1)]
                desc+=' Panel bounds use transformed coordinates from 0 to 1.'
            else:
                fields=[api.expression('1/sqrt(abs(x-.5))' if op.startswith('QAGP') else '1/sqrt(x)'),*api.pair(0,1)]
                if op.startswith('QAGP'): fields.append(api.T('breaks','Interior breakpoints',[[.5]],['x']))
            fields+=[F('atol','Absolute tolerance',tol),F('rtol','Relative tolerance',tol),F('limit','Panel limit',128)]
        def handle(p,op=op,T=T):
            if op=='QELG':
                seq=api.matrix(p['seq'],256,1).astype(T).ravel()
                if len(seq)<3: raise ValueError('At least three estimates required.')
                rows=[[i,seq[i-1],epsilon(seq[:i],np.finfo(T).eps)] for i in range(3,len(seq)+1)]
                return api.result({'Extrapolate':rows[-1][-1]},['Terms','Raw','Accelerated'],rows)
            mode=api.integer(p['mode'],-1,2) if 'mode' in p else 0
            if 'mode' in p and mode==0: raise ValueError('Choose -1, 1 or 2.')
            points=api.matrix(p['breaks'],100,1).ravel() if 'breaks' in p else []
            info,rows=adaptive(api.f_from(p),api.real(p.get('a',0)),api.real(p.get('b',1)),points,mode,
                 api.real(p.get('bound',0)),api.real(p['atol']),api.real(p['rtol']),api.integer(p['limit'],1,512),T)
            return api.result(info,['Left','Right','Raw contribution','Panel error'],rows) if op.endswith('E') else api.result(info)
        api.register(name.lower(),'H · Adaptive integration and weights',name+' · '+OPS[op],
          'QUADPACK · '+('double' if T==np.float64 else 'single panel totals'),desc,fields,handle)
