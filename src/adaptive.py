"""Finite interval QUADPACK and scalar DERKF adaptations from Netlib SLATEC/src."""
import math, heapq
import numpy as np
from quad import integrate
Q={'QAG':'Adaptive quadrature','QAGE':'Adaptive quadrature with panel report',
   'QWGTC':'Cauchy weight','QWGTF':'Fourier weight','QWGTS':'Endpoint weight'}
RK={'DEFEHL':(False,False),'DFEHL':(True,False),'DERKF':(False,True),
    'DDERKF':(True,True),'DERKFS':(False,True),'DRKFS':(True,True)}
NAMES=[p+k for p in ('','D') for k in Q]+list(RK)

def qag(f,a,b,key,atol,rtol,limit,T):
    """Largest-error bisection. Return estimate, summed error, evaluation count, status and panels."""
    if min(atol,rtol)<0 or (atol==0 and rtol<50*np.finfo(T).eps):
        raise ValueError('Supply a positive absolute tolerance or sufficient relative tolerance.')
    order=(15,21,31,41,51,61)[key-1]
    rule=('D' if T==np.float64 else '')+'QK'+str(order)
    def panel(l,r):
        v,e,_,dev=integrate(rule,f,l,r)
        return (-float(e),float(l),float(r),float(v),float(dev))
    heap=[panel(T(a),T(b))]
    stagnant=growth=0
    while True:
        val=math.fsum(p[3] for p in heap)
        err=-math.fsum(p[0] for p in heap)
        if err<=max(atol,rtol*abs(val)) and (len(heap)>1 or err==0 or err!=heap[0][4]):
            status='Tolerance met'
            break
        if len(heap)>=limit:
            status='Panel limit reached'
            break
        if stagnant>=6 or growth>=20:
            status='Roundoff suspected'
            break
        neg,l,r,v,_=heap[0]
        mid=float(T(l/2+r/2))
        if mid in (l,r):
            status='Interval below resolution'
            break
        p,q=panel(l,mid),panel(mid,r)
        if -p[0]!=p[4] and -q[0]!=q[4]:
            part=p[3]+q[3]
            e=-p[0]-q[0]
            stagnant+=int(abs(v-part)<=1e-5*abs(part) and e>=-.99*neg)
            growth+=int(len(heap)>=10 and e>-neg)
        heapq.heapreplace(heap,p)
        heapq.heappush(heap,q)
    return val,err,order*(2*len(heap)-1),status,[[l,r,v,-e] for e,l,r,v,_ in sorted(heap)]

def fehl(f,t,y,h,T):
    """One scalar Fehlberg 4(5) step. Return fifth-order approximation and absolute local difference."""
    def stage(c,u):
        return T(f(T(t+c*h),T(y+h*u)))
    a=stage(0,0)
    b=stage(.25,a/4)
    c=stage(.375,3*(a+3*b)/32)
    d=stage(12/13,(1932*a+7296*c-7200*b)/2197)
    e=stage(1,(8341*a-845*d+29440*c-32832*b)/4104)
    g=stage(.5,(-6080*a+9295*d-5643*e+41040*b-28352*c)/20520)
    z=T(y+h*((902880*a+3855735*d-1371249*e+3953664*c+277020*g)/7618050))
    err=abs(h*((-2090*a+21970*d-15048*e+22528*c-27360*g)/752400))
    return z,T(err)

def rk(f,t,y,end,h,atol,rtol,T):
    """Scalar nonstiff solver, one interval, no restart. Return accepted rows and rejection count."""
    if h<=0 or atol<=0 or rtol<0: raise ValueError('Use h and absolute tolerance > 0, relative tolerance >= 0.')
    t,y,end=map(T,(t,y,end))
    if t==end: raise ValueError('Times coincide at selected precision.')
    h=T(math.copysign(h,end-t))
    rows=[[t,y,0,0]]
    failed=False
    rejected=0
    for _ in range(4096):
        last=abs(h)>=abs(end-t)
        if last: h=end-t
        elif 2*abs(h)>abs(end-t): h=(end-t)/2
        if t+h==t: raise ValueError('Step below machine resolution.')
        z,err=fehl(f,t,y,h,T)
        ratio=err/(atol+rtol*(abs(y)+abs(z))/2)
        factor=5 if ratio==0 else max(.1,min(5,.9/ratio**.2))
        if ratio>1:
            failed=True
            rejected+=1
        else:
            t,y=(end if last else T(t+h)),z
            rows.append([t,y,h,err])
            if last or t==end: return rows,rejected
            if failed: factor=min(factor,1)
            failed=False
        h=T(h*factor)
    raise ValueError('4096 attempts exceeded. Check stiffness and tolerances.')

def register(api):
    F=api.F
    for name in NAMES:
        ode=name in RK
        double,adaptive=RK[name] if ode else (name.startswith('D'),False)
        T=np.float64 if double else np.float32
        op=name if ode else name.lstrip('D')
        tol=1e-9 if double else 1e-5
        tolerances=[F('atol','Absolute tolerance',tol),F('rtol','Relative tolerance',tol)]
        if ode:
            title='Adaptive Fehlberg 4(5)' if adaptive else 'One Fehlberg 4(5) step'
            fields=[api.expression('-y','Derivative f(t,y)'),F('t0','Initial time',0),F('y0','Initial value',1),F('h','Initial step magnitude' if adaptive else 'Signed step',.1)]
            if adaptive: fields+=[F('end','Target time',2),*tolerances]
        else:
            title=Q[op]
            fields=[F('x','Evaluation point',.25)]
            if op.startswith('QAG'):
                fields=[api.expression('sqrt(x)'),*api.pair(0,1),F('key','Rule 1–6 (15, 21, 31, 41, 51, 61 nodes)',2),*tolerances,F('limit','Maximum panels',100)]
            elif op=='QWGTC': fields+=[F('c','Pole c',.5)]
            elif op=='QWGTF': fields+=[F('omega','Angular frequency',2),F('mode','1 cosine, 2 sine',1)]
            else: fields+=[*api.pair(0,1),F('alpha','Left exponent',.5),F('beta','Right exponent',.5),F('mode','Log factors (1 none, 2 left, 3 right, 4 both)',1)]
        def handler(p,T=T,op=op,ode=ode,adaptive=adaptive):
            def number(k): return T(api.real(p[k]))
            with np.errstate(over='raise',invalid='raise',divide='raise'):
                if ode:
                    f=api.f_from(p,('t','y'))
                    t,y,h=map(number,['t0','y0','h'])
                    if not adaptive:
                        if t+h==t: raise ValueError('Step must advance time.')
                        z,e=fehl(f,t,y,h,T)
                        return api.result({'Time':t+h,'Value':z,'Local difference':e})
                    rows,reject=rk(f,t,y,number('end'),h,number('atol'),number('rtol'),T)
                    return api.result({'Final value':rows[-1][1],'Accepted':len(rows)-1,'Rejected':reject},
                      ['t','y','Step','Local difference'],rows,api.line([r[0] for r in rows],[r[1] for r in rows],'t','y'))
                if op.startswith('QAG'):
                    v,e,n,status,rows=qag(api.f_from(p),number('a'),number('b'),api.integer(p['key'],1,6),number('atol'),number('rtol'),api.integer(p['limit'],1,512),T)
                    info={'Status':status,'Integral':v,'Estimated error':e,'Evaluations':n,'Panels':len(rows)}
                    return api.result(info,['Left','Right','Integral','Error'],rows) if op=='QAGE' else api.result(info)
                x=number('x')
                if op=='QWGTC':
                    if x==number('c'): raise ValueError('Undefined at the pole.')
                    w=1/(x-number('c'))
                elif op=='QWGTF':
                    w=(np.cos if api.integer(p['mode'],1,2)==1 else np.sin)(x*number('omega'))
                else:
                    l,r=x-number('a'),number('b')-x
                    mode=api.integer(p['mode'],1,4)
                    if min(l,r)<=0: raise ValueError('Use a strictly interior point.')
                    w=l**number('alpha')*r**number('beta')
                    if mode in (2,4): w*=np.log(l)
                    if mode in (3,4): w*=np.log(r)
                return api.result({'Weight':T(w)})
        api.register(name.lower(),'I · Differential equations' if ode else 'H · Adaptive integration and weights',name+' · '+title,
          'SLATEC · '+('double' if double else 'single'), 'Scalar nonstiff problems only. Local error does not bound global error.' if ode else
          ('Finite interval. Inspect status and repeat with tighter tolerances.' if op.startswith('QAG') else 'Returns a weight at x, without integrating.'),fields,handler)
