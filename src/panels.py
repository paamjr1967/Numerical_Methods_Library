'''Adaptations of Netlib SLATEC AVINT, GAUS8 and QNC79.'''
import math
import numpy as np

NAMES=['AVINT','DAVINT','GAUS8','DGAUS8','QNC79','DQNC79']
G,W=np.polynomial.legendre.leggauss(8)

def tabulated(points,a,b):
    x,y=zip(*points)
    if len(x)<2 or any(v<=u for u,v in zip(x,x[1:])):
        raise ValueError('Use at least two rows with strictly increasing x.')
    if b<a:raise ValueError('Upper bound must be at least the lower bound.')
    if a==b:return 0.
    if len(x)==2:
        return (b-a)*(y[0]+((a-x[0])+(b-x[0]))*.5*(y[1]-y[0])/(x[1]-x[0]))
    inside=[i for i,t in enumerate(x) if a<=t<=b]
    if len(inside)<3:raise ValueError('Include at least three samples within the bounds.')
    # Shift each parabola to its central node before integration.
    def area(i,l,r):
        h=x[i]-x[i-1]
        k=x[i+1]-x[i]
        left=(y[i]-y[i-1])/h
        right=(y[i+1]-y[i])/k
        c=(right-left)/(h+k)
        d=left+h*c
        u,v=l-x[i],r-x[i]
        return (r-l)*(y[i]+d*(u+v)/2+c*(u*u+u*v+v*v)/3)
    first=max(1,inside[0])
    last=min(len(x)-2,inside[-1])
    terms=[area(first,a,x[first]),area(last,x[last],b)]
    for i in range(first,last):
        terms.extend(area(j,x[i],x[i+1])/2 for j in (i,i+1))
    return math.fsum(terms)

def adaptive(f,a,b,tol,gauss):
    if not 1e-14<=tol<=1:raise ValueError('Tolerance must lie in [1e-14, 1].')
    if a==b:return 0.,0.,0,True
    cache={}
    def sample(x):
        if x not in cache:cache[x]=float(f(x))
        return cache[x]
    def rule(l,r):
        h=(r-l)/2
        if gauss:return h*math.fsum(w*sample(float(l+h*(1+t))) for t,w in zip(G,W))
        weights=(41,216,27,272,27,216,41)
        return (r-l)/840*math.fsum(w*sample(r if i==6 else l+(r-l)*i/6) for i,w in enumerate(weights))
    stack=[(a,b,rule(a,b),tol,0)]
    values=[]
    errors=[]
    ok=True
    while stack:
        l,r,coarse,budget,depth=stack.pop()
        mid=l+(r-l)/2
        left,right=rule(l,mid),rule(mid,r)
        fine=left+right
        err=abs(fine-coarse)
        if err<=budget or depth>=24 or mid in (l,r) or len(cache)>=32000:
            values.append(fine)
            errors.append(err)
            ok=ok and err<=budget
        else:
            stack.extend([(mid,r,right,budget/2,depth+1),(l,mid,left,budget/2,depth+1)])
    return math.fsum(values),math.fsum(errors),len(cache),ok

def register(api):
    for name in NAMES:
        op=name.removeprefix('D')
        table=op=='AVINT'
        title={'AVINT':'Overlapping parabolas','GAUS8':'Adaptive Gauss 8','QNC79':'Adaptive Newton-Cotes 7'}[op]
        fields=([api.T('points','Samples',[[0,0],[.25,.0625],[1,1]],['x','y'])] if table else [api.expression('exp(x)')])+api.pair(0,1)
        if not table:fields.append(api.F('tol','Absolute refinement tolerance',1e-7))
        def handle(p,k=op,T=np.float64 if name.startswith('D') else np.float32):
            with np.errstate(over='raise',invalid='raise'):
                a,b=[api.real(T(api.real(p[q]))) for q in ('a','b')]
                if k=='AVINT':
                    pts=api.matrix(p['points'])
                    if pts.shape[1]!=2:raise ValueError('Enter x and y columns.')
                    return api.result({'Integral':T(tabulated(pts.astype(T).tolist(),a,b))})
                v,e,n,ok=adaptive(api.f_from(p),a,b,api.real(p['tol']),k=='GAUS8')
                return api.result({'Integral':T(v),'Refinement difference':e,'Evaluations':n,'Tolerance met':ok})
        api.register(name.lower(),'H - Numerical integration',name+' - '+title,
                     'SLATEC adaptation - '+('double' if name.startswith('D') else 'single I/O'),
                     'Use increasing x. Two points give a straight line.' if table else 'Use smooth functions. Differences are estimates, not error bounds.',fields,handle)
