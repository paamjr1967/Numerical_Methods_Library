"""Single-panel SLATEC QUADPACK rules. Constants from netlib.org/slatec/src/dqk*.f."""
import json
from pathlib import Path
import numpy as np

RULES=json.loads(Path(__file__).with_name('rules.json').read_text())
NAMES=[p+'QK'+k for p in ('','D') for k in [*RULES,'15I','15W']]

def integrate(name,f,a,b,*,weight=None,bound=0,inf=1):
    """Return integral, absolute error estimate, absolute integral and absolute deviation.
    For 15I, a,b are transformed bounds within [0,1]. For 15W, weight(x) is required.
    """
    if name not in NAMES: raise ValueError('Unknown rule')
    T=np.float64 if name.startswith('D') else np.float32
    a,b,bound=T(a),T(b),T(bound)
    kind=name[-1]
    if kind=='I' and (inf not in (-1,1,2) or not 0<=a<b<=1 or (inf==2 and bound!=0)):
        raise ValueError('Use 0 ≤ a < b ≤ 1, mode −1, 1 or 2 and zero bound for mode 2.')
    if kind=='W' and weight is None: raise ValueError('Missing weight function')
    def sample(t):
        if kind=='I':
            u=bound+T(min(inf,1))*(T(1)-t)/t
            y=T(f(u))
            if inf==2: y+=T(f(-u))
            return y/t/t
        y=T(f(t))
        return y*T(weight(t)) if kind=='W' else y
    with np.errstate(over='raise',divide='raise',invalid='raise'):
        x,w,g=[np.array(v,dtype=T) for v in RULES[name.split('QK')[1][:2]]]
        m=(a+b)/2
        h=(b-a)/2
        center=sample(T(m))
        k=w[-1]*center
        gauss=g[-1]*center if len(x)%2==0 else T(0)
        norm=abs(k)
        pairs={}
        for i in [*range(1,len(x)-1,2),*range(0,len(x)-1,2)]:
            u,v=sample(T(m-h*x[i])),sample(T(m+h*x[i]))
            pairs[i]=(u,v)
            k+=w[i]*(u+v)
            if i%2: gauss+=g[i//2]*(u+v)
            norm+=w[i]*(abs(u)+abs(v))
        mean=T(.5)*k
        dev=w[-1]*abs(center-mean)
        for i in range(len(pairs)):
            u,v=pairs[i]
            dev+=w[i]*(abs(u-mean)+abs(v-mean))
        dev*=abs(h)
        norm*=abs(h)
        error=abs((k-gauss)*h)
        if error and dev:
            error=dev*min(T(1),(T(200)*error/dev)**T(1.5))
        floor=T(50)*np.finfo(T).eps
        if norm>np.finfo(T).tiny/floor: error=max(error,floor*norm)
        return tuple(map(T,(k*h,error,norm,dev)))

def register(api):
    for name in NAMES:
        kind=name[-1]
        fields=[api.expression('exp(-x)' if kind=='I' else 'sin(x)'),*api.pair(0,1 if kind=='I' else np.pi)]
        title='Gauss–Kronrod '+name.split('QK')[1][:2]
        if kind=='I':
            title+=' · infinite'
            fields.extend([api.F('bound','Finite endpoint (0 for mode 2)',0),api.F('inf','Tail mode (−1 left, 1 right, 2 both)',1)])
        if kind=='W':
            title+=' · weighted'
            fields.append(api.field('weight','Weight w(x)','x','expression'))
        def handler(p,name=name):
            weight=api.parse_expression(p['weight'],('x',))[0] if 'weight' in p else None
            values=integrate(name,api.f_from(p),p['a'],p['b'],weight=weight,bound=p.get('bound',0),inf=p.get('inf',1))
            return api.result(dict(zip(['Integral','Estimated absolute error','Integral of absolute value','Absolute deviation integral'],values)))
        api.register(name.lower(),'H · Gauss–Kronrod quadrature',name+' · '+title,'SLATEC QUADPACK · '+('double' if name.startswith('D') else 'single'),
            'Single panel. Refine the interval to check accuracy.'+(' Bounds are transformed coordinates in [0, 1].' if kind=='I' else ''),fields,handler)
