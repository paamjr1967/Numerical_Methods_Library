"""SLATEC PCHIP adaptations using contiguous rows. https://netlib.org/slatec/pchip/"""
import numpy as np
OPS={'PCHST':'Slope sign test','PCHDF':'Endpoint derivative','PCHIM':'Shape-preserving slopes',
     'CHFEV':'Cubic value','CHFDV':'Cubic value and derivative','CHFIE':'Cubic integral',
     'PCHFE':'Piecewise values','PCHFD':'Piecewise values and derivatives',
     'PCHID':'Integral between knots','PCHIA':'Integral between limits'}
NAMES=[p+op for p in ('','D') for op in OPS]

def sign(a,b):
    """Return sign of a*b without multiplying magnitudes."""
    return np.sign(a)*np.sign(b)

def endpoint(x,slopes):
    """Last derivative of the polynomial through at least three knots, from secants."""
    s=slopes.copy()
    if len(x)<3: raise ValueError('At least three knots required.')
    for j in range(2,len(x)):
        m=len(x)-j
        s[:m]=(s[1:m+1]-s[:m])/(x[j:]-x[:m])
    v=s[0]
    for i in range(1,len(s)): v=s[i]+v*(x[-1]-x[i])
    return v

def slopes(x,y):
    """Return monotonicity-preserving knot derivatives and number of direction switches."""
    h=np.diff(x)
    q=np.diff(y)/h
    d=np.zeros_like(y)
    if len(x)==2:
        d[:]=q[0]
        return d,0
    def end(a,b,u,v):
        value=((2*a+b)*u-a*v)/(a+b)
        if sign(value,u)<=0: return 0
        if sign(u,v)<0 and abs(value)>3*abs(u): return 3*u
        return value
    d[0]=end(h[0],h[1],q[0],q[1])
    d[-1]=end(h[-1],h[-2],q[-1],q[-2])
    for i in range(1,len(x)-1):
        a,b=h[i-1:i+1]
        u,v=q[i-1:i+1]
        if sign(u,v)>0:
            m=max(abs(u),abs(v))
            d[i]=min(abs(u),abs(v))/(((2*a+b)/(3*(a+b)))*(u/m)+((a+2*b)/(3*(a+b)))*(v/m))
    nz=np.sign(q[q!=0])
    return d,int(np.count_nonzero(np.diff(nz)))

def evaluate(x,y,d,q):
    """Evaluate values and derivatives at arbitrary queries using boundary cubics outside."""
    i=np.clip(np.searchsorted(x,q,side='right')-1,0,len(x)-2)
    h=x[i+1]-x[i]
    delta=(y[i+1]-y[i])/h
    r=(d[i]-delta)/h
    s=(d[i+1]-delta)/h
    c2=-(2*r+s)
    c3=(r+s)/h
    u=q-x[i]
    return y[i]+u*(d[i]+u*(c2+u*c3)),d[i]+u*(2*c2+3*u*c3)

def between(x,y,d,i,j):
    """Integral between zero-based knot indices, with oriented limits."""
    if j<i: return -between(x,y,d,j,i)
    h=np.diff(x[i:j+1])
    return np.sum(h*(y[i:j]+y[i+1:j+1]+(d[i:j]-d[i+1:j+1])*h/6))/2

def partial(x,y,d,i,a,b):
    """Integrate interval i's cubic from a to b using the Hermite basis."""
    h=x[i+1]-x[i]
    def primitive(t):
        u=(t-x[i])/h
        v=(x[i+1]-t)/h
        return h/2*(y[i+1]*u**3*(2-u)-y[i]*v**3*(2-v)
                    +h/6*(d[i+1]*u**3*(3*u-4)+d[i]*v**3*(3*v-4)))
    return primitive(b)-primitive(a)

def integrate(x,y,d,a,b):
    """Split the oriented integral into boundary pieces and complete intervals."""
    if b<a: return -integrate(x,y,d,b,a)
    i,j=np.clip(np.searchsorted(x,[a,b],side='right')-1,0,len(x)-2)
    if i==j: return partial(x,y,d,i,a,b)
    return partial(x,y,d,i,a,x[i+1])+between(x,y,d,i+1,j)+partial(x,y,d,j,x[j],b)

def register(api):
    for name in NAMES:
        op=name.removeprefix('D')
        fields=[]
        if op=='PCHST':
            fields=api.pair(-1,2)
            fields[0]['label']='First slope'
            fields[1]['label']='Second slope'
        else:
            short=op.startswith('CH')
            xy=op in ('PCHIM','PCHDF')
            data=[[0,0,0],[1,1,3],[2,8,12]]
            fields=[api.T('knots','Knots in increasing x order',[r[:2] if xy else r for r in data[:2 if short else 3]],['x','y'] if xy else ['x','y','dy/dx'])]
            if op in ('CHFEV','CHFDV','PCHFE','PCHFD'):
                fields.append(api.T('query','Evaluation points',[[.25],[.5],[.75]],['x']))
            if op in ('CHFIE','PCHIA'): fields+=api.pair(0,1)
            if op=='PCHID': fields+=[api.F('i','First knot (1-based)',1),api.F('j','Last knot (1-based)',3)]
        def handle(p,op=op,T=np.float64 if name.startswith('D') else np.float32):
            if op=='PCHST': return api.result({'Sign':sign(T(p['a']),T(p['b']))})
            knots=api.matrix(p['knots'],max_cols=3).astype(T)
            if len(knots)<2 or (op.startswith('CH') and len(knots)!=2): raise ValueError('Use two rows for a single interval and at least two for a piecewise curve.')
            if knots.shape[1]!=(2 if op in ('PCHIM','PCHDF') else 3): raise ValueError('Check knot column count.')
            x,y=knots[:,:2].T
            if np.any(np.diff(x)<=0): raise ValueError('x must increase strictly at the selected precision.')
            if op=='PCHDF': return api.result({'Last derivative':endpoint(x,np.diff(y)/np.diff(x))})
            if op=='PCHIM':
                d,n=slopes(x,y)
                q=np.linspace(x[0],x[-1],201,dtype=T)
                return api.result({'Direction switches':n},['x','y','dy/dx'],np.column_stack((x,y,d)).tolist(),api.line(q,evaluate(x,y,d,q)[0]))
            d=knots[:,2]
            if op=='PCHID':
                i,j=[api.integer(p[k],1,len(x))-1 for k in ('i','j')]
                return api.result({'Integral':between(x,y,d,i,j)})
            if op in ('CHFIE','PCHIA'):
                a,b=T(p['a']),T(p['b'])
                return api.result({'Integral':integrate(x,y,d,a,b),'Extrapolated':min(a,b)<x[0] or max(a,b)>x[-1]})
            q=api.matrix(p['query'],max_cols=1)[:,0].astype(T)
            v,dv=evaluate(x,y,d,q)
            cols=3 if op in ('CHFDV','PCHFD') else 2
            return api.result({'Below range':int(sum(q<x[0])),'Above range':int(sum(q>x[-1]))},['x','y','dy/dx'][:cols],np.column_stack((q,v,dv))[:,:cols].tolist())
        api.register(name.lower(),'E · Cubic Hermite interpolation',name+' · '+OPS[op],'SLATEC PCHIP · '+('double' if name.startswith('D') else 'single'),
                     OPS[op]+('. Exactly two knots required.' if op.startswith('CH') else '.'),fields,handle)
