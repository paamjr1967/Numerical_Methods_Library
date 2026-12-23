"""SLATEC PCHIP spline slopes and monotonicity checks."""
import numpy as np
from hermite import slopes,evaluate

OPS={'PCHSP':'Cubic spline slopes','PCHCI':'Interior shape-preserving slopes',
     'CHFCM':'Cubic monotonicity','PCHCM':'Piecewise monotonicity'}
NAMES=[p+k for p in ('','D') for k in OPS]

def spline(x,y,mode,left,right):
    """Solve tridiagonal slope equations. mode 1 clamps slopes, 2 fixes curvatures."""
    n=len(x)
    h=np.diff(x)
    s=np.diff(y)/h
    a,b,c,d=[np.zeros_like(y) for _ in range(4)]
    a[1:-1]=h[1:]
    b[1:-1]=2*(h[1:]+h[:-1])
    c[1:-1]=h[:-1]
    d[1:-1]=3*(h[1:]*s[:-1]+h[:-1]*s[1:])
    if mode==1:
        b[0]=b[-1]=1
        d[0],d[-1]=left,right
    else:
        b[0]=b[-1]=2
        c[0]=a[-1]=1
        d[0]=3*s[0]-left*h[0]/2
        d[-1]=3*s[-1]+right*h[-1]/2
    for i in range(1,n):
        u=a[i]/b[i-1]
        b[i]-=u*c[i-1]
        d[i]-=u*d[i-1]
    d[-1]/=b[-1]
    for i in reversed(range(n-1)): d[i]=(d[i]-c[i]*d[i+1])/b[i]
    return d

def check(u,v,s,T):
    """Hermite segment sign. 0 constant, +/-1 monotone, 2 nonmonotone, +/-3 borderline."""
    if s==0: return 0 if u==v==0 else 2
    a,b=u/s,v/s
    eps=10*np.finfo(T).eps
    direction=1 if s>0 else -1
    if min(a,b)<0: return 2
    if max(a,b)<=3-eps: return direction
    if min(a,b)>4+eps: return 2
    a,b=a-2,b-2
    phi=a*a+b*b+a*b-3
    if abs(phi)<=eps: return 3*direction
    return direction if phi<0 else 2

def register(api):
    for name in NAMES:
        op=name.removeprefix('D')
        cm=op.endswith('CM')
        data=[[0,0,0],[1,1,3],[2,8,12],[3,27,27]]
        fields=[api.T('knots','Knots by increasing x',[r if cm else r[:2] for r in data[:2 if op=='CHFCM' else 4]],['x','y','dy/dx'] if cm else ['x','y'])]
        if op=='PCHSP':
            fields.extend([api.F('mode','Endpoint data (1 slopes, 2 second derivatives)',2),api.F('left','Left endpoint data',0),api.F('right','Right endpoint data',0)])
        def handle(p,op=op,cm=cm,T=np.float64 if name.startswith('D') else np.float32):
            with np.errstate(over='raise',invalid='raise',divide='raise'):
                z=api.matrix(p['knots'],4096,3).astype(T)
                if len(z)<2 or (op=='CHFCM' and len(z)!=2) or z.shape[1]!=2+int(cm):
                    raise ValueError('Check knot count and columns.')
                x,y=z[:,:2].T
                if np.any(np.diff(x)<=0): raise ValueError('Use distinct increasing x coordinates.')
                if cm:
                    d=z[:,2]
                    codes=[check(u,v,s,T) for u,v,s in zip(d,d[1:],np.diff(y)/np.diff(x))]
                    directions={int(np.sign(i)) for i in codes if i}
                    overall=2 if 2 in codes or len(directions)>1 else max(codes,key=abs)
                    return api.result({'Overall code':overall},['Left','Right','Code'],[[x[i],x[i+1],k] for i,k in enumerate(codes)])
                if op=='PCHCI':
                    d=slopes(x,y)[0]
                    d[0]=d[-1]=0
                else: d=spline(x,y,api.integer(p['mode'],1,2),T(api.real(p['left'])),T(api.real(p['right'])))
                q=np.linspace(x[0],x[-1],301,dtype=T)
                return api.result({'Knots':len(x)},['x','y','dy/dx'],np.column_stack([x,y,d]).tolist(),api.line(q,evaluate(x,y,d,q)[0]))
        desc='0 constant, +1 rising, -1 falling, 2 nonmonotone, +/-3 borderline.' if cm else ('Endpoint slopes set to zero.' if op=='PCHCI' else 'For a natural spline use mode 2 and two zeros.')
        api.register(name.lower(),'E · Cubic Hermite interpolation',name+' · '+OPS[op],'SLATEC PCHIP · '+('double' if name.startswith('D') else 'single'),desc,fields,handle)
