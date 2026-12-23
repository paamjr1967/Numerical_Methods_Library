"""Real LINPACK adapters. Inputs are dense for grid entry."""
import numpy as np
from linpack import gefa

TITLES=dict(TRSL='Triangular solve', TRDI='Triangular inverse and determinant',
 GEDI='General inverse and determinant', PPFA='Packed Cholesky', PPSL='Packed Cholesky solve',
 PBFA='Band Cholesky', PBSL='Band Cholesky solve')
NAMES=[p+k for p in 'DS' for k in TITLES]

def triangular(a,b):
    """Solve triangular a times x = b for one or more right sides."""
    if np.any(np.diag(a)==0): raise ValueError('Zero on triangular diagonal.')
    upper=not np.tril(a,-1).any()
    if not upper and np.triu(a,1).any(): raise ValueError('Expected a triangular matrix.')
    x=b.copy()
    for j in (reversed(range(len(a))) if upper else range(len(a))):
        s=slice(j+1,None) if upper else slice(j)
        x[j]=(x[j]-a[j,s]@x[s])/a[j,j]
    return x

def inverse(a,general):
    """Return inverse and decimal determinant mantissa and exponent."""
    n=len(a)
    if general:
        lu,p=gefa(a)
        u=np.triu(lu)
    else: u=a
    r=triangular(u,np.eye(n,dtype=a.dtype))
    d,e=1.,0
    for j,v in enumerate(u.diagonal()):
        z=float(v)
        while abs(z)<1: z*=10; e-=1
        while abs(z)>=10: z/=10; e+=1
        d*=z
        if general and p[j]!=j: d=-d
        if abs(d)>=10: d/=10; e+=1
    if general:
        for j in reversed(range(n-1)):
            r[:,j]+=r[:,j+1:]@lu[j+1:,j]
            r[:,[j,p[j]]]=r[:,[p[j],j]]
    return r,d,e

def compact(a,width=None,b=None):
    """Store upper R in packed columns or band rows. Return storage or solution."""
    n=len(a)
    if not np.array_equal(a,a.T): raise ValueError('Expected symmetric A.')
    w=n-1 if width is None else width
    if np.triu(a,w+1).any(): raise ValueError('Matrix exceeds the specified bandwidth.')
    r=np.zeros(n*(n+1)//2 if width is None else (w+1,n),dtype=a.dtype)
    def idx(i,j): return j*(j+1)//2+i if width is None else (w+i-j,j)
    for j in range(n):
        lo=max(0,j-w)
        for k in range(lo,j+1):
            v=a[k,j]
            for i in range(lo,k): v-=r[idx(i,k)]*r[idx(i,j)]
            if k==j:
                if v<=0: raise ValueError('Positive definite matrix required.')
                r[idx(j,j)]=np.sqrt(v)
            else: r[idx(k,j)]=v/r[idx(k,k)]
    if b is None: return r.reshape(-1,1) if width is None else r
    x=b.copy()
    for j in range(n):
        for i in range(max(0,j-w),j): x[j]-=r[idx(i,j)]*x[i]
        x[j]/=r[idx(j,j)]
    for j in reversed(range(n)):
        x[j]/=r[idx(j,j)]
        for i in range(max(0,j-w),j): x[i]-=r[idx(i,j)]*x[j]
    return x

def register(api):
    for name in NAMES:
        op=name[1:]
        solve=op.endswith('SL')
        tri=op.startswith('T')
        fields=[api.T('aug','Augmented matrix [A | b]',[[4,1,6],[0 if tri else 1,3,7]],['A1','A2','b'])] if solve else [api.T('A','Matrix',[[4,1],[0,3]],['1','2']) if tri else api.A]
        if op=='TRSL': fields.append(api.F('transpose','Transpose (0 no, 1 yes)',0))
        if op.startswith('PB'): fields.append(api.F('width','Number of superdiagonals',1))
        def handle(p,op=op,solve=solve,name=name):
            m=api.matrix(p['aug' if solve else 'A'],128,129)
            n=len(m)
            if m.shape!=(n,n+int(solve)): raise ValueError('Check matrix and right-hand side dimensions.')
            with np.errstate(over='raise',invalid='raise',divide='raise'):
                z=m.astype(np.float32 if name[0]=='S' else np.float64)
                a=z[:,:n]
                b=z[:,-1] if solve else None
                info={}
                tr=op=='TRSL' and api.integer(p['transpose'],0,1)
                if op.endswith('DI'):
                    r,d,e=inverse(a,op=='GEDI')
                    info={'Determinant mantissa':d,'Power of ten':e}
                elif op=='TRSL': r=triangular(a.T if tr else a,b)
                else: r=compact(a,api.integer(p['width'],0,n-1) if op.startswith('PB') else None,b)
                if solve:
                    orig=m[:,:n]
                    err=(orig.T if tr else orig)@r-m[:,-1]
                    return api.result({'Residual infinity norm':max(abs(err))},['Index','x'],[[i+1,v] for i,v in enumerate(r)])
                return api.result(info,['Packed R'] if op=='PPFA' else [str(i+1) for i in range(n)],r.tolist())
        api.register(name.lower(),'D · LINPACK systems',name+' · '+TITLES[op],'SLATEC LINPACK · '+('double' if name[0]=='D' else 'single'),
         ('Enter [A | b]. ' if solve else 'Enter square A. ')+('Symmetric positive definite matrix required.' if op.startswith('P') else 'Use upper or lower triangular A.' if tri else 'Use nonsingular A.'),fields,handle)
