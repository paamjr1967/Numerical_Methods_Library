"""Real SLATEC LINPACK adapters. See https://netlib.org/slatec/lin/."""
import numpy as np
NAMES=[p+k for p in 'DS' for k in ('GEFA','GESL','POFA','POSL','GTSL','PTSL')]

def gefa(A):
    """Copy square A to packed factors with negative multipliers and zero-based pivot indices."""
    a=A.copy()
    n=len(a)
    piv=np.arange(n)
    for k in range(n):
        j=k+abs(a[k:,k]).argmax()
        piv[k]=j
        if a[j,k]==0: raise ValueError(f'Zero pivot at column {k+1}')
        a[[k,j],k:]=a[[j,k],k:]
        a[k+1:,k]*=-1/a[k,k]
        a[k+1:,k+1:]+=np.outer(a[k+1:,k],a[k,k+1:])
    return a,piv

def gesl(a,piv,b,transpose=False):
    """Use gefa factors for Ax=b or A-transpose x=b. Return x."""
    x=b.copy()
    n=len(x)
    if transpose:
        for k in range(n):
            x[k]=(x[k]-a[:k,k]@x[:k])/a[k,k]
        for k in reversed(range(n-1)):
            x[k]+=a[k+1:,k]@x[k+1:]
            j=piv[k]
            x[k],x[j]=x[j],x[k]
    else:
        for k,j in enumerate(piv):
            x[k],x[j]=x[j],x[k]
            x[k+1:]+=a[k+1:,k]*x[k]
        for k in reversed(range(n)):
            x[k]/=a[k,k]
            x[:k]-=x[k]*a[:k,k]
    return x

def pofa(A):
    """Return upper R such that R.T @ R equals the symmetric positive definite input."""
    R=np.triu(A)
    for j in range(len(A)):
        total=A.dtype.type(0)
        for k in range(j):
            v=(R[k,j]-R[:k,k]@R[:k,j])/R[k,k]
            R[k,j]=v
            total+=v*v
        r=R[j,j]-total
        if r<=0: raise ValueError(f'Leading minor {j+1} is not positive definite.')
        R[j,j]=np.sqrt(r)
    return R

def posl(R,b):
    """Return solution of R.T R x=b using pofa output."""
    x=b.copy()
    for k in range(len(x)):
        x[k]=(x[k]-R[:k,k]@x[:k])/R[k,k]
    for k in reversed(range(len(x))):
        x[k]/=R[k,k]
        x[:k]-=R[:k,k]*x[k]
    return x

def gtsl(A,b):
    """Solve a tridiagonal system by adjacent row pivoting. Return x."""
    n=len(b)
    c=np.r_[A[0,0],np.diag(A,-1)]
    d=A.diagonal().copy()
    e=np.r_[np.diag(A,1),A.dtype.type(0)]
    x=b.copy()
    d[0],e[0]=e[0],0
    for k in range(n-1):
        j=k+1
        if abs(c[j])>=abs(c[k]):
            for v in (c,d,e,x): v[k],v[j]=v[j],v[k]
        if c[k]==0: raise ValueError('Singular tridiagonal system.')
        t=-c[j]/c[k]
        c[j],d[j],e[j]=d[j]+t*d[k],e[j]+t*e[k],0
        x[j]+=t*x[k]
    if c[-1]==0: raise ValueError('Singular tridiagonal system.')
    for k in reversed(range(n)):
        if k+1<n: x[k]-=d[k]*x[k+1]
        if k+2<n: x[k]-=e[k]*x[k+2]
        x[k]/=c[k]
    return x

def ptsl(A,b):
    """Solve a symmetric positive definite tridiagonal system from both ends."""
    d=A.diagonal().copy()
    e=np.diag(A,1)
    x=b.copy()
    n=len(d)
    mid=n//2
    def reduce(i,j):
        if d[i]<=0: raise ValueError('Positive definite matrix required.')
        v=e[min(i,j)]
        t=v/d[i]
        d[j]-=t*v
        x[j]-=t*x[i]
    for k in range((n-1)//2):
        reduce(k,k+1)
        reduce(n-1-k,n-2-k)
    if n%2==0: reduce(mid-1,mid)
    if d[mid]<=0: raise ValueError('Positive definite matrix required.')
    x[mid]/=d[mid]
    for k in reversed(range(mid)): x[k]=(x[k]-e[k]*x[k+1])/d[k]
    for k in range(mid+1,n): x[k]=(x[k]-e[k-1]*x[k-1])/d[k]
    return x

def compute(name,data,transpose=False):
    """Accept a real square matrix for FA or augmented matrix [A|b] for SL."""
    if name not in NAMES: raise ValueError('Unknown LINPACK routine.')
    T=np.float64 if name[0]=='D' else np.float32
    m=np.asarray(data,dtype=T)
    n=len(m)
    op=name[1:]
    if not 1<=n<=128 or m.shape!=(n,n+int(op.endswith('SL'))) or not np.isfinite(m).all():
        raise ValueError('Expected n rows, n matrix columns and one extra column for solve operations.')
    A=m[:,:n]
    b=m[:,-1]
    if op.startswith('P') and not np.array_equal(A,A.T): raise ValueError('Symmetric input required.')
    if op in ('PTSL','GTSL') and (np.triu(A,2).any() or np.tril(A,-2).any()):
        raise ValueError('Entries outside the three central diagonals must be zero.')
    with np.errstate(over='raise',invalid='raise',divide='raise'):
        if op=='GEFA': return gefa(A)
        if op=='POFA': return pofa(A)
        if op=='GESL': return gesl(*gefa(A),b,transpose)
        if op=='POSL': return posl(pofa(A),b)
        return (ptsl if op=='PTSL' else gtsl)(A,b)

def register(api):
    titles=dict(GEFA='Pivoted LU factors',GESL='Pivoted LU solve',POFA='Cholesky factor',POSL='Cholesky solve',GTSL='Tridiagonal solve',PTSL='Positive definite tridiagonal solve')
    for name in NAMES:
        op=name[1:]
        solve=op.endswith('SL')
        fields=[api.T('aug','Augmented matrix [A | b]',[[4,1,6],[1,3,7]],['A1','A2','b'])] if solve else [api.A]
        if op=='GESL': fields.append(api.F('transpose','Transpose A (0 no, 1 yes)',0))
        def handle(p,name=name):
            m=api.matrix(p.get('aug',p.get('A')),128,129)
            tr=api.integer(p.get('transpose',0),0,1)
            r=compute(name,m,tr)
            n=len(m)
            cols=[str(i+1) for i in range(n)]
            if name.endswith('GEFA'):
                return api.result({},cols+['Pivot (1-based)'],np.column_stack((r[0],r[1]+1)).tolist())
            if name.endswith('POFA'): return api.result({},cols,r.tolist())
            A=m[:,:n]
            residual=(A.T if tr else A)@r-m[:,-1]
            return api.result({'Residual infinity norm':max(abs(residual))},['Index','x'],[[i+1,v] for i,v in enumerate(r)])
        api.register(name.lower(),'D · LINPACK systems',name+' · '+titles[op],'SLATEC LINPACK · '+('double' if name[0]=='D' else 'single'),
            ('Enter [A | b]. ' if solve else 'Enter square A. ')+('Symmetric positive definite A required. ' if op.startswith('P') else '')+('Packed LU uses negative multipliers.' if op=='GEFA' else ''),fields,handle)
