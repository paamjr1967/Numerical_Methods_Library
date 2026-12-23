"""Complex LINPACK and BLAS, dense calculator interfaces."""
import numpy as np
from extra_lin import triangular
from linpack import gesl

def read(data):
    if not isinstance(data,(list,tuple,np.ndarray)) or not 1<=len(data)<=96: raise ValueError('Use 1 to 96 rows.')
    values=[]
    for i,row in enumerate(data):
        if not 1<=len(row)<=96 or (i and len(row)!=len(values[0])): raise ValueError('Use a rectangular grid with up to 96 columns.')
        vals=[]
        for j,x in enumerate(row):
            try:
                s=str(x).strip().lower().replace(' ','').replace('−','-').replace('i','j')
                if len(s)>80: raise ValueError()
                z=complex(s)
                if not np.isfinite(z): raise ValueError()
                vals.append(z)
            except ValueError as exc: raise ValueError(f'Invalid complex number at row {i+1}, column {j+1}. Use 2-3i.') from exc
        values.append(vals)
    return np.array(values,np.complex64)

def adj(a): return a.conj().T

def lu(a):
    """LINPACK complex pivot score with negative multipliers."""
    r=a.copy()
    p=np.arange(len(r))
    for k in range(len(r)):
        col=r[k:,k]
        j=k+int(np.argmax(abs(col.real)+abs(col.imag)))
        if r[j,k]==0: raise ValueError('Singular coefficient matrix.')
        p[k]=j
        r[[j,k],k:]=r[[k,j],k:]
        r[k+1:,k]/=-r[k,k]
        r[k+1:,k+1:]+=np.outer(r[k+1:,k],r[k,k+1:])
    return r,p

def cholesky(a,packed=False):
    if not np.array_equal(a,adj(a)): raise ValueError('Use a Hermitian matrix with real diagonal.')
    n=len(a)
    r=np.zeros(n*(n+1)//2 if packed else a.shape,dtype=a.dtype)
    def col(j):
        lo=j*(j+1)//2
        return r[lo:lo+j+1] if packed else r[:j+1,j]
    for j in range(n):
        c=col(j)
        for k in range(j):
            u=col(k)
            c[k]=(a[k,j]-np.vdot(u[:k],c[:k]))/u[k]
        t=a[j,j].real-np.vdot(c[:j],c[:j]).real
        if t<=0: raise ValueError('Positive definite matrix required.')
        c[j]=np.sqrt(t)
    return r

def unpack(r,n):
    a=np.zeros((n,n),r.dtype)
    a.T[np.tril_indices(n)]=r
    return a

def detinfo(diag,sign=1):
    v=complex(sign)
    e=0
    for d in diag:
        v*=complex(d)
        if not v: return {'Det real':0.,'Det imaginary':0.,'Power of ten':0}
        if not np.isfinite(v): raise ValueError('Determinant range exceeded.')
        while abs(v)>=10: v/=10; e+=1
        while abs(v)<1: v*=10; e-=1
    return {'Det real':v.real,'Det imaginary':v.imag,'Power of ten':e}

def dense(op,a,b=None,trans=0):
    n=len(a)
    if a.shape!=(n,n): raise ValueError('Square coefficient matrix required.')
    if b is not None and b.shape!=(n,1): raise ValueError('Supply one right-side value per row.')
    if trans: a=adj(a)
    meta={}
    if op.startswith('CGE'):
        r,p=lu(a)
        if op=='CGEFA': return r,meta,p+1
        def solve(y): return gesl(r,p,y)
        if op=='CGEDI': meta=detinfo(r.diagonal(),(-1)**int(sum(p!=np.arange(n))))
    elif op.startswith('CTR'):
        if np.triu(a,1).any() and np.tril(a,-1).any(): raise ValueError('Triangular input required.')
        def solve(y): return triangular(a,y)
        if op=='CTRDI': meta=detinfo(a.diagonal())
    else:
        packed=op.startswith('CPP')
        r=cholesky(a,packed)
        if op.endswith('FA'): return r.reshape(-1,1) if packed else r,meta,None
        if packed: r=unpack(r,n)
        def solve(y): return triangular(r,triangular(adj(r),y))
        if op.endswith('DI'): meta=detinfo(np.tile(r.diagonal(),2))
    if b is not None:
        v=solve(b[:,0])
        diff=b[:,0].astype(complex)-a.astype(complex)@v
        meta['Residual infinity norm']=max(abs(diff))
        if op.endswith('IR'):
            delta=solve(diff.astype(a.dtype))
            meta['Relative correction']=float(sum(abs(delta)))/float(sum(abs(v))) if v.any() else 0.
        if op.endswith('FS'):
            invnorm=max(sum(abs(solve(e))) for e in np.eye(n,dtype=a.dtype))
            meta['Reciprocal condition (1-norm)']=1/(np.linalg.norm(a,1)*invnorm)
        return v[:,None],meta,None
    inv=np.column_stack([solve(e) for e in np.eye(n,dtype=a.dtype)])
    if op=='CPPDI': inv=inv.T[np.tril_indices(n)].reshape(-1,1)
    return inv,meta,None

DRIVERS=dict(CGEFA='Pivoted LU',CGESL='LU solve',CGEDI='General inverse and determinant',
 CGEFS='General solve with condition',CGEIR='General correction estimate',
 CPOFA='Hermitian Cholesky',CPOSL='Hermitian positive definite solve',CPODI='Hermitian inverse and determinant',
 CPOFS='Hermitian solve with condition',CPOIR='Hermitian correction estimate',CPPFA='Packed Cholesky',
 CPPSL='Packed Hermitian solve',CPPDI='Packed inverse and determinant',CTRSL='Triangular solve',CTRDI='Triangular inverse and determinant')
BLAS=dict(CGEMV='Matrix-vector product',CGEMM='Matrix product',CGERU='Rank-one update',CGERC='Conjugated rank-one update',
 CHEMV='Hermitian product with vector',CHEMM='Hermitian matrix product',CSYMM='Symmetric matrix product',
 CHER='Hermitian rank-one update',CHER2='Hermitian rank-two update',CHERK='Hermitian rank-k update',
 CHER2K='Hermitian rank-2k update',CSYRK='Symmetric rank-k update',CSYR2K='Symmetric rank-2k update',
 CTRMV='Triangular vector product',CTRSV='Triangular vector solve',CTRMM='Triangular matrix product',CTRSM='Triangular matrix solve')
NAMES=list(DRIVERS)+list(BLAS)

def blas(op,d,alpha,beta,trans):
    a=d['A']
    b,c,x,y=[d.get(k) for k in 'BCxy']
    for z in [x,y]:
        if z is not None and z.shape[1]!=1: raise ValueError('Use one column per vector.')
    herm=op.startswith('CHE')
    sym=op.startswith('CSY')
    if herm or sym:
        s=c if op.endswith('K') else a
        if not np.array_equal(s,adj(s) if herm else s.T): raise ValueError('Check Hermitian or symmetric structure.')
    if trans: a=adj(a)
    if op.startswith('CTR'):
        if a.shape[0]!=a.shape[1] or (np.triu(a,1).any() and np.tril(a,-1).any()): raise ValueError('Triangular A required.')
        v=x if x is not None else b
        if len(v)!=len(a): raise ValueError('A and the right side must have matching row counts.')
        return triangular(a,alpha*v) if op in ('CTRSM','CTRSV') else alpha*(a@v)
    if op.endswith('K'):
        def tr(v): return adj(v) if herm else v.T
        if b is not None and a.shape!=b.shape: raise ValueError('A and B must have identical dimensions.')
        z=alpha*(a@tr(a if b is None else b))
        if b is not None: z+=tr(z)
        dest=c
    elif op in ('CGERU','CGERC','CHER','CHER2'):
        if op=='CHER2' and len(x)!=len(y): raise ValueError('Use equal vector lengths.')
        v=x if y is None else y
        z=alpha*(x@(v.T if op=='CGERU' else adj(v)))
        if op=='CHER2': z+=adj(z)
        dest=a
        beta=1.
    elif op.endswith('V'): z,dest=alpha*(a@x),y
    else: z,dest=alpha*(a@b),c
    if dest.shape!=z.shape: raise ValueError('Check destination dimensions.')
    result=z+beta*dest
    if op.startswith('CHER'): result=(result+adj(result))*.5
    return result

def register(api):
    for op in NAMES:
        driver=op in DRIVERS
        tri=op.startswith('CTR')
        solve=driver and op.endswith(('SL','FS','IR'))
        keys='Ax' if solve else 'A'
        if not driver:
            if tri: keys='Ax' if op.endswith('V') else 'AB'
            elif op in ('CGERU','CGERC','CHER2'): keys='Axy'
            elif op=='CHER': keys='Ax'
            elif op.endswith('V'): keys='Axy'
            elif op in ('CHERK','CSYRK'): keys='AC'
            else: keys='ABC'
        a=[[4,'1+i'],[0 if tri else '1+i' if op=='CSYMM' else '1-i',3]]
        examples={'A':a,'B':[[1,'2-i'],['1+i',2]],'C':[[1,0],[0,1]],'x':[['1+i'],[2]],'y':[[1],['2-i']]}
        fields=[]
        for key in keys:
            f=api.T(key,'Right side' if solve and key=='x' else key,examples[key],[key] if key in 'xy' else ['1','2'])
            f['complex']=True
            fields.append(f)
        if not driver and op not in ('CTRMV','CTRSV'): fields.append(api.F('alpha','Real alpha',1))
        if not driver and ('C' in keys or op in ('CGEMV','CHEMV')): fields.append(api.F('beta','Real beta',0))
        if op in ('CGEMV','CGEMM','CGESL','CTRSL','CTRMV','CTRMM','CTRSV','CTRSM'):
            fields.append(api.F('trans','Conjugate transpose A (0 no, 1 yes)',0))
        def handle(p,op=op,keys=keys,driver=driver):
            with np.errstate(invalid='raise',over='raise',divide='raise'):
                d={k:read(p[k]) for k in keys}
                trans=api.integer(p.get('trans',0),0,1)
                meta={}
                piv=None
                if driver: z,meta,piv=dense(op,d['A'],d.get('x'),trans)
                else: z=blas(op,d,api.real(p.get('alpha',1)),api.real(p.get('beta',0)),trans)
                labels=[s+str(i+1) for i in range(z.shape[1]) for s in ('Re ','Im ')]
                rows=np.stack([z.real,z.imag],axis=-1).reshape(len(z),-1)
                if piv is not None:
                    rows=np.column_stack([rows,piv])
                    labels.append('Pivot')
                return api.result(meta,labels,rows.tolist())
        api.register(op.lower(),'D · Complex matrices',op+' · '+(DRIVERS if driver else BLAS)[op],
          'SLATEC · complex single storage','One number per cell, e.g. 2-3i. Enter all matrix elements. Results pair real and imaginary columns.',fields,handle)
