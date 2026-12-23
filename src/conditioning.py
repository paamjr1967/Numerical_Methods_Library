'''Small-matrix LINPACK adaptations with explicit inverse-column norm calculation.'''
import math
import numpy as np
from complex_matrix import read,lu

OPS={'GECO':'General','GBCO':'General band','TRCO':'Triangular','POCO':'Positive definite',
     'PBCO':'Positive definite band','PPCO':'Packed positive definite'}
NAMES=[p+k for p in 'SDC' for k in OPS]

def unpack(api,p,name):
    op=name[1:]
    a=read(p['A']) if name[0]=='C' else api.matrix(p['A'],max_rows=96,max_cols=96).astype(np.float32 if name[0]=='S' else float)
    a=a.astype(complex if name[0]=='C' else float)
    if op=='PPCO':
        v=a.ravel()
        n=(math.isqrt(1+8*len(v))-1)//2
        if min(a.shape)!=1 or n*(n+1)//2!=len(v):raise ValueError('Use one packed vector of triangular length.')
        a=np.zeros((n,n),dtype=v.dtype)
        for j in range(n):
            start=j*(j+1)//2
            a[:j+1,j]=v[start:start+j+1]
            a[j,:j]=a[:j,j].conj()
    n=len(a)
    if n!=a.shape[1]:raise ValueError('Use a square matrix.')
    if op=='TRCO' and np.any(np.triu(a,1)) and np.any(np.tril(a,-1)):
        raise ValueError('Enter a lower or upper triangular matrix.')
    if op in ('GBCO','PBCO'):
        u=api.integer(p['upper'],0,n-1)
        l=api.integer(p['lower'],0,n-1) if op=='GBCO' else u
        if np.any(np.triu(a,u+1)) or np.any(np.tril(a,-l-1)):
            raise ValueError('Nonzero entry outside the specified band.')
    if op.startswith('P') and not np.array_equal(a,a.conj().T):
        raise ValueError('Use symmetric or Hermitian input.')
    return a

def magnitudes(a):
    return abs(a.real)+abs(a.imag)

def analyze(api,p,name):
    with np.errstate(over='raise',invalid='raise',divide='raise'):
        a=unpack(api,p,name)
        n=len(a)
        scale=float(max(np.max(abs(a.real)),np.max(abs(a.imag)))) or 1.
        a=a.real/scale+1j*(a.imag/scale) if name[0]=='C' else a/scale
        positive=name[1]=='P'
        singular=False
        if positive:
            try:factor=np.linalg.cholesky(a).conj().T
            except np.linalg.LinAlgError as e:raise ValueError('Matrix must be positive definite.') from e
        elif name[1:]=='TRCO':
            factor=a
            singular=bool(np.any(a.diagonal()==0))
        else:
            try:factor,piv=lu(a)
            except ValueError:singular=True
        inv=np.eye(n,dtype=a.dtype)
        if not singular:
            if positive:
                inv=np.linalg.solve(factor,np.linalg.solve(factor.conj().T,inv))
            elif name[1:]=='TRCO':inv=np.linalg.solve(a,inv)
            else:
                for k,j in enumerate(piv):
                    inv[[k,j]]=inv[[j,k]]
                    inv[k+1:]+=np.outer(factor[k+1:,k],inv[k])
                for k in reversed(range(n)):
                    inv[k]=(inv[k]-factor[k,k+1:]@inv[k+1:])/factor[k,k]
            if not np.all(np.isfinite(inv)):raise ValueError('Inverse exceeds working range.')
            norms=magnitudes(inv).sum(axis=0)
            j=int(norms.argmax())
            z=inv[:,j]/norms[j]
            rc=(1./norms[j])/magnitudes(a).sum(axis=0).max()
        else:
            z=np.linalg.svd(a)[2][-1].conj()
            z=z/magnitudes(z).sum()
            rc=0.
        eps=np.finfo(float if name[0]=='D' else np.float32).eps
        status='Singular' if singular else ('Near singular at input precision' if rc<=eps else 'Above precision threshold')
        meta={'Order':n,'Reciprocal condition':rc,'Status':status,
              'Relative image norm':magnitudes(a@z).sum()/(magnitudes(a).sum(axis=0).max() or 1.)}
        if name[0]=='C':return api.result(meta,['Re 1','Im 1'],np.column_stack([z.real,z.imag]).tolist())
        return api.result(meta,['Direction z'],[[v] for v in z])

def register(api):
    for name in NAMES:
        op=name[1:]
        data=[[4],[1],[3]] if op=='PPCO' else [[4,1],[0 if op=='TRCO' else 1,3]]
        field=api.T('A','Upper triangle by columns' if op=='PPCO' else 'Full matrix A',data,['1','2'][:len(data[0])])
        field['complex']=name[0]=='C'
        fields=[field]
        if op=='GBCO':fields.append(api.F('lower','Subdiagonals',1))
        if op in ('GBCO','PBCO'):fields.append(api.F('upper','Superdiagonals',1))
        api.register(name.lower(),'D - Matrix conditioning',name+' - '+OPS[op],
                     'LINPACK adaptation','Small reciprocal values indicate sensitivity. Output is a normalized direction.',
                     fields,lambda p,key=name:analyze(api,p,key))
