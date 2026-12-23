"""Unit-stride real packed and band BLAS. Calculator input uses full matrices."""
import numpy as np
OPS=dict(GBMV='General band product',SBMV='Symmetric band product',SPMV='Symmetric packed product',
 SPR='Packed rank-one update',SPR2='Packed rank-two update',TBMV='Triangular band product',
 TBSV='Triangular band solve',TPMV='Triangular packed product',TPSV='Triangular packed solve')
NAMES=[p+k for p in 'SD' for k in OPS]

def compute(op,a,x,y=None,alpha=1.,beta=0.,width=0,lower=0,trans=False):
    """Pack columns, then multiply, update or substitute. Triangular A is upper."""
    m,n=a.shape
    general=op=='GBMV'
    sym=op.startswith('S')
    tri=op.startswith('T')
    update=op.startswith('SPR')
    if not general and m!=n: raise ValueError('Expected square matrix.')
    if sym and not np.array_equal(a,a.T): raise ValueError('Symmetric A required.')
    if tri and np.tril(a,-1).any(): raise ValueError('Enter an upper triangular matrix.')
    if 'P' in op: width=n-1
    if np.triu(a,width+1).any() or np.tril(a,-1-(width if sym else lower)).any():
        raise ValueError('Nonzero outside specified band.')
    size=m if trans else n
    if len(x)!=size or (y is not None and len(y)!=(n if trans else m)):
        raise ValueError('Check vector dimensions.')
    if not general: lower=0
    cols=[(max(0,j-width),a[max(0,j-width):min(m,j+lower+1),j].copy()) for j in range(n)]
    if update:
        for j,(lo,v) in enumerate(cols):
            if y is None: v+=alpha*x[:j+1]*x[j]
            else: v+=alpha*(x[:j+1]*y[j]+y[:j+1]*x[j])
        return np.concatenate([v for _,v in cols])
    if op.endswith('SV'):
        z=x.copy()
        for j in (range(n) if trans else reversed(range(n))):
            lo,v=cols[j]
            if v[-1]==0: raise ValueError('Zero triangular diagonal.')
            if trans: z[j]=(z[j]-v[:-1]@z[lo:j])/v[-1]
            else:
                z[j]/=v[-1]
                z[lo:j]-=v[:-1]*z[j]
        return z
    z=np.zeros(n if trans else m,dtype=a.dtype)
    for j,(lo,v) in enumerate(cols):
        section=slice(lo,lo+len(v))
        if trans: z[j]=v@x[section]
        else: z[section]+=x[j]*v
        if sym: z[j]+=v[:-1]@x[lo:j]
    return z if tri else alpha*z+beta*y

def register(api):
    for name in NAMES:
        op=name[1:]
        tri=op.startswith('T')
        fields=[api.T('A','Upper triangular matrix' if tri else 'Matrix A',[[4,1],[0 if tri else 1,3]],['A1','A2']),
                api.T('vx','Right-hand side' if op.endswith('SV') else 'Vector x',[[2],[3]],['x'])]
        if not tri and op!='SPR': fields.append(api.T('vy','Vector y',[[1],[1]],['y']))
        if not tri: fields.append(api.F('alpha','Scale alpha',1))
        if not tri and not op.startswith('SPR'): fields.append(api.F('beta','Scale beta',0))
        if op[1]=='B': fields.append(api.F('width','Superdiagonals',1))
        if op=='GBMV': fields.append(api.F('lower','Subdiagonals',1))
        if not op.startswith('S'): fields.append(api.F('trans','Transpose (0 no, 1 yes)',0))
        def handle(p,op=op,T=np.float64 if name[0]=='D' else np.float32):
            with np.errstate(over='raise',invalid='raise',divide='raise'):
                a=api.matrix(p['A'],128,128).astype(T)
                def vec(k): return api.matrix(p[k],128,1).astype(T).ravel()
                v=compute(op,a,vec('vx'),vec('vy') if 'vy' in p else None,T(api.real(p.get('alpha',1))),
                    T(api.real(p.get('beta',0))),api.integer(p.get('width',0),0,a.shape[1]-1),
                    api.integer(p.get('lower',0),0,a.shape[0]-1),api.integer(p.get('trans',0),0,1))
                return api.result({},['Index','Packed upper' if op.startswith('SPR') else 'Value'],[[j+1,u] for j,u in enumerate(v)])
        desc='Enter full A. '
        if tri: desc+='Use upper triangular A with explicit diagonal.'
        elif op.startswith('SPR'): desc+='Returns updated upper triangle packed by columns.'
        else: desc+='Returns alpha times the product plus beta times y.'
        api.register(name.lower(),'D · Compact matrix BLAS',name+' · '+OPS[op],'SLATEC BLAS · '+('double' if name[0]=='D' else 'single'),desc,fields,handle)
