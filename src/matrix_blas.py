"""Real Level 2 and Level 3 BLAS. Dense, unit-stride, non-unit diagonal interface."""
import numpy as np
from extra_lin import triangular

OPS=dict(GEMV='General matrix-vector product',SYMV='Symmetric matrix-vector product',
 TRMV='Triangular matrix-vector product',TRSV='Triangular vector solve',
 GER='Outer product update',SYR='Symmetric rank-one update',SYR2='Symmetric rank-two update',
 GEMM='General matrix product',SYMM='Symmetric matrix product',SYRK='Symmetric rank-k update',
 SYR2K='Symmetric rank-2k update',TRMM='Triangular matrix product',TRSM='Triangular matrix solve')
NAMES=[p+k for p in 'SD' for k in OPS]
FORM=dict(GEMV='alpha A x + beta y',SYMV='alpha A x + beta y',TRMV='A x',TRSV='Solve A z = x',
 GER='A + alpha x y^T',SYR='A + alpha x x^T',SYR2='A + alpha (x y^T + y x^T)',
 GEMM='alpha A B + beta C',SYMM='alpha A B + beta C',SYRK='alpha A A^T + beta C',
 SYR2K='alpha (A B^T + B A^T) + beta C',TRMM='alpha A B',TRSM='Solve A Z = alpha B')
ARGS=dict(GEMV='Axy',SYMV='Axy',TRMV='Ax',TRSV='Ax',GER='Axy',SYR='Ax',SYR2='Axy',
 GEMM='ABC',SYMM='ABC',SYRK='AC',SYR2K='ABC',TRMM='AB',TRSM='AB')

def product(a,b):
    """Accumulate a dense product using successive rank-one contributions."""
    if a.shape[1]!=b.shape[0]: raise ValueError('Inner dimensions must agree.')
    c=np.zeros((len(a),b.shape[1]),dtype=a.dtype)
    for k in range(a.shape[1]):
        c+=a[:,k:k+1]*b[k:k+1,:]
    return c

def compute(op,data,alpha=1,beta=0,transpose=False,right=False):
    """Return a dense result; vectors are n by 1 arrays. No inputs are modified."""
    a=data['A'].T if transpose else data['A']
    b,c,x,y=(data.get(k) for k in 'BCxy')
    def combine(u,v,w=1,z=1):
        if u.shape!=v.shape: raise ValueError('Update must match the destination shape.')
        return w*u+z*v
    if op.startswith('SY'):
        s=c if op.endswith('K') else a
        if not np.array_equal(s,s.T): raise ValueError('A full symmetric target or coefficient is required.')
    if op.startswith('TR'):
        if a.shape[0]!=a.shape[1] or (np.tril(a,-1).any() and np.triu(a,1).any()):
            raise ValueError('A must be square and triangular.')
        rhs=x if x is not None else b
        if right: a,rhs=a.T,rhs.T
        if len(a)!=len(rhs): raise ValueError('Incompatible triangular system.')
        r=triangular(a,alpha*rhs) if op in ('TRSV','TRSM') else alpha*product(a,rhs)
        return r.T if right else r
    if op in ('GEMV','SYMV'): return combine(product(a,x),y,alpha,beta)
    if op in ('GER','SYR','SYR2'):
        r=product(x,(x if op=='SYR' else y).T)
        if op=='SYR2': r=combine(r,r.T)
        return combine(a,r,1,alpha)
    if op.endswith('K'):
        if op=='SYR2K' and b.shape!=data['A'].shape: raise ValueError('A and B must have matching shapes.')
        r=product(a,a.T if op=='SYRK' else (b if transpose else b.T))
        if op=='SYR2K': r=combine(r,r.T)
    else: r=product(b,a) if right else product(a,b)
    return combine(r,c,alpha,beta)

def register(api):
    for name in NAMES:
        op=name[1:]
        fields=[]
        for key in ARGS[op]:
            if key in 'xy':
                fields.append(api.T(key,'Column '+key,[[1],[2]] if key=='x' else [[3],[4]],[key]))
            else:
                values={'A':[[2,1],[0 if op.startswith('TR') else 1,3]],'B':[[1,2],[3,4]],'C':[[1,0],[0,1]]}
                fields.append(api.T(key,'Matrix '+key,values[key],[key+'1',key+'2']))
        if 'alpha' in FORM[op]: fields.append(api.F('alpha','Scale alpha',1))
        if 'beta' in FORM[op]: fields.append(api.F('beta','Scale beta',0))
        if op.startswith(('TR','GEM')) or op.endswith('K'):
            fields.append(api.F('trans','Transpose A'+(' and B' if op=='SYR2K' else '')+' (0 no, 1 yes)',0))
        if op=='GEMM': fields.append(api.F('tb','Transpose B (0 no, 1 yes)',0))
        if op in ('SYMM','TRMM','TRSM'): fields.append(api.F('right','A on the right (0 no, 1 yes)',0))
        def handle(p,name=name,op=op):
            T=np.float64 if name[0]=='D' else np.float32
            with np.errstate(over='raise',invalid='raise',divide='raise'):
                d={k:api.matrix(p[k],128,1 if k in 'xy' else 128).astype(T) for k in ARGS[op]}
                if api.integer(p.get('tb',0),0,1): d['B']=d['B'].T
                r=compute(op,d,T(api.real(p.get('alpha',1))),T(api.real(p.get('beta',0))),
                    api.integer(p.get('trans',0),0,1),api.integer(p.get('right',0),0,1))
            return api.result({'Rows':len(r),'Columns':r.shape[1]},['Result '+str(j+1) for j in range(r.shape[1])],r.tolist())
        api.register(name.lower(),'D · Matrix BLAS',name+' · '+OPS[op],'SLATEC BLAS · '+('double' if name[0]=='D' else 'single'),
            FORM[op]+'. Formula shown for default orientation. Enter complete matrices, including zeros.',fields,handle)
