'''Reduced BLAS interfaces. Upper packed columns and full band grids.'''
import math
import numpy as np
from complex_matrix import read

NAMES='CGBMV CHBMV CHPMV CHPR CHPR2 CROTG CSCAL CTBMV CTBSV CTPMV CTPSV DNRM2 SNRM2 SCNRM2 SDSDOT SCOPY ICOPY ISWAP'.split()

def result(api,z,info=None):
    a=np.asarray(z,dtype=np.complex64).reshape(-1)
    return api.result(info or {},['Re 1','Im 1'],np.column_stack([a.real,a.imag]).tolist())

def run(api,k,p):
    cm=k.startswith('C') or k=='SCNRM2'
    def vector(key):
        a=read(p[key]).astype(complex) if cm else api.matrix(p[key])
        if a.shape[1]!=1:raise ValueError('Use one column per vector.')
        if k.startswith('I'):return [api.integer(t,-2147483648,2147483647) for t in a[:,0]]
        if cm or k=='DNRM2':return a[:,0]
        return a[:,0].astype(np.float32).astype(float)
    x=vector('x')
    y=vector('y') if 'y' in p else None
    if y is not None and k!='CGBMV' and len(x)!=len(y):raise ValueError('Match vector lengths.')
    if k.endswith('NRM2'):
        norm=math.hypot(*x.real,*x.imag)
        return api.result({'Norm':norm if k=='DNRM2' else np.float32(norm)})
    if k.endswith('COPY'):return api.result({'Length':len(x)},['Copy'],[[v] for v in x])
    if k=='ISWAP':return api.result({'Length':len(x)},['New x','New y'],[list(row) for row in zip(y,x)])
    if k=='SDSDOT':
        bias=np.float32(api.real(p['bias']))
        return api.result({'Value':np.float32(math.fsum([float(bias),*(x*y)]))})
    if k=='CROTG':
        if len(x)!=2:raise ValueError('Enter a then b in two rows.')
        a,b=x
        if a==0:c,s,r=0.,1+0j,b
        else:
            norm=math.hypot(abs(a),abs(b))
            c=abs(a)/norm
            s=(a/abs(a))*b.conjugate()/norm
            r=(a/abs(a))*norm
        return result(api,[s,r],{'Cosine':np.float32(c),'Row order':'s, r'})
    alpha=complex(read(p['alpha'])[0,0]) if 'alpha' in p else 1.
    if k=='CSCAL':return result(api,alpha*x)
    a=read(p['A']).astype(complex)
    n=len(x)
    if k[2]=='P':
        if min(a.shape)!=1 or a.size!=n*(n+1)//2:raise ValueError('Use n(n+1)/2 packed entries.')
        v=a.ravel()
        a=np.zeros((n,n),complex)
        for j in range(n):
            start=j*(j+1)//2
            a[:j+1,j]=v[start:start+j+1]
            if k[1]=='H':a[j,:j]=a[:j,j].conj()
    else:
        u=api.integer(p['upper'],0,a.shape[1]-1)
        l=api.integer(p['lower'],0,len(a)-1) if k=='CGBMV' else (0 if k[1]=='T' else u)
        if np.any(np.triu(a,u+1)) or np.any(np.tril(a,-l-1)):raise ValueError('Nonzero value outside the band.')
    if k[1]=='H':
        if not np.array_equal(a,a.conj().T):raise ValueError('Use Hermitian data with real diagonal.')
        if k.startswith('CHPR'):
            if k=='CHPR':a+=api.real(p['scale'])*np.outer(x,x.conj())
            else:
                v=alpha*np.outer(x,y.conj())
                a+=v+v.conj().T
            return result(api,[a[i,j] for j in range(n) for i in range(j+1)])
    if 'op' in p:a=(a,a.T,a.conj().T)[api.integer(p['op'],0,2)]
    if a.shape[1]!=n or (k!='CGBMV' and len(a)!=n):raise ValueError('Check matrix and vector dimensions.')
    if k[1]=='T':
        if api.integer(p['unit'],0,1):np.fill_diagonal(a,1)
        if k.endswith('SV'):
            if np.any(a.diagonal()==0):raise ValueError('Zero triangular pivot.')
            b=x.copy()
            for i in (reversed(range(n)) if not p['op'] else range(n)):
                b[i]=(b[i]-a[i,:i]@b[:i]-a[i,i+1:]@b[i+1:])/a[i,i]
            return result(api,b)
        return result(api,a@x)
    if len(y)!=len(a):raise ValueError('Match y to the output length.')
    beta=complex(read(p['beta'])[0,0])
    return result(api,alpha*(a@x)+beta*y)

def register(api):
    for k in NAMES:
        cm=k.startswith('C') or k=='SCNRM2'
        def col(key,title,v):return api.T(key,title,[[t] for t in v],[key])
        fields=[]
        matrix=k.startswith(('CG','CH','CT'))
        if matrix:
            if k[2]=='P':fields.append(col('A','Packed upper triangle',[2,1,3]))
            else:
                fields.extend([api.T('A','Full grid',[[2,1],[0 if k[1]=='T' else 1,3]],['1','2']),api.F('upper','Superdiagonals',1)])
                if k=='CGBMV':fields.append(api.F('lower','Subdiagonals',1))
            if k[1]!='H':fields.append(api.F('op','0 original, 1 transpose, 2 adjoint',0))
            if k[1]=='T':fields.append(api.F('unit','Use unit diagonal (1 yes, 0 no)',0))
        fields.append(col('x','a and b' if k=='CROTG' else 'Vector x',[1,2]))
        mv=k in ('CGBMV','CHPMV','CHBMV')
        if mv or k in ('CHPR2','ISWAP','SDSDOT'):fields.append(col('y','Vector y',[2,1]))
        if mv or k in ('CHPR2','CSCAL'):fields.append(col('alpha','Alpha',[1]))
        if mv:fields.append(col('beta','Beta',[0]))
        if k=='CHPR':fields.append(api.F('scale','Real alpha',1))
        if k=='SDSDOT':fields.append(api.F('bias','Offset',0))
        for f in fields:
            if f['kind']=='table':f['complex']=cm
        def handle(p,key=k):
            with np.errstate(over='raise',invalid='raise',divide='raise'):
                for label in ('alpha','beta'):
                    if label in p and read(p[label]).shape!=(1,1):raise ValueError('Use one scalar cell.')
                return run(api,key,p)
        title={'CGBMV':'General band product','CHBMV':'Hermitian band product','CHPMV':'Packed Hermitian product','CHPR':'Rank-one update','CHPR2':'Rank-two update','CROTG':'Complex rotation','CSCAL':'Complex scaling','CTBMV':'Triangular band product','CTBSV':'Triangular band solve','CTPMV':'Packed triangular product','CTPSV':'Packed triangular solve','SDSDOT':'Offset dot product','ISWAP':'Integer exchange'}.get(k,'Euclidean norm' if k.endswith('NRM2') else 'Vector copy')
        api.register(k.lower(),'D - Vector and band operations',k+' - '+title,'BLAS adaptation',
                     'Use upper packed columns or full band grids.' if matrix else 'Enter one value per row.',fields,handle)
