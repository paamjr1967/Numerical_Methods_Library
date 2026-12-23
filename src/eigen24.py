'''EISPACK-style eigenproblems. Shifted QL adapted from netlib.org/eispack/tql2.f.'''
import math
import numpy as np
from complex_matrix import read

NAMES='RG SGEEV CG CGEEV CH CHIEV RSB RSP SSPEV RST RT TQL1 TQL2 FIGI FIGI2 BAKVEC'.split()
TRI={'RST','TQL1','TQL2'}
ASYM={'RT','FIGI','FIGI2','BAKVEC'}

def ql(diag,off):
    n=len(diag)
    scale=max(np.max(abs(diag)),max(abs(off),default=0)) or 1.
    d=diag.copy()/scale
    e=np.append(off/scale,0.)
    z=np.eye(n)
    shift=threshold=0.
    for l in range(n):
        threshold=max(threshold,abs(d[l])+abs(e[l]))
        m=l
        while threshold+abs(e[m])>threshold:m+=1
        steps=0
        while threshold+abs(e[l])>threshold:
            if steps>=30:raise ValueError('QL did not converge within 30 steps at this index.')
            steps+=1
            g=d[l]
            p=(d[l+1]-g)/(2*e[l])
            t=p+math.copysign(math.hypot(p,1),p)
            d[l]=e[l]/t
            dl=d[l+1]=e[l]*t
            h=g-d[l]
            d[l+2:]-=h
            shift+=h
            p=d[m]
            c=c2=1.
            first=e[l+1]
            s=0.
            for i in range(m-1,l-1,-1):
                c3,c2,s2=c2,c,s
                g,h=c*e[i],c*p
                r=math.hypot(p,e[i])
                e[i+1]=s*r
                s,c=e[i]/r,p/r
                p=c*d[i]-s*g
                d[i+1]=h+s*(c*g+s*d[i])
                right=z[:,i+1].copy()
                z[:,i+1]=s*z[:,i]+c*right
                z[:,i]=c*z[:,i]-s*right
            p=-s*s2*c3*first*e[l]/dl
            e[l],d[l]=s*p,c*p
        d[l]+=shift
    ix=np.argsort(d)
    return d[ix]*scale,z[:,ix]

def run(api,k,p):
    cm=k.startswith('C')
    data=read(p['A']).astype(complex) if cm else api.matrix(p['A'],max_rows=96,max_cols=96).astype(np.float32).astype(float)
    n=len(data)
    if k in TRI|ASYM:
        if data.shape[1]!=(2 if k in TRI else 3) or data[0,0]!=0:raise ValueError('Check diagonal columns and start lower with zero.')
        lower,d=data[1:,0],data[:,1]
        upper=lower if k in TRI else data[:-1,2]
        if k in ASYM and data[-1,2]!=0:raise ValueError('End upper with zero.')
        a=np.diag(d)+np.diag(lower,-1)+np.diag(upper,1)
        factors=np.ones(n)
        e=lower.copy()
        if k in ASYM:
            for i,(lo,up) in enumerate(zip(lower,upper)):
                if lo==up==0:continue
                if lo*up<=0:raise ValueError('Opposite entries must have equal signs or both be zero.')
                e[i]=math.sqrt(lo*up)
                factors[i+1]=factors[i]*lo/e[i]
            if k=='FIGI':return api.result({'Order':n},['Diagonal','Lower','Lower squared'],np.column_stack([d,np.r_[0,e],np.r_[0,e**2]]).tolist())
            if k=='FIGI2':return api.result({'Order':n},['Diagonal','Lower','Scale'],np.column_stack([d,np.r_[0,e],factors]).tolist())
            if k=='BAKVEC':
                v=api.matrix(p['B'],max_rows=96,max_cols=96)
                if len(v)!=n:raise ValueError('One vector row per diagonal row is required.')
                return api.result({'Order':n},['Vector '+str(j+1) for j in range(v.shape[1])],(factors[:,None]*v).tolist())
        w,v=ql(d,e)
        v=factors[:,None]*v
        v/=np.linalg.norm(v,axis=0)
    else:
        a=data
        if k in ('RSP','SSPEV'):
            n=(math.isqrt(8*a.size+1)-1)//2
            if min(a.shape)!=1 or n*(n+1)//2!=a.size:raise ValueError('Use a triangular-length column.')
            a=np.zeros((n,n))
            a[np.tril_indices(n)]=data.ravel()
            a=a+np.tril(a,-1).T
        if a.shape!=(n,n):raise ValueError('Enter a square matrix.')
        if k in ('RG','SGEEV','CG','CGEEV'):
            w,v=np.linalg.eig(a)
        else:
            if not np.array_equal(a,a.conj().T):raise ValueError('Enter symmetric or Hermitian data.')
            if k=='RSB' and np.any(np.triu(a,api.integer(p['width'],0,n-1)+1)):raise ValueError('Nonzero outside band.')
            w,v=np.linalg.eigh(a)
    residual=np.linalg.norm(a@v-v*w,axis=0)
    info={'Order':n,'Largest residual':max(residual)}
    if k!='TQL1' and api.integer(p['part'],0,1):
        if np.iscomplexobj(v):
            cols=[s+str(i+1) for i in range(n) for s in ('Re ','Im ')]
            return api.result(info,cols,np.stack([v.real,v.imag],axis=-1).reshape(n,-1).tolist())
        return api.result(info,['Vector '+str(i+1) for i in range(n)],v.tolist())
    return api.result(info,['Real','Imaginary','Residual'],np.column_stack([w.real,w.imag,residual]).tolist())

def register(api):
    for k in NAMES:
        a=[[2,1],[1,2]]
        title='Eigenvalues and right eigenvectors'
        label='Matrix'
        if k in TRI:a=[[0,2],[1,2]];label='Lower, diagonal'
        if k in ASYM:a=[[0,2,1],[4,2,0]];label='Lower, diagonal, upper'
        if k in ('RSP','SSPEV'):a=[[2],[1],[2]];label='Upper triangle by columns'
        f=api.T('A',label,a,[str(j+1) for j in range(len(a[0]))])
        f['complex']=k.startswith('C')
        fields=[f]
        if k=='RSB':fields.append(api.F('width','Superdiagonals',1))
        if k=='BAKVEC':
            fields.append(api.T('B','Vector columns',[[1,1],[-1,1]],['1','2']))
            title='Back-transform eigenvectors'
        elif k.startswith('FIGI'):title='Symmetrize tridiagonal data'
        elif k=='TQL1':title='QL eigenvalues'
        else:fields.append(api.F('part','0 eigenvalues, 1 vectors',0))
        def handle(p,key=k):
            with np.errstate(divide='raise',invalid='raise',over='raise',under='ignore'):return run(api,key,p)
        api.register(k.lower(),'D - Eigenproblems',k+' - '+title,'EISPACK adaptation',label+'. Single input, double working precision.',fields,handle)
