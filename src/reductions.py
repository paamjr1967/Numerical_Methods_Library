'''EISPACK adaptations with explicit transformation matrices.
See netlib.org/eispack/{orthes,elmhes,tred3,htridi}.f.
'''
import math
import numpy as np
from complex_matrix import read

TRI=set('TRED1 TRED3 TRBAK1 TRBAK3 HTRID3 HTRIDI HTRIB3 HTRIBK BANDR'.split())
ELIM=set('ELMHES ELTRAN ELMBAK COMHES COMBAK'.split())
ORTH=set('ORTHES ORTRAN ORTBAK CORTH CORTB'.split())
BACK=set('TRBAK1 TRBAK3 HTRIB3 HTRIBK ORTBAK CORTB ELMBAK COMBAK'.split())
PACK=set('TRED3 TRBAK3 HTRID3 HTRIB3'.split())
NAMES=sorted(TRI|ELIM|ORTH)

def reduce_matrix(a,elimination=False,tri=False):
    n=len(a)
    h=a.copy()
    q=np.eye(n,dtype=a.dtype)
    for j in range(n-2):
        k=j+1
        if elimination:
            # Apply the same interchange on both sides before eliminating.
            i=k+int(np.argmax(abs(h[k:,j])))
            if h[i,j]==0:continue
            h[[k,i]]=h[[i,k]]
            h[:,[k,i]]=h[:,[i,k]]
            q[:,[k,i]]=q[:,[i,k]]
            v=h[k+1:,j]/h[k,j]
            h[k+1:]-=np.outer(v,h[k])
            h[:,k]+=h[:,k+1:]@v
            q[:,k]+=q[:,k+1:]@v
        else:
            v=h[k:,j].copy()
            length=np.linalg.norm(v)
            if length==0:continue
            phase=v[0]/abs(v[0]) if v[0]!=0 else 1.
            v[0]+=phase*length
            v/=np.linalg.norm(v)
            h[k:]-=2*np.outer(v,v.conj()@h[k:])
            h[:,k:]-=2*np.outer(h[:,k:]@v,v.conj())
            q[:,k:]-=2*np.outer(q[:,k:]@v,v.conj())
        h[k+1:,j]=0
    if tri:
        # Rotate the basis phases to make the subdiagonal real and nonnegative.
        e=h.diagonal(-1)
        for i,t in enumerate(e):
            if t!=0:q[:,i+1:]*=t/abs(t)
        h=np.diag(h.diagonal().real)+np.diag(abs(e),1)+np.diag(abs(e),-1)
    return h,q

def run(api,k,p):
    cm=k.startswith(('C','H'))
    def grid(key):
        return read(p[key]).astype(complex) if cm else api.matrix(p[key],max_rows=96,max_cols=96).astype(np.float32).astype(float)
    a=grid('A')
    if k in PACK:
        v=a.ravel()
        n=(math.isqrt(8*len(v)+1)-1)//2
        if min(a.shape)!=1 or n*(n+1)//2!=len(v):raise ValueError('Enter a triangular-length column.')
        a=np.zeros((n,n),dtype=v.dtype)
        for j in range(n):
            start=j*(j+1)//2
            a[:j+1,j]=v[start:start+j+1]
            a[j,:j]=a[:j,j].conj()
    n=len(a)
    if n!=a.shape[1]:raise ValueError('Enter a square matrix.')
    if k in TRI and not np.array_equal(a,a.conj().T):raise ValueError('Require symmetric or Hermitian data.')
    if k=='BANDR' and np.any(np.triu(a,api.integer(p['width'],0,n-1)+1)):
        raise ValueError('Nonzero element outside band.')
    h,q=reduce_matrix(a,k in ELIM,k in TRI)
    info={'Order':n,'Max absolute AQ - QH':float(np.max(abs(a@q-q@h)))}
    if k in BACK:
        b=grid('B')
        if len(b)!=n:raise ValueError('Enter one vector row per matrix row.')
        out=q@b
    elif k in ('ORTRAN','ELTRAN') or api.integer(p['part'],0,1):out=q
    elif k in TRI:
        lower=np.r_[0.,h.diagonal(-1)]
        return api.result(info,['Lower','Diagonal','Lower squared'],np.column_stack([lower,h.diagonal(),lower**2]).tolist())
    else:out=h
    if np.iscomplexobj(out):
        cols=[t+str(i+1) for i in range(out.shape[1]) for t in ('Re ','Im ')]
        out=np.stack([out.real,out.imag],axis=-1).reshape(n,-1)
    else:cols=['Column '+str(j+1) for j in range(out.shape[1])]
    return api.result(info,cols,out.tolist())

def register(api):
    for k in NAMES:
        a=[[4,1,2],[1,3,1],[2,1,5]]
        if k in PACK:a=[[4],[1],[3],[2],[1],[5]]
        fields=[api.T('A','Upper triangle by columns' if k in PACK else 'Original matrix A',a,['1','2','3'][:len(a[0])])]
        title='Tridiagonal reduction' if k in TRI else 'Hessenberg reduction'
        if k=='BANDR':fields.append(api.F('width','Superdiagonals',2))
        if k in BACK:
            title='Back-transform vectors'
            fields.append(api.T('B','Reduced vector columns',[[1],[0],[0]],['1']))
        elif k in ('ORTRAN','ELTRAN'):title='Transformation matrix'
        else:fields.append(api.F('part','0 reduced form, 1 transformation Q',0))
        for f in fields:
            if f['kind']=='table':f['complex']=k.startswith(('C','H'))
        def handle(p,key=k):
            with np.errstate(over='raise',invalid='raise',divide='raise'):return run(api,key,p)
        api.register(k.lower(),'D - Matrix reductions',k+' - '+title,'EISPACK adaptation',
                     'Use original input. '+('Pivoted elimination.' if k in ELIM else 'Householder reflections.'),fields,handle)
