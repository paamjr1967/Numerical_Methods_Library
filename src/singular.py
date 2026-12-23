"""Compact real LINPACK SVDC adaptation. Bidiagonal reduction and implicit QR."""
import math
import numpy as np

NAMES=['SSVDC','DSVDC']

def reflect(x):
    """Unit Householder direction, or None if the vector is zero."""
    t=max(abs(x))
    if not t: return None
    v=x/t
    v[0]+=math.copysign(math.sqrt(v@v),v[0])
    return v/math.sqrt(v@v)

def rotate(a,i,j,c,s):
    x,y=a[:,i].copy(),a[:,j].copy()
    a[:,i],a[:,j]=c*x+s*y,c*y-s*x

def givens(a,b):
    z=math.hypot(a,b)
    return (a/z,b/z,z) if z else (1.,0.,0.)

def svdc(a):
    """Return thin U, descending singular values and V (right vectors in columns)."""
    m,n=a.shape
    if m<n:
        v,d,u=svdc(a.T)
        return u,d,v
    scale=abs(a).max() or 1.
    b=a/scale
    u=np.eye(m,dtype=a.dtype)
    v=np.eye(n,dtype=a.dtype)
    for j in range(n):
        h=reflect(b[j:,j])
        if h is not None:
            w=b[j:,j:]
            w-=2*np.outer(h,h@w)
            u[:,j:]-=2*np.outer(u[:,j:]@h,h)
        if j+2<n:
            h=reflect(b[j,j+1:])
            if h is not None:
                w=b[j:,j+1:]
                w-=2*np.outer(w@h,h)
                v[:,j+1:]-=2*np.outer(v[:,j+1:]@h,h)
    d=b.diagonal().copy()
    e=np.append(b.diagonal(1),a.dtype.type(0))
    eps=np.finfo(a.dtype).eps
    p=n
    steps=0
    while p:
        if steps>100*n: raise ValueError('Bidiagonal QR did not converge.')
        steps+=1
        k=p-2
        while k>=0:
            if abs(e[k])<=eps*(abs(d[k])+abs(d[k+1])):
                e[k]=0
                break
            k-=1
        if k==p-2:
            if d[p-1]<0:
                v[:,p-1]*=-1
                d[p-1]*=-1
            p-=1
            continue
        j=p-1
        while j>k:
            t=abs(e[j])+(abs(e[j-1]) if j>k+1 else 0)
            if abs(d[j])<=eps*t:
                d[j]=0
                break
            j-=1
        if j==p-1:
            f=e[p-2]
            e[p-2]=0
            for i in range(p-2,k,-1):
                c,s,d[i]=givens(d[i],f)
                if i>k+1: f,e[i-1]=-s*e[i-1],c*e[i-1]
                rotate(v,i,p-1,c,s)
        elif j>k:
            f=e[j]
            e[j]=0
            for i in range(j+1,p):
                c,s,d[i]=givens(d[i],f)
                f,e[i]=-s*e[i],c*e[i]
                rotate(u,i,j,c,s)
        else:
            start=k+1
            vals=[d[p-1],d[p-2],e[p-2],d[start],e[start]]
            t=max(map(abs,vals))
            last,prev,off,first,edge=[float(x)/t for x in vals]
            h=((prev+last)*(prev-last)+off**2)/2
            z=(last*off)**2
            shift=z/(h+math.copysign(math.hypot(h,last*off),h)) if z else 0.
            f,g=(first-last)*(first+last)+shift,first*edge
            for i in range(start,p-1):
                c,s,r=givens(f,g)
                if i>start: e[i-1]=r
                f,e[i]=c*d[i]+s*e[i],c*e[i]-s*d[i]
                g,d[i+1]=s*d[i+1],c*d[i+1]
                rotate(v,i,i+1,c,s)
                c,s,d[i]=givens(f,g)
                f,d[i+1]=c*e[i]+s*d[i+1],c*d[i+1]-s*e[i]
                g,e[i+1]=s*e[i+1],c*e[i+1]
                rotate(u,i,i+1,c,s)
            e[p-2]=f
    order=np.argsort(-d)
    return u[:,order],d[order]*scale,v[:,order]

def register(api):
    for name in NAMES:
        def handle(p,T=np.float64 if name=='DSVDC' else np.float32):
            with np.errstate(over='raise',invalid='raise',divide='raise'):
                a=api.matrix(p['A'],96,96).astype(T)
                u,d,v=svdc(a)
                tol=max(a.shape)*np.finfo(T).eps*d[0]
                r=int(sum(d>tol))
                info={'Numerical rank':r,'Rank threshold':tol,'Max reconstruction error':abs((u*d)@v.T-a).max(),
                      'Condition (2-norm)':float(d[0])/float(d[-1]) if r==len(d) else 'Rank deficient'}
                return api.result(info,['Singular value']+['u'+str(i+1) for i in range(len(u))]+['v'+str(i+1) for i in range(len(v))],
                    np.column_stack((d,u.T,v.T)).tolist(),api.line(range(1,len(d)+1),d,'Index','Singular value') if len(d)>1 else None)
        api.register(name.lower(),'D · Singular values',name+' · Compact singular value decomposition',
           'SLATEC LINPACK · '+('double' if name=='DSVDC' else 'single'),'One singular value per row followed by left and right vector components.',[api.A],handle)
