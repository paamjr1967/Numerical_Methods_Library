"""SLATEC B-spline interfaces. Order k means degree k-1. Clamped endpoints."""
import math
import numpy as np

TITLE=dict(INTRV='Locate a knot interval',BSPVN='Basis values',BSPVD='Basis derivatives',
 BINTK='Interpolate at prescribed knots',BINT4='Cubic interpolation with endpoint conditions',
 BSPDR='Derivative coefficients',BSPEV='Simultaneous derivatives',BVALU='Spline value or derivative',
 BSPPP='Convert to polynomial pieces',BSQAD='Definite spline integral',PPVAL='Polynomial piece evaluation',
 PPQAD='Integrate polynomial pieces')
MAP={p+op:op for p in ('','D') for op in TITLE}
MAP.update(BSPLVN='BSPVN',BSPLVD='BSPVD')
NAMES=list(MAP)

def validate(t,k):
    n=len(t)-k
    if n<k or np.any(np.diff(t)<0) or not t[k-1]<t[n]:
        raise ValueError('Use nondecreasing knots with at least twice the order and a positive domain.')
    if not (np.all(t[:k]==t[0]) and np.all(t[n:]==t[-1])) or np.any(t[k:]<=t[:-k]):
        raise ValueError('Repeat each end knot exactly k times. Internal multiplicity cannot exceed k.')
    return n

def basis(t,k,x):
    """All normalized basis values by the Cox-de Boor recurrence."""
    if x<t[k-1] or x>t[-k]: raise ValueError('Point outside spline domain.')
    b=np.zeros(len(t)-1,dtype=t.dtype)
    b[len(t)-k-1 if x==t[-k] else np.searchsorted(t,x,side='right')-1]=1
    for j in range(1,k):
        span=t[j:]-t[:-j]
        z=np.divide(b,span,out=np.zeros_like(b),where=span!=0)
        b=(x-t[:-j-1])*z[:-1]+(t[j+1:]-x)*z[1:]
    return b

def derive(t,k,c,d):
    """Return reduced knots, order and coefficients of derivative d."""
    for _ in range(d):
        span=t[k:-1]-t[1:-k]
        # A repeated knot can create a zero-support basis. Use one-sided pieces.
        num=(k-1)*np.diff(c,axis=0)
        den=span.reshape((-1,)+(1,)*(c.ndim-1))
        c=np.divide(num,den,out=np.zeros_like(num),where=den>0)
        t,k=t[1:-1],k-1
    return t,k,c

def value(t,k,c,x,d=0):
    t,k,c=derive(t,k,c,d)
    return basis(t,k,x)@c

def pieces(t,k,c):
    """Rows contain left, right and successive derivatives at the left endpoint."""
    knots=np.unique(t)
    return np.asarray([[l,r,*[value(t,k,c,l,d) for d in range(k)]] for l,r in zip(knots,knots[1:])],dtype=t.dtype)

def polynomial(row,x,d=0):
    return math.fsum(float(a)*(float(x)-float(row[0]))**i/math.factorial(i) for i,a in enumerate(row[2+d:]))

def integrate_pp(rows,a,b):
    if b<a: return -integrate_pp(rows,b,a)
    if a<rows[0,0] or b>rows[-1,1]: raise ValueError('Limits outside the pieces.')
    terms=[]
    for l,r,*v in rows:
        lo,hi=max(l,a),min(r,b)
        if hi>lo:
            terms.extend(float(c)*((hi-l)**i-(lo-l)**i)/math.factorial(i) for i,c in enumerate(v,1))
    return math.fsum(terms)

def integrate(t,k,c,a,b):
    if b<a: return -integrate(t,k,c,b,a)
    if a<t[0] or b>t[-1]: raise ValueError('Limits outside spline domain.')
    nodes,w=np.polynomial.legendre.leggauss((k+1)//2)
    points=np.unique(np.r_[a,t[(t>a)&(t<b)],b])
    return math.fsum((r-l)/2*float(weight)*value(t,k,c,t.dtype.type(l+(r-l)*(node+1)/2))
                     for l,r in zip(points,points[1:]) for node,weight in zip(nodes,w))

def interpolate(t,k,data,ends=None):
    """Solve collocation equations, optionally augmented by two derivative rows."""
    n=validate(t,k)
    if data.shape!=(n-(2 if ends else 0),2) or np.any(np.diff(data[:,0])<=0):
        raise ValueError('Check point count and use strictly increasing x values.')
    a=[basis(t,k,x) for x in data[:,0]]
    y=data[:,1].tolist()
    if ends:
        for x,(d,v) in zip([t[0],t[-1]],ends):
            a.append(value(t,k,np.eye(n,dtype=t.dtype),x,d))
            y.append(v)
    try: return np.linalg.solve(np.asarray(a),np.asarray(y,dtype=t.dtype))
    except np.linalg.LinAlgError as exc: raise ValueError('Singular interpolation matrix. Check sites and knots.') from exc

def register(api):
    F=api.F
    for name,op in MAP.items():
        def column(key,label,values): return api.T(key,label,[[v] for v in values],[label])
        knots=column('knots','Knots',[0,0,0,0,1,1,1,1])
        fields=[F('k','Order (degree + 1)',4),knots]
        at=F('x','Evaluation point',.5)
        d=F('d','Derivative order',0)
        sites=api.T('points','Interpolation data',[[0,0],[.25,.015625],[.75,.421875],[1,1]],['x','y'])
        if op=='INTRV': fields=[column('knots','Knots',[0,.25,.75,1]),at]
        elif op=='BINT4':
            fields=[sites,F('ld','Left derivative order (1 or 2)',2),F('lv','Left derivative',0),
                    F('rd','Right derivative order (1 or 2)',2),F('rv','Right derivative',0)]
        elif op=='BINTK': fields.append(sites)
        elif op.startswith('PP'):
            fields=[api.T('A','Pieces [left, right, value, slope, ...]',[[0,1,0,0,0,6]],['Left','Right','Value','D1','D2','D3'])]
            fields+=api.pair(0,1) if op=='PPQAD' else [at,d]
        else:
            if op not in ('BSPVN','BSPVD'): fields.append(column('coeff','Coefficients',[0,0,0,1]))
            if op in ('BVALU','BSPEV','BSPVN','BSPVD'): fields.append(at)
            if op in ('BVALU','BSPEV','BSPVD','BSPDR'): fields.append(d if op=='BVALU' else F('d','Highest derivative',2))
            if op=='BSQAD': fields+=api.pair(0,1)
        def handle(p,op=op,T=np.float64 if name.startswith('D') else np.float32):
            def col(k): return api.matrix(p[k],140,1).astype(T).ravel()
            def arg(k): return T(api.real(p[k]))
            if op.startswith('PP'):
                z=api.matrix(p['A'],128,12).astype(T)
                if z.shape[1]<3 or np.any(z[:,1]<=z[:,0]) or np.any(z[1:,0]!=z[:-1,1]):
                    raise ValueError('Use contiguous intervals and at least one value per piece.')
                if op=='PPQAD': return api.result({'Integral':integrate_pp(z,arg('a'),arg('b'))})
                x=arg('x')
                if not z[0,0]<=x<=z[-1,1]: raise ValueError('Outside polynomial domain.')
                i=np.searchsorted(z[:,0],x,side='right')-1
                return api.result({'Value':polynomial(z[i],x,api.integer(p['d'],0,z.shape[1]-3))})
            if op=='BINT4':
                data=api.matrix(p['points'],126,2).astype(T)
                k=4
                t=np.r_[np.repeat(data[0,0],3),data[:,0],np.repeat(data[-1,0],3)]
            else: t=col('knots')
            if op=='INTRV':
                if np.any(np.diff(t)<0): raise ValueError('Knots must be ordered.')
                i=int(np.searchsorted(t,arg('x'),side='right'))
                return api.result({'Left index':max(1,i),'Flag':-1 if i==0 else int(i==len(t))})
            if op!='BINT4': k=api.integer(p['k'],1,10)
            n=validate(t,k)
            d=api.integer(p.get('d',0),0,k-1)
            labels=['D'+str(j) for j in range(d+1)]
            if op.startswith('BINT'):
                ends=None
                if op=='BINT4': ends=[(api.integer(p[key+'d'],1,2),arg(key+'v')) for key in 'lr']
                else: data=api.matrix(p['points'],128,2).astype(T)
                c=interpolate(t,k,data,ends)
                q=np.linspace(t[0],t[-1],201,dtype=T)
                return api.result({'Order':k,'Coefficient count':n},['Knot','Coefficient'],[[x,c[i] if i<n else None] for i,x in enumerate(t)],api.line(q,[value(t,k,c,x) for x in q]))
            if op in ('BSPVN','BSPVD'):
                eye=np.eye(n,dtype=T)
                mat=np.column_stack([value(t,k,eye,arg('x'),j) for j in range(d+1)])
                return api.result({'Basis sum':sum(mat[:,0])},['Index']+labels,[[i+1,*r] for i,r in enumerate(mat)])
            c=col('coeff')
            if len(c)!=n: raise ValueError('Coefficient count must equal knot count minus order.')
            if op=='BSPDR':
                levels=[derive(t,k,c,j)[2] for j in range(d+1)]
                return api.result({},labels,[[v[i] if i<len(v) else None for v in levels] for i in range(n)])
            if op=='BSPPP': return api.result({},['Left','Right']+['D'+str(j) for j in range(k)],pieces(t,k,c).tolist())
            if op=='BSQAD': return api.result({'Integral':integrate(t,k,c,arg('a'),arg('b'))})
            if op=='BVALU': return api.result({'Value':value(t,k,c,arg('x'),d)})
            return api.result({s:value(t,k,c,arg('x'),j) for j,s in enumerate(labels)})
        desc='Use clamped knots with each endpoint repeated exactly k times.' if op not in ('BINT4','INTRV','PPVAL','PPQAD') else 'Use increasing coordinates and consult the example for column order.'
        api.register(name.lower(),'E · B-splines and polynomial pieces',name+' · '+TITLE[op],'SLATEC · '+('double' if name.startswith('D') else 'single storage'),desc,fields,handle)
