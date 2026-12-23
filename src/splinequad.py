'''Product quadrature on clamped splines and piecewise cubics.'''
import numpy as np
import bspline
from panels import adaptive

NAMES=[p+k for p in ('','D') for k in ('BFQAD','PFQAD','BSGQ8','PPGQ8')]

def run(api,p,op,T):
    def data(key):
        return api.matrix(p[key],max_rows=128).astype(T).astype(float)
    if op.startswith('B'):
        k=api.integer(p['order'],1,8)
        t,c=data('knots'),data('coef')
        if t.shape[1]!=1 or c.shape[1]!=1:raise ValueError('Use one column per vector.')
        t,c=t[:,0],c[:,0]
        if len(c)!=bspline.validate(t,k):raise ValueError('Coefficient count must equal knot count minus order.')
        rows=bspline.pieces(t,k,c)
    else:
        rows=data('pieces')
        k=4
        if rows.shape[1]!=6 or np.any(rows[:,1]<=rows[:,0]) or np.any(rows[:-1,1]!=rows[1:,0]):
            raise ValueError('Use consecutive positive-width cubic pieces with six fields.')
    d=api.integer(p['d'],0,k-1)
    a,b=[api.real(T(api.real(p[key]))) for key in ('a','b')]
    tol=api.real(p['tol'])
    if not 1e-12<=tol<=1:raise ValueError('Tolerance must be between 1e-12 and 1.')
    sign=1 if a<=b else -1
    a,b=sorted((a,b))
    if a<rows[0,0] or b>rows[-1,1]:raise ValueError('Bounds outside spline domain.')
    f=api.f_from(p)
    active=[row for row in rows if max(a,row[0])<min(b,row[1])]
    if op.endswith('8') and len(active)>1:raise ValueError('Use one span or choose BFQAD or PFQAD.')
    details=[]
    for row in active:
        l,r=max(a,row[0]),min(b,row[1])
        val,e,n,ok=adaptive(lambda x:f(x)*bspline.polynomial(row,x,d),l,r,max(1e-14,tol/len(active)),True)
        details.append([l,r,sign*val,e,n,ok])
        if sum(v[4] for v in details)>64000:raise ValueError('Evaluation budget exceeded. Split the interval.')
    return api.result({'Integral':T(sum(v[2] for v in details)),'Evaluations':sum(v[4] for v in details),
                       'Tolerance met':all(v[5] for v in details) and sum(v[3] for v in details)<=tol},
                      ['Left','Right','Contribution','Difference','Calls','Met'],details)

def register(api):
    for name in NAMES:
        op=name.removeprefix('D')
        if op.startswith('B'):
            fields=[api.F('order','Spline order',3),api.T('knots','Clamped knots',[[v] for v in [0,0,0,1,1,1]],['Knot']),
                    api.T('coef','B-spline coefficients',[[0],[0],[1]],['Coefficient'])]
        else:
            fields=[api.T('pieces','Cubic pieces at left endpoint',[[0,1,0,0,2,0]],['Left','Right','Value','D1','D2','D3'])]
        fields+=[api.expression('x'),api.F('d','Spline derivative order',0)]+api.pair(0,1)+[api.F('tol','Absolute tolerance',1e-8)]
        api.register(name.lower(),'H - Spline integration',name+' - '+('B-spline' if op.startswith('B') else 'Piecewise cubic')+' product',
                     'SLATEC adaptation','Integrate f(x) times a spline derivative. '+('Keep bounds in one span.' if op.endswith('8') else 'Splits at knots.'),
                     fields,lambda p,k=op,t=np.float64 if name.startswith('D') else np.float32:run(api,p,k,t))
