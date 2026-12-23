'''Interactive SLATEC PCHIP and weighted spline fitting adaptations.'''
import numpy as np
import bspline,hermite
from fitting32 import constrained

PAIRS=[('PCHKT','DPCHKT','Cubic knot vector'),('PCHBS','DPCHBS','Hermite to B-spline'),
       ('PCHIC','DPCHIC','Hermite endpoint controls'),('EFC','DEFC','Weighted spline fit'),
       ('FC','DFC','Constrained spline fit')]
NAMES=[k for a,b,_ in PAIRS for k in (a,b)]

def knots(x,mode):
    left,right=x[1]-x[0],x[-1]-x[-2]
    if mode==0:left=right=0.
    if mode==2:left,right=right,left
    return np.repeat(np.r_[x[0]-left,x,x[-1]+right],2)

def convert(t,y,d):
    # DPCHBS uses one coefficient on each side of a double knot.
    widths=np.diff(t[::2])
    return np.column_stack((y-widths[:-1]*d/3,y+widths[1:]*d/3)).ravel()

def endpoints(api,x,y,bc):
    d,switches=hermite.slopes(x,y)
    if bc.shape!=(2,2):raise ValueError('Enter left and right endpoint rows.')
    for j,(mode,val) in enumerate(bc):
        mode=api.integer(mode,-4,4)
        if not mode:continue
        side=1 if j==0 else -1
        u,v,s=x[::side],y[::side],d[::side]
        h=u[1]-u[0]
        sec=(v[1]-v[0])/h
        if abs(mode)==1:slope=val
        elif abs(mode)==2:
            if len(x)<3:raise ValueError('Second derivative control needs at least three nodes.')
            slope=(6*sec-2*s[1]-h*val)/4
        else:
            m=abs(mode)
            if len(x)<m:raise ValueError('Insufficient nodes for endpoint polynomial.')
            slope=hermite.endpoint(u[:m][::-1],(np.diff(v[:m])/np.diff(u[:m]))[::-1])
        if mode<0:slope=np.sign(sec)*np.clip(np.sign(sec)*slope,0,3*abs(sec))
        s[0]=slope
    return d,switches

def run(api,p,k,T):
    def data(key,n,limit=128):
        arr=api.matrix(p[key],max_rows=limit).astype(T).astype(float)
        if arr.shape[1]!=n:raise ValueError('Check the number of columns for '+key)
        return arr
    def vector(label,v,info,plot=None):
        return api.result(info,[label],v.astype(T)[:,None].tolist(),plot)
    if k<3:
        a=data('points',(1,3,2)[k],64)
        x=a[:,0]
        if len(x)<2 or np.any(np.diff(x)<=0):raise ValueError('Use at least two strictly increasing nodes.')
        grid=np.linspace(x[0],x[-1],161)
        if k==2:
            y=a[:,1]
            d,changes=endpoints(api,x,y,data('bc',2))
            plot=api.line(grid,hermite.evaluate(x,y,d,grid)[0])
            return api.result({'Direction changes':changes},['x','Value','Slope'],np.column_stack([x,y,d]).astype(T).tolist(),plot)
        t=knots(x,api.integer(p['mode'],0,2))
        info={'Order':4,'Knots':len(t),'Coefficients':len(t)-4}
        if k==0:return vector('Knot',t,info)
        y,d=a[:,1],a[:,2]
        plot=api.line(grid,hermite.evaluate(x,y,d,grid)[0])
        if api.integer(p['part'],0,1):return vector('Knot',t,info,plot)
        return vector('Coefficient',convert(t,y,d),info,plot)
    order=api.integer(p['order'],1,8)
    t=data('knots',1,40)[:,0]
    n=bspline.validate(t,order)
    x,y,sd=data('points',3).T
    if np.any(sd<0):raise ValueError('Standard deviations must be nonnegative.')
    sd=np.where(sd==0,1.,sd)
    def row(z,j=0):
        if not 0<=j<order:raise ValueError('Derivative must be less than the order.')
        if not j:return bspline.basis(t,order,z)
        knots2,k2,c=bspline.derive(t,order,np.eye(n),j)
        return bspline.basis(knots2,k2,z)@c
    a=np.array([row(u) for u in x])
    design=a/sd[:,None]
    target=y/sd
    info={'Coefficients':n,'Design rank':int(np.linalg.matrix_rank(design))}
    if k==3:c=np.linalg.lstsq(design,target,rcond=None)[0]
    else:
        eq,rhs,ge,lo=[],[],[],[]
        for u,v,code in data('constraints',3,8):
            code=api.integer(code,-1,4*order-1)
            if code==-1:continue
            j,kind=divmod(code,4)
            r=row(u,j)
            if kind<2:
                sign=1 if kind==1 else -1
                ge.append(sign*r)
                lo.append(sign*v)
            else:
                eq.append(r if kind==2 else r-row(v,j))
                rhs.append(v if kind==2 else 0.)
        mat=lambda rows:np.array(rows).reshape(-1,n)
        c,err,count=constrained(design,target,mat(eq),np.array(rhs),mat(ge),np.array(lo),[[-1,i] for i in range(len(lo))],1e-10)
        info.update({'Maximum violation':err,'Faces examined':count})
    info['Weighted residual norm']=np.linalg.norm(design@c-target)
    grid=np.linspace(t[0],t[-1],201)
    plot=api.line(grid,[row(u)@c for u in grid])
    if api.integer(p['part'],0,1):
        return api.result(info,['x','Observed','Fitted','Residual'],np.column_stack([x,y,a@c,y-a@c]).astype(T).tolist(),plot)
    return vector('Coefficient',c,info,plot)

def register(api):
    for k,(single,double,title) in enumerate(PAIRS):
        if k<3:
            rows=[[0,0,0],[1,1,2],[2,4,4],[3,9,6]]
            n=(1,3,2)[k]
            fields=[api.T('points','Ordered nodes',[r[:n] for r in rows],['x','y','Slope'][:n])]
            if k<2:fields.append(api.F('mode','0 clamped, 1 extended, 2 periodic placement',0))
            if k==1:fields.append(api.F('part','0 coefficients, 1 knots',0))
            if k==2:fields.append(api.T('bc','Endpoints, left then right',[[0,0],[0,0]],['Mode','Value']))
            hint='Use distinct increasing x. See README for endpoint modes.'
        else:
            fields=[api.T('points','Observations',[[i,i*i,1] for i in range(5)],['x','y','Std dev']),
                    api.F('order','Order (degree plus one)',3),
                    api.T('knots','Clamped knots',[[u] for u in [0,0,0,2,4,4,4]],['Knot'])]
            if k==4:fields.append(api.T('constraints','Code = 4 times derivative + type',[[0,0,2]],['x','Target','Code']))
            fields.append(api.F('part','0 coefficients, 1 fitted table',0))
            hint='Repeat each boundary knot as many times as the order. Zero deviation gives unit weight.'
        for name,T in ((single,np.float32),(double,np.float64)):
            def handle(p,index=k,cast=T):
                with np.errstate(over='raise',divide='raise',invalid='raise'):return run(api,p,index,cast)
            api.register(name.lower(),'K - Spline fitting and conversion',name+' - '+title,'SLATEC adaptation',hint,fields,handle)
