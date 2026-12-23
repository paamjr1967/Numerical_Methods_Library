'''Real Carlson integrals. Adapted from netlib.org/slatec/src/{drc,drf,drd,drj}.f.
Extra duplication steps replace the higher-order terminal polynomials.
'''
from math import sqrt, fsum
import numpy as np

ARGS={'RC':'xy','RF':'xyz','RD':'xyz','RJ':'xyzp'}
NAMES=[prefix+k for prefix in ('','D') for k in ARGS]

def rc(x,y):
    # RC is RF with two identical arguments.
    for _ in range(64):
        avg=(x+2*y)/3
        s=(y-avg)/avg
        if abs(s)<1e-5:
            return (1+s*s*(0.3+s/7))/sqrt(avg)
        lam=2*sqrt(x)*sqrt(y)+y
        x,y=(x+lam)/4,(y+lam)/4
    raise ArithmeticError('RC iteration limit')

def integral(kind,x,y,z=None,p=None):
    '''Return the real symmetric integral on the restricted positive domain.'''
    values=[v for v in (x,y,z,p) if v is not None]
    if any(v!=0 and not 1e-40<=v<=1e40 for v in values):
        raise ValueError('Use zero or positive arguments from 1e-40 to 1e40.')
    if kind=='RC':
        if not y: raise ValueError('RC requires y > 0.')
        return rc(x,y)
    if (x,y,z).count(0)>1 or (kind=='RD' and not z) or (kind=='RJ' and not p):
        raise ValueError('At most one zero among x,y,z. RD needs z > 0 and RJ needs p > 0.')
    terms=[]
    factor=1.
    for _ in range(64):
        # Multiplicities cancel the first-order term around the mean.
        args=(x,y,z)+{'RF':(),'RD':(z,z),'RJ':(p,p)}[kind]
        avg=fsum(args)/len(args)
        if max(abs(v-avg) for v in args)<=1e-9*avg:
            if kind=='RF':return 1/sqrt(avg)
            return fsum(terms+[factor/(avg*sqrt(avg))])
        a,b,c=map(sqrt,(x,y,z))
        lam=a*b+a*c+b*c
        if kind=='RD':
            terms.append(3*factor/(c*(z+lam)))
        elif kind=='RJ':
            alpha=(p*(a+b+c)+a*b*c)**2
            beta=p*(p+lam)**2
            terms.append(3*factor*rc(alpha,beta))
            p=(p+lam)/4
        factor/=4
        x,y,z=((v+lam)/4 for v in (x,y,z))
    raise ArithmeticError('Duplication iteration limit')

def register(api):
    for name in NAMES:
        op=name.removeprefix('D')
        def handle(params,k=op,T=np.float64 if name.startswith('D') else np.float32):
            with np.errstate(over='raise',under='ignore'):
                raw=[api.real(params[key]) for key in ARGS[k]]
                if T==np.float32 and any(v and not 1e-24<=v<=1e24 for v in raw):
                    raise ValueError('Use zero or positive arguments from 1e-24 to 1e24.')
                value=integral(k,*[float(T(v)) for v in raw])
                return api.result({'Value':T(value)})
        api.register(name.lower(),'C - Elliptic integrals',name+' - Carlson '+op,
            'SLATEC C14 - '+('double' if name.startswith('D') else 'single I/O'),
            'Nonnegative inputs. At most one zero in x,y,z. RC needs positive y, RD positive z, RJ positive p.',
            [api.F(key,'Argument '+key,i+1) for i,key in enumerate(ARGS[op])],handle)
