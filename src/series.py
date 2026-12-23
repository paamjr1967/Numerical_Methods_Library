"""SLATEC FNLIB Chebyshev methods and machine constants for IEEE binary types."""
import numpy as np
NAMES=['CSEVL','DCSEVL','INITS','INITDS','R1MACH','D1MACH']

def constants(T):
    """Return the five SLATEC real machine constants in Fortran index order."""
    fi=np.finfo(T)
    return [fi.tiny,fi.max,fi.epsneg,fi.eps,T(np.log10(2.0))]

def evaluate(coeff,x,T):
    """Evaluate c0/2 + sum c[k] T_k(x) with Clenshaw recurrence."""
    if not 1<=len(coeff)<=1000 or abs(x)>1+np.finfo(T).eps:
        raise ValueError('Use 1–1000 coefficients and −1 ≤ x ≤ 1.')
    b0=b1=T(0)
    for c in reversed(coeff):
        b2,b1=b1,b0
        b0=T(2)*T(x)*b1-b2+T(c)
    return T(.5)*(b0-b2)

def retain(coeff,eta):
    """Accumulate absolute tails in single precision as in INITS and INITDS."""
    if not len(coeff) or eta<0: raise ValueError('Supply coefficients and a nonnegative tolerance.')
    err=np.float32(0)
    for i in reversed(range(len(coeff))):
        err+=abs(np.float32(coeff[i]))
        if err>np.float32(eta): return i+1
    return 1

def register(api):
    for name in NAMES:
        T=np.float64 if name in ('DCSEVL','D1MACH','INITDS') else np.float32
        if name.endswith('MACH'):
            fields=[api.F('index','Constant index (1–5)',4)]
            desc='1 smallest normal, 2 largest finite, 3 spacing below one, 4 spacing above one, 5 log10 of radix.'
            title='Floating-point constants'
        else:
            fields=[api.T('coeff','Chebyshev coefficients in ascending order',[[2],[.5],[.125],[.001]],['Coefficient'])]
            if name.startswith('INIT'):
                fields.append(api.F('eta','Absolute tail tolerance',.01))
                desc='Returns the retained term count. Check accuracy if all terms are required.'
                title='Truncate Chebyshev series'
            else:
                fields.append(api.F('x','Evaluation point',.5))
                desc='The first coefficient is halved. Use −1 ≤ x ≤ 1.'
                title='Evaluate Chebyshev series'
        def handle(p,T=T):
            if 'index' in p: return api.result({'Constant':constants(T)[api.integer(p['index'],1,5)-1]})
            coeff=api.matrix(p['coeff'],max_cols=1)[:,0].astype(T)
            if 'eta' in p:
                k=retain(coeff,api.real(p['eta']))
                return api.result({'Terms retained':k,'All terms needed':k==len(coeff)})
            return api.result({'Value':evaluate(coeff,api.real(p['x']),T)})
        api.register(name.lower(),'R · Machine constants' if name.endswith('MACH') else 'C · Chebyshev series',name+' · '+title,'SLATEC · '+('double' if T==np.float64 else 'single'),desc,fields,handle)
