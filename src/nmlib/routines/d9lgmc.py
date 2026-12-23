from .._rt import exp, log, sqrt
from .d1mach import d1mach
from .dcsevl import dcsevl
from .initds import initds
from .xermsg import xermsg

XBIG_ = [0.0]
XMAX_ = [0.0]
FIRST_ = [True]
NALGM_ = [0]
ALGMCS = [0.16663894804518634, -1.384948176067564e-05, 9.81082564692473e-09, -1.809129475572494e-11, 
    6.221098041892606e-14, -3.399615005417722e-16, 2.683181998482699e-18, -2.868042435334643e-20, 
    3.9628370610464347e-22, -6.831888753985767e-24, 1.4292273559424982e-25, -3.5475981581010704e-27, 
    1.025680058010471e-28, -3.401102254316749e-30, 1.276642195630063e-31]

def d9lgmc(_X):
    """Compute the log Gamma correction factor so that LOG(DGAMMA(X)) = LOG(SQRT(2*PI)) + (X-5.)*LOG(X) - X + D9LGMC(X)."""
    D9LGMC = 0.0
    X = _X[0][_X[1]]
    if FIRST_[0]:
        NALGM_[0] = initds((ALGMCS, 0), ([15], 0), ([d1mach(([3], 0))], 0))
        XBIG_[0] = 1.0/sqrt(d1mach(([3], 0)))
        XMAX_[0] = exp(min(log(d1mach(([2], 0))/12.0), -log(12.0*d1mach(([1], 0)))))
    FIRST_[0] = False
    if X < 10.0:
        xermsg((['SLATEC'], 0), (['D9LGMC'], 0), (['X MUST BE GE 10'], 0), ([1], 0), ([2], 0))
    if X >= XMAX_[0]:
        D9LGMC = 0.0
        xermsg((['SLATEC'], 0), (['D9LGMC'], 0), (['X SO BIG D9LGMC UNDERFLOWS'], 0), ([2], 0), ([1], 0))
        return D9LGMC
    D9LGMC = 1.0/(12.0*X)
    if X < XBIG_[0]:
        D9LGMC = dcsevl(([2.0*(10.0/X)**2 - 1.0], 0), (ALGMCS, 0), (NALGM_, 0))/X
    return D9LGMC
