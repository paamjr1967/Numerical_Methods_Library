from .._rt import exp, log, sqrt
from .d1mach import d1mach
from .dbsi0e import dbsi0e
from .dcsevl import dcsevl
from .initds import initds
from .xermsg import xermsg

XMAX_ = [0.0]
XSML_ = [0.0]
FIRST_ = [True]
NTI0_ = [0]
BI0CS = [-0.07660547252839145, 1.9273379539938083, 0.22826445869203013, 0.013048914667072904, 
    0.00043442709008164877, 9.422657686001934e-06, 1.434006289510691e-07, 1.613849069661749e-09, 
    1.3966500445356697e-11, 9.579451725505446e-14, 5.333981859862503e-16, 2.4587160884374706e-18, 
    9.53568089024877e-21, 3.154382039721427e-23, 9.004564101094637e-26, 2.24064736912367e-28, 
    4.9030346032428375e-31, 9.508172606122666e-34]

def dbesi0(_X):
    """Compute the hyperbolic Bessel function of the first kind of order zero."""
    DBESI0 = 0.0
    X = _X[0][_X[1]]
    Y = 0.0
    if FIRST_[0]:
        NTI0_[0] = initds((BI0CS, 0), ([18], 0), ([0.1*d1mach(([3], 0))], 0))
        XSML_[0] = sqrt(4.5*d1mach(([3], 0)))
        XMAX_[0] = log(d1mach(([2], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y > 3.0:
        if Y > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['DBESI0'], 0), (['ABS(X) SO BIG I0 OVERFLOWS'], 0), ([2], 0), ([2], 0))
        DBESI0 = exp(Y)*dbsi0e(_X)
        return DBESI0
    DBESI0 = 1.0
    if Y > XSML_[0]:
        DBESI0 = 2.75 + dcsevl(([Y*Y/4.5 - 1.0], 0), (BI0CS, 0), (NTI0_, 0))
    return DBESI0
