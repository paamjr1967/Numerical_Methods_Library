from .d1mach import d1mach
from .xermsg import xermsg

ONEPL_ = [0.0]
FIRST_ = [True]

def dcsevl(_X, _CS, _N):
    """Evaluate a Chebyshev series."""
    DCSEVL = 0.0
    X = _X[0][_X[1]]
    N = _N[0][_N[1]]
    B0 = B1 = B2 = TWOX = 0.0
    I = NI = 0
    CS_, oCS_ = _CS
    oCS = oCS_ - 1
    if FIRST_[0]:
        ONEPL_[0] = 1.0 + d1mach(([4], 0))
    FIRST_[0] = False
    if N < 1:
        xermsg((['SLATEC'], 0), (['DCSEVL'], 0), (['NUMBER OF TERMS .LE. 0'], 0), ([2], 0), ([2], 0))
    if N > 1000:
        xermsg((['SLATEC'], 0), (['DCSEVL'], 0), (['NUMBER OF TERMS .GT. 1000'], 0), ([3], 0), ([2], 0))
    if abs(X) > ONEPL_[0]:
        xermsg((['SLATEC'], 0), (['DCSEVL'], 0), (['X OUTSIDE THE INTERVAL (-1,+1)'], 0), ([1], 0), ([1], 0))
    B1 = 0.0
    B0 = 0.0
    TWOX = 2.0*X
    for I in range(1, N + 1):
        B2 = B1
        B1 = B0
        NI = N + 1 - I
        B0 = TWOX*B1 - B2 + CS_[oCS+NI]
    DCSEVL = 0.5*(B0 - B2)
    return DCSEVL
