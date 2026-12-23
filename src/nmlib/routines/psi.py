from .._rt import _aint, log, sqrt
from .cot import cot
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
PI = 3.141592653589793
NTPSI_ = [0]
NTAPSI_ = [0]
XBIG_ = [0.0]
DXREL_ = [0.0]
PSICS = [-0.03805708083521792, 0.49141539302938714, -0.05681574782124473, 0.008357821225914313, 
    -0.001333232857994342, 0.000220313287069308, -3.7040238178456e-05, 6.283793654854e-06, 
    -1.071263908506e-06, 1.83128394654e-07, -3.1353509361e-08, 5.372808776e-09, -9.21168141e-10, 
    1.57981265e-10, -2.7098646e-11, 4.648722e-12, -7.97527e-13, 1.36827e-13, -2.3475e-14, 4.027e-15, 
    -6.91e-16, 1.18e-16, -2e-17]
APSICS = [-0.0204749044678185, -0.0101801271534859, 5.59718725387e-05, -1.291717657e-06, 5.72858606e-08, 
    -3.8213539e-09, 3.397434e-10, -3.74838e-11, 4.899e-12, -7.344e-13, 1.233e-13, -2.28e-14, 4.5e-15, 
    -9e-16, 2e-16, -0.0]

def psi(_X):
    """Compute the Psi (or Digamma) function."""
    PSI = 0.0
    X = _X[0][_X[1]]
    Y = AUX = 0.0
    N = I = 0
    if FIRST_[0]:
        NTPSI_[0] = inits((PSICS, 0), ([23], 0), ([0.1*r1mach(([3], 0))], 0))
        NTAPSI_[0] = inits((APSICS, 0), ([16], 0), ([0.1*r1mach(([3], 0))], 0))
        XBIG_[0] = 1.0/sqrt(r1mach(([3], 0)))
        DXREL_[0] = sqrt(r1mach(([4], 0)))
    FIRST_[0] = False
    Y = abs(X)
    if Y >= 2.0:
        AUX = 0.0
        if Y < XBIG_[0]:
            AUX = csevl(([8.0/(Y*Y) - 1.0], 0), (APSICS, 0), (NTAPSI_, 0))
        if X < 0.0:
            PSI = log(abs(X)) - 0.5/X + AUX - PI*cot(([PI*X], 0))
        if X > 0.0:
            PSI = log(X) - 0.5/X + AUX
        return PSI
    N = int(X)
    if X < 0.0:
        N = N - 1
    Y = X - N
    N = N - 1
    PSI = csevl(([2.0*Y - 1.0], 0), (PSICS, 0), (NTPSI_, 0))
    if N == 0:
        return PSI
    N = -N
    if X == 0.0:
        xermsg((['SLATEC'], 0), (['PSI'], 0), (['X IS 0'], 0), ([2], 0), ([2], 0))
    if X < 0.0 and X + N - 2 == 0.0:
        xermsg((['SLATEC'], 0), (['PSI'], 0), (['X IS A NEGATIVE INTEGER'], 0), ([3], 0), ([2], 0))
    if X < -0.5 and abs((X - _aint(X - 0.5))/X) < DXREL_[0]:
        xermsg((['SLATEC'], 0), (['PSI'], 0), (['ANSWER LT HALF PRECISION BECAUSE X TOO NEAR NEGATIVE INTEGER'], 0), ([1], 0), ([1], 0))
    for I in range(1, N + 1):
        PSI = PSI - 1.0/(X + I - 1)
    return PSI
