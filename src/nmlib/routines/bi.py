from .._rt import _pow, exp, log, sin, sqrt
from .bie import bie
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .r9aimp import r9aimp
from .xermsg import xermsg

FIRST_ = [True]
NBIF_ = [0]
NBIG_ = [0]
NBIF2_ = [0]
NBIG2_ = [0]
X3SML_ = [0.0]
XMAX_ = [0.0]
BIFCS = [-0.01673021647198665, 0.10252335834249446, 0.0017083092507381517, 1.186254546774468e-05, 
    4.493290701779e-08, 1.0698207143e-10, 1.7480643e-13, 2.081e-16, 1.8e-19]
BIGCS = [0.02246622324857452, 0.03736477545301955, 0.00044476218957212, 2.47080756363e-06, 7.91913533e-09, 
    1.649807e-11, 2.411e-14, 2e-17]
BIF2CS = [0.0998457269381604, 0.47862497786300556, 0.02515521196043301, 0.0005820693885232645, 
    7.4997659644377e-06, 6.13460287034e-08, 3.462753885e-10, 1.428891e-12, 4.4962e-15, 1.11e-17]
BIG2CS = [0.03330566214551434, 0.16130921512319707, 0.006319007309613428, 0.0001187904568162517, 
    1.30453458862e-06, 9.3741259955e-09, 4.74580188e-11, 1.783107e-13, 5.167e-16, 1.1e-18]

def bi(_X):
    """Evaluate the Bairy function (the Airy function of the second kind)."""
    BI = 0.0
    X = _X[0][_X[1]]
    XM_ = [0.0]
    THETA_ = [0.0]
    ETA = Z = 0.0
    if FIRST_[0]:
        ETA = 0.1*r1mach(([3], 0))
        NBIF_[0] = inits((BIFCS, 0), ([9], 0), ([ETA], 0))
        NBIG_[0] = inits((BIGCS, 0), ([8], 0), ([ETA], 0))
        NBIF2_[0] = inits((BIF2CS, 0), ([10], 0), ([ETA], 0))
        NBIG2_[0] = inits((BIG2CS, 0), ([10], 0), ([ETA], 0))
        X3SML_[0] = _pow(ETA, 0.3333)
        XMAX_[0] = _pow(1.5*log(r1mach(([2], 0))), 0.6666)
    FIRST_[0] = False
    if X >= -1.0:
        if X > 1.0:
            if X > 2.0:
                if X > XMAX_[0]:
                    xermsg((['SLATEC'], 0), (['BI'], 0), (['X SO BIG THAT BI OVERFLOWS'], 0), ([1], 0), ([2], 0))
                BI = bie(_X)*exp(2.0*X*sqrt(X)/3.0)
                return BI
            Z = (2.0*X**3 - 9.0)/7.0
            BI = 1.125 + csevl(([Z], 0), (BIF2CS, 0), (NBIF2_, 0)) + X*(0.625 + csevl(([Z], 0), (BIG2CS, 0), (NBIG2_, 0)))
            return BI
        Z = 0.0
        if abs(X) > X3SML_[0]:
            Z = X**3
        BI = 0.625 + csevl(([Z], 0), (BIFCS, 0), (NBIF_, 0)) + X*(0.4375 + csevl(([Z], 0), (BIGCS, 0), (NBIG_, 0)))
        return BI
    r9aimp(_X, (XM_, 0), (THETA_, 0))
    BI = XM_[0]*sin(THETA_[0])
    return BI
