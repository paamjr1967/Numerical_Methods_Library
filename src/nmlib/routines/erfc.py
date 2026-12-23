from .._rt import exp, log, sqrt
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
SQRTPI = 1.772453850905516
NTERF_ = [0]
NTERFC_ = [0]
NTERC2_ = [0]
XSML_ = [0.0]
XMAX_ = [0.0]
SQEPS_ = [0.0]
ERFCS = [-0.049046121234691806, -0.14226120510371365, 0.010035582187599796, -0.000576876469976748, 
    2.7419931252196e-05, -1.104317550734e-06, 3.848875542e-08, -1.180858253e-09, 3.2334215e-11, 
    -7.99101e-13, 1.799e-14, -3.71e-16, 7e-18]
ERFCCS = [0.0715179310202925, -0.026532434337606717, 0.001711153977920853, -0.000163751663458512, 
    1.9871293500549e-05, -2.843712412769e-06, 4.60616130901e-07, -8.2277530261e-08, 1.5921418724e-08, 
    -3.295071356e-09, 7.22343973e-10, -1.66485584e-10, 4.0103931e-11, -1.0048164e-11, 2.608272e-12, 
    -6.99105e-13, 1.92946e-13, -5.4704e-14, 1.5901e-14, -4.729e-15, 1.432e-15, -4.39e-16, 1.38e-16, 
    -4.8e-17]
ERC2CS = [-0.0696013466023095, -0.04110133936262089, 0.003914495866689626, -0.000490639565054897, 
    7.157479001377e-05, -1.1530716341312e-05, 1.994670590201e-06, -3.64266647159e-07, 6.94437261e-08, 
    -1.3712209021e-08, 2.788389661e-09, -5.81416472e-10, 1.23892049e-10, -2.6906391e-11, 5.942614e-12, 
    -1.332386e-12, 3.02804e-13, -6.9666e-14, 1.6208e-14, -3.809e-15, 9.04e-16, -2.16e-16, 5.2e-17]

def erfc(_X):
    """Compute the complementary error function."""
    ERFC = 0.0
    X = _X[0][_X[1]]
    ETA = TXMAX = Y = 0.0
    if FIRST_[0]:
        ETA = 0.1*r1mach(([3], 0))
        NTERF_[0] = inits((ERFCS, 0), ([13], 0), ([ETA], 0))
        NTERFC_[0] = inits((ERFCCS, 0), ([24], 0), ([ETA], 0))
        NTERC2_[0] = inits((ERC2CS, 0), ([23], 0), ([ETA], 0))
        XSML_[0] = -sqrt(-log(SQRTPI*r1mach(([3], 0))))
        TXMAX = sqrt(-log(SQRTPI*r1mach(([1], 0))))
        XMAX_[0] = TXMAX - 0.5*log(TXMAX)/TXMAX - 0.01
        SQEPS_[0] = sqrt(2.0*r1mach(([3], 0)))
    FIRST_[0] = False
    if X > XSML_[0]:
        if X > XMAX_[0]:
            xermsg((['SLATEC'], 0), (['ERFC'], 0), (['X SO BIG ERFC UNDERFLOWS'], 0), ([1], 0), ([1], 0))
            ERFC = 0.0
            return ERFC
        Y = abs(X)
        if Y > 1.0:
            Y = Y*Y
            if Y <= 4.0:
                ERFC = exp(-Y)/abs(X)*(0.5 + csevl(([(8.0/Y - 5.0)/3.0], 0), (ERC2CS, 0), (NTERC2_, 0)))
            if Y > 4.0:
                ERFC = exp(-Y)/abs(X)*(0.5 + csevl(([8.0/Y - 1.0], 0), (ERFCCS, 0), (NTERFC_, 0)))
            if X < 0.0:
                ERFC = 2.0 - ERFC
            return ERFC
        if Y < SQEPS_[0]:
            ERFC = 1.0 - 2.0*X/SQRTPI
        if Y >= SQEPS_[0]:
            ERFC = 1.0 - X*(1.0 + csevl(([2.0*X*X - 1.0], 0), (ERFCS, 0), (NTERF_, 0)))
        return ERFC
    ERFC = 2.0
    return ERFC
