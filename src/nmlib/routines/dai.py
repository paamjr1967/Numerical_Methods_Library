from .._rt import _pow, cos, exp, log, sqrt
from .d1mach import d1mach
from .d9aimp import d9aimp
from .daie import daie
from .dcsevl import dcsevl
from .initds import initds
from .xermsg import xermsg

XMAX_ = [0.0]
X3SML_ = [0.0]
FIRST_ = [True]
NAIF_ = [0]
NAIG_ = [0]
AIFCS = [-0.03797135849667, 0.05919188853726364, 0.0009862928057727998, 6.848843819076567e-06, 
    2.5942025962194713e-08, 6.176612774081375e-11, 1.0092454172466118e-13, 1.2014792511179938e-16, 
    1.0882945588716992e-19, 7.751377219668488e-23, 4.4548112037175636e-26, 2.1092845231692343e-29, 
    8.370173591074134e-33]
AIGCS = [0.018152365581161272, 0.021572563166010757, 0.0002567835698748325, 1.4265214119792405e-06, 
    4.572114920018043e-09, 9.52517084356471e-12, 1.3925634605771398e-14, 1.5070999142762378e-17, 
    1.2559148312567778e-20, 8.306307377082133e-24, 4.465753849371857e-27, 1.9900855034518868e-30, 
    7.4702885256533335e-34]

def dai(_X):
    """Evaluate the Airy function."""
    DAI = 0.0
    X = _X[0][_X[1]]
    THETA_ = [0.0]
    XM_ = [0.0]
    Z = XMAXT = 0.0
    if FIRST_[0]:
        NAIF_[0] = initds((AIFCS, 0), ([13], 0), ([0.1*d1mach(([3], 0))], 0))
        NAIG_[0] = initds((AIGCS, 0), ([13], 0), ([0.1*d1mach(([3], 0))], 0))
        X3SML_[0] = _pow(d1mach(([3], 0)), 0.3334)
        XMAXT = _pow(-(1.5*log(d1mach(([1], 0)))), 0.6667)
        XMAX_[0] = XMAXT - XMAXT*log(XMAXT)/(4.0*sqrt(XMAXT) + 1.0) - 0.01
    FIRST_[0] = False
    if X >= -1.0:
        if X > 1.0:
            if X > XMAX_[0]:
                DAI = 0.0
                xermsg((['SLATEC'], 0), (['DAI'], 0), (['X SO BIG AI UNDERFLOWS'], 0), ([1], 0), ([1], 0))
                return DAI
            DAI = daie(_X)*exp(-(2.0*X*sqrt(X)/3.0))
            return DAI
        Z = 0.0
        if abs(X) > X3SML_[0]:
            Z = X**3
        DAI = 0.375 + (dcsevl(([Z], 0), (AIFCS, 0), (NAIF_, 0)) - X*(0.25 + dcsevl(([Z], 0), (AIGCS, 0), (NAIG_, 0))))
        return DAI
    d9aimp(_X, (XM_, 0), (THETA_, 0))
    DAI = XM_[0]*cos(THETA_[0])
    return DAI
