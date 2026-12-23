from .._rt import _idiv
from .dnsq import dnsq
from .xermsg import xermsg

FACTOR = 100.0
ONE = 1.0
ZERO = 0.0

def dnsqe(_FCN, _JAC, _IOPT, _N, _X, _FVEC, _TOL, _NPRINT, _INFO, _WA, _LWA):
    """An easy-to-use code to find a zero of a system of N nonlinear functions in N variables by a modification of the Powell hybrid method."""
    IOPT = _IOPT[0][_IOPT[1]]
    N_, oN = _N
    TOL = _TOL[0][_TOL[1]]
    NPRINT = _NPRINT[0][_NPRINT[1]]
    INFO_, oINFO = _INFO
    LWA = _LWA[0][_LWA[1]]
    NFEV_ = [0]
    NJEV_ = [0]
    INDEX = J = LR = MAXFEV = ML = MODE = MU = 0
    EPSFCN = XTOL = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    FVEC_, oFVEC_ = _FVEC
    oFVEC = oFVEC_ - 1
    WA_, oWA_ = _WA
    oWA = oWA_ - 1
    INFO_[oINFO] = 0
    if not (IOPT < 1 or IOPT > 2 or N_[oN] <= 0 or TOL < ZERO or LWA < _idiv(3*(N_[oN]*N_[oN]) + 13*N_[oN], 2)):
        MAXFEV = 100*(N_[oN] + 1)
        if IOPT == 2:
            MAXFEV = 2*MAXFEV
        XTOL = TOL
        ML = N_[oN] - 1
        MU = N_[oN] - 1
        EPSFCN = ZERO
        MODE = 2
        for J in range(1, N_[oN] + 1):
            WA_[oWA+J] = ONE
        LR = _idiv(N_[oN]*(N_[oN] + 1), 2)
        INDEX = 6*N_[oN] + LR
        dnsq(_FCN, _JAC, _IOPT, _N, _X, _FVEC, (WA_, oWA+INDEX+1), _N, ([XTOL], 0), ([MAXFEV], 0), ([ML], 0), ([MU], 0), ([EPSFCN], 0), (WA_, oWA+1), ([MODE], 0), ([FACTOR], 0), _NPRINT, _INFO, (NFEV_, 0), (NJEV_, 0), (WA_, oWA+6*N_[oN]+1), ([LR], 0), (WA_, oWA+N_[oN]+1), (WA_, oWA+2*N_[oN]+1), (WA_, oWA+3*N_[oN]+1), (WA_, oWA+4*N_[oN]+1), (WA_, oWA+5*N_[oN]+1))
        if INFO_[oINFO] == 5:
            INFO_[oINFO] = 4
    if INFO_[oINFO] == 0:
        xermsg((['SLATEC'], 0), (['DNSQE'], 0), (['INVALID INPUT PARAMETER.'], 0), ([2], 0), ([1], 0))
    return
