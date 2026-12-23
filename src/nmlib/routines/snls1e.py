from .snls1 import snls1
from .xermsg import xermsg

FACTOR = 100.0
ZERO = 0.0

def snls1e(_FCN, _IOPT, _M, _N, _X, _FVEC, _TOL, _NPRINT, _INFO, _IW, _WA, _LWA):
    """An easy-to-use code which minimizes the sum of the squares of M nonlinear functions in N variables by a modification of the Levenberg-Marquardt algorithm."""
    IOPT = _IOPT[0][_IOPT[1]]
    M_, oM = _M
    N_, oN = _N
    TOL = _TOL[0][_TOL[1]]
    NPRINT = _NPRINT[0][_NPRINT[1]]
    INFO_, oINFO = _INFO
    LWA = _LWA[0][_LWA[1]]
    NFEV_ = [0]
    NJEV_ = [0]
    INDEX = MAXFEV = MODE = 0
    FTOL = GTOL = XTOL = EPSFCN = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    FVEC_, oFVEC_ = _FVEC
    oFVEC = oFVEC_ - 1
    IW_, oIW_ = _IW
    oIW = oIW_ - 1
    WA_, oWA_ = _WA
    oWA = oWA_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            INFO_[oINFO] = 0
            if not (IOPT < 1 or IOPT > 3 or N_[oN] <= 0 or M_[oM] < N_[oN] or TOL < ZERO or LWA < N_[oN]*(N_[oN] + 5) + M_[oM]):
                if IOPT < 3 and LWA < N_[oN]*(M_[oM] + 5) + M_[oM]:
                    _p1 = 10
                    continue
                MAXFEV = 100*(N_[oN] + 1)
                if IOPT == 1:
                    MAXFEV = 2*MAXFEV
                FTOL = TOL
                XTOL = TOL
                GTOL = ZERO
                EPSFCN = ZERO
                MODE = 1
                INDEX = 5*N_[oN] + M_[oM]
                snls1(_FCN, _IOPT, _M, _N, _X, _FVEC, (WA_, oWA+INDEX+1), _M, ([FTOL], 0), ([XTOL], 0), ([GTOL], 0), ([MAXFEV], 0), ([EPSFCN], 0), (WA_, oWA+1), ([MODE], 0), ([FACTOR], 0), _NPRINT, _INFO, (NFEV_, 0), (NJEV_, 0), _IW, (WA_, oWA+N_[oN]+1), (WA_, oWA+2*N_[oN]+1), (WA_, oWA+3*N_[oN]+1), (WA_, oWA+4*N_[oN]+1), (WA_, oWA+5*N_[oN]+1))
                if INFO_[oINFO] == 8:
                    INFO_[oINFO] = 4
            _p1 = 10
        if _p1 == 10:
            if INFO_[oINFO] == 0:
                xermsg((['SLATEC'], 0), (['SNLS1E'], 0), (['INVALID INPUT PARAMETER.'], 0), ([2], 0), ([1], 0))
            return
        break
