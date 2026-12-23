from .scopy import scopy
from .sdot import sdot
from .snrm2 import snrm2
from .sscal import sscal
from .wnnls import wnnls

FAC = 0.1
ONE = 1.0
ZERO = 0.0

def lpdp(_A, _MDA, _M, _N1, _N2, _PRGOPT, _X, _WNORM, _MODE, _WS, _IS):
    """Subsidiary to LSEI"""
    MDA = _MDA[0][_MDA[1]]
    M = _M[0][_M[1]]
    N1 = _N1[0][_N1[1]]
    N2 = _N2[0][_N2[1]]
    WNORM_, oWNORM = _WNORM
    MODE_, oMODE = _MODE
    RNORM_ = [0.0]
    MODEW_ = [0]
    SC = YNORM = 0.0
    N = NP1 = I = J = IW = IX = L = 0
    A_, oA_ = _A
    s1A = MDA
    oA = oA_ - s1A - 1
    PRGOPT_, oPRGOPT_ = _PRGOPT
    oPRGOPT = oPRGOPT_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    WS_, oWS_ = _WS
    oWS = oWS_ - 1
    IS_, oIS_ = _IS
    oIS = oIS_ - 1
    N = N1 + N2
    MODE_[oMODE] = 1
    if M <= 0:
        if not N > 0:
            WNORM_[oWNORM] = ZERO
            return
        X_[oX+1] = ZERO
        scopy(([N], 0), _X, ([0], 0), _X, ([1], 0))
        WNORM_[oWNORM] = ZERO
        return
    NP1 = N + 1
    for I in range(1, M + 1):
        SC = snrm2(([N], 0), (A_, oA+I+s1A), _MDA)
        if SC != ZERO:
            SC = ONE/SC
            sscal(([NP1], 0), ([SC], 0), (A_, oA+I+s1A), _MDA)
    YNORM = snrm2(_M, (A_, oA+NP1*s1A+1), ([1], 0))
    if YNORM != ZERO:
        SC = ONE/YNORM
        sscal(_M, ([SC], 0), (A_, oA+NP1*s1A+1), ([1], 0))
    J = N1 + 1
    while True:
        if J <= N:
            SC = snrm2(_M, (A_, oA+J*s1A+1), ([1], 0))
            if SC != ZERO:
                SC = ONE/SC
            sscal(_M, ([SC], 0), (A_, oA+J*s1A+1), ([1], 0))
            X_[oX+J] = SC
            J = J + 1
            continue
        break
    if N1 > 0:
        IW = 0
        for I in range(1, M + 1):
            scopy(_N2, (A_, oA+I+(N1 + 1)*s1A), _MDA, (WS_, oWS+IW+1), ([1], 0))
            IW = IW + N2
            scopy(_N1, (A_, oA+I+s1A), _MDA, (WS_, oWS+IW+1), ([1], 0))
            IW = IW + N1
            WS_[oWS+IW+1] = A_[oA+I+NP1*s1A]
            IW = IW + 1
        WS_[oWS+IW+1] = ZERO
        scopy(([N], 0), (WS_, oWS+IW+1), ([0], 0), (WS_, oWS+IW+1), ([1], 0))
        IW = IW + N
        WS_[oWS+IW+1] = ONE
        IW = IW + 1
        IX = IW + 1
        IW = IW + M
        IS_[oIS+1] = 0
        IS_[oIS+2] = 0
        wnnls(_WS, ([NP1], 0), _N2, ([NP1 - N2], 0), _M, ([0], 0), _PRGOPT, (WS_, oWS+IX), (RNORM_, 0), (MODEW_, 0), _IS, (WS_, oWS+IW+1))
        SC = ONE - sdot(_M, (A_, oA+NP1*s1A+1), ([1], 0), (WS_, oWS+IX), ([1], 0))
        if not (ONE + FAC*abs(SC) != ONE and RNORM_[0] > ZERO):
            MODE_[oMODE] = 2
            return
        SC = ONE/SC
        _r1 = range(1, N1 + 1)
        for J in _r1:
            X_[oX+J] = SC*sdot(_M, (A_, oA+J*s1A+1), ([1], 0), (WS_, oWS+IX), ([1], 0))
        else: J = _r1.start + len(_r1)*_r1.step
        for I in range(1, M + 1):
            A_[oA+I+NP1*s1A] = A_[oA+I+NP1*s1A] - sdot(_N1, (A_, oA+I+s1A), _MDA, _X, ([1], 0))
    if not N2 > 0:
        sscal(([N], 0), ([YNORM], 0), _X, ([1], 0))
        WNORM_[oWNORM] = snrm2(_N1, _X, ([1], 0))
        return
    IW = 0
    for I in range(1, M + 1):
        scopy(_N2, (A_, oA+I+(N1 + 1)*s1A), _MDA, (WS_, oWS+IW+1), ([1], 0))
        IW = IW + N2
        WS_[oWS+IW+1] = A_[oA+I+NP1*s1A]
        IW = IW + 1
    WS_[oWS+IW+1] = ZERO
    scopy(_N2, (WS_, oWS+IW+1), ([0], 0), (WS_, oWS+IW+1), ([1], 0))
    IW = IW + N2
    WS_[oWS+IW+1] = ONE
    IW = IW + 1
    IX = IW + 1
    IW = IW + M
    IS_[oIS+1] = 0
    IS_[oIS+2] = 0
    wnnls(_WS, ([N2 + 1], 0), ([0], 0), ([N2 + 1], 0), _M, ([0], 0), _PRGOPT, (WS_, oWS+IX), (RNORM_, 0), (MODEW_, 0), _IS, (WS_, oWS+IW+1))
    SC = ONE - sdot(_M, (A_, oA+NP1*s1A+1), ([1], 0), (WS_, oWS+IX), ([1], 0))
    if not (ONE + FAC*abs(SC) != ONE and RNORM_[0] > ZERO):
        MODE_[oMODE] = 2
        return
    SC = ONE/SC
    _r2 = range(1, N2 + 1)
    for J in _r2:
        L = N1 + J
        X_[oX+L] = SC*sdot(_M, (A_, oA+L*s1A+1), ([1], 0), (WS_, oWS+IX), ([1], 0))*X_[oX+L]
    else: J = _r2.start + len(_r2)*_r2.step
    sscal(([N], 0), ([YNORM], 0), _X, ([1], 0))
    WNORM_[oWNORM] = snrm2(_N1, _X, ([1], 0))
    return
