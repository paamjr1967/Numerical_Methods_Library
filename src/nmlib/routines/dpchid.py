from .xermsg import xermsg

HALF = 0.5
SIX = 6.0
ZERO = 0.0

def dpchid(_N, _X, _F, _D, _INCFD, _SKIP, _IA, _IB, _IERR):
    """Evaluate the definite integral of a piecewise cubic Hermite function over an interval whose endpoints are data points."""
    DPCHID = 0.0
    N = _N[0][_N[1]]
    INCFD = _INCFD[0][_INCFD[1]]
    SKIP_, oSKIP = _SKIP
    IA = _IA[0][_IA[1]]
    IB = _IB[0][_IB[1]]
    IERR_, oIERR = _IERR
    I = IUP = LOW = 0
    H = SUM = VALUE = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    F_, oF_ = _F
    s1F = INCFD
    oF = oF_ - s1F - 1
    D_, oD_ = _D
    s1D = INCFD
    oD = oD_ - s1D - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            VALUE = ZERO
            if not SKIP_[oSKIP]:
                if N < 2:
                    IERR_[oIERR] = -1
                    xermsg((['SLATEC'], 0), (['DPCHID'], 0), (['NUMBER OF DATA POINTS LESS THAN TWO'], 0), _IERR, ([1], 0))
                    DPCHID = VALUE
                    return DPCHID
                if INCFD < 1:
                    IERR_[oIERR] = -2
                    xermsg((['SLATEC'], 0), (['DPCHID'], 0), (['INCREMENT LESS THAN ONE'], 0), _IERR, ([1], 0))
                    DPCHID = VALUE
                    return DPCHID
                for I in range(2, N + 1):
                    if X_[oX+I] <= X_[oX+I-1]:
                        IERR_[oIERR] = -3
                        xermsg((['SLATEC'], 0), (['DPCHID'], 0), (['X-ARRAY NOT STRICTLY INCREASING'], 0), _IERR, ([1], 0))
                        DPCHID = VALUE
                        return DPCHID
            SKIP_[oSKIP] = True
            if not (IA < 1 or IA > N):
                if IB < 1 or IB > N:
                    _p1 = 5004
                    continue
                IERR_[oIERR] = 0
                if IA != IB:
                    LOW = min(IA, IB)
                    IUP = max(IA, IB) - 1
                    SUM = ZERO
                    for I in range(LOW, IUP + 1):
                        H = X_[oX+I+1] - X_[oX+I]
                        SUM = SUM + H*(F_[oF+I*s1F+1] + F_[oF+(I + 1)*s1F+1] + (D_[oD+I*s1D+1] - D_[oD+(I + 1)*s1D+1])*(H/SIX))
                    VALUE = HALF*SUM
                    if IA > IB:
                        VALUE = -VALUE
                DPCHID = VALUE
                return DPCHID
            _p1 = 5004
        if _p1 == 5004:
            IERR_[oIERR] = -4
            xermsg((['SLATEC'], 0), (['DPCHID'], 0), (['IA OR IB OUT OF RANGE'], 0), _IERR, ([1], 0))
            DPCHID = VALUE
            return DPCHID
        break
    return DPCHID
