from .dchfie import dchfie
from .dpchid import dpchid
from .xermsg import xermsg

ZERO = 0.0

def dpchia(_N, _X, _F, _D, _INCFD, _SKIP, _A, _B, _IERR):
    """Evaluate the definite integral of a piecewise cubic Hermite function over an arbitrary interval."""
    DPCHIA = 0.0
    N = _N[0][_N[1]]
    INCFD = _INCFD[0][_INCFD[1]]
    SKIP_, oSKIP = _SKIP
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    IERR_, oIERR = _IERR
    IERD_ = [0]
    I = IA = IB = IL = IR = 0
    VALUE = XA = XB = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    F_, oF_ = _F
    s1F = INCFD
    oF = oF_ - s1F - 1
    D_, oD_ = _D
    s1D = INCFD
    oD = oD_ - s1D - 1
    VALUE = ZERO
    if not SKIP_[oSKIP]:
        if N < 2:
            IERR_[oIERR] = -1
            xermsg((['SLATEC'], 0), (['DPCHIA'], 0), (['NUMBER OF DATA POINTS LESS THAN TWO'], 0), _IERR, ([1], 0))
            DPCHIA = VALUE
            return DPCHIA
        if INCFD < 1:
            IERR_[oIERR] = -2
            xermsg((['SLATEC'], 0), (['DPCHIA'], 0), (['INCREMENT LESS THAN ONE'], 0), _IERR, ([1], 0))
            DPCHIA = VALUE
            return DPCHIA
        for I in range(2, N + 1):
            if X_[oX+I] <= X_[oX+I-1]:
                IERR_[oIERR] = -3
                xermsg((['SLATEC'], 0), (['DPCHIA'], 0), (['X-ARRAY NOT STRICTLY INCREASING'], 0), _IERR, ([1], 0))
                DPCHIA = VALUE
                return DPCHIA
    SKIP_[oSKIP] = True
    IERR_[oIERR] = 0
    if A < X_[oX+1] or A > X_[oX+N]:
        IERR_[oIERR] = IERR_[oIERR] + 1
    if B < X_[oX+1] or B > X_[oX+N]:
        IERR_[oIERR] = IERR_[oIERR] + 2
    if A != B:
        XA = min(A, B)
        XB = max(A, B)
        if XB <= X_[oX+2]:
            VALUE = dchfie((X_, oX+1), (X_, oX+2), (F_, oF+s1F+1), (F_, oF+2*s1F+1), (D_, oD+s1D+1), (D_, oD+2*s1D+1), _A, _B)
        elif XA >= X_[oX+N-1]:
            VALUE = dchfie((X_, oX+N-1), (X_, oX+N), (F_, oF+(N - 1)*s1F+1), (F_, oF+N*s1F+1), (D_, oD+(N - 1)*s1D+1), (D_, oD+N*s1D+1), _A, _B)
        else:
            IA = 1
            for I in range(1, N):
                if XA > X_[oX+I]:
                    IA = I + 1
            IB = N
            for I in range(N, IA - 1, -1):
                if XB < X_[oX+I]:
                    IB = I - 1
            if IB < IA:
                VALUE = dchfie((X_, oX+IB), (X_, oX+IA), (F_, oF+IB*s1F+1), (F_, oF+IA*s1F+1), (D_, oD+IB*s1D+1), (D_, oD+IA*s1D+1), _A, _B)
            else:
                if IB > IA:
                    VALUE = dpchid(_N, _X, _F, _D, _INCFD, _SKIP, ([IA], 0), ([IB], 0), (IERD_, 0))
                    if IERD_[0] < 0:
                        IERR_[oIERR] = -4
                        xermsg((['SLATEC'], 0), (['DPCHIA'], 0), (['TROUBLE IN DPCHID'], 0), _IERR, ([1], 0))
                        DPCHIA = VALUE
                        return DPCHIA
                if XA < X_[oX+IA]:
                    IL = max(1, IA - 1)
                    IR = IL + 1
                    VALUE = VALUE + dchfie((X_, oX+IL), (X_, oX+IR), (F_, oF+IL*s1F+1), (F_, oF+IR*s1F+1), (D_, oD+IL*s1D+1), (D_, oD+IR*s1D+1), ([XA], 0), (X_, oX+IA))
                if XB > X_[oX+IB]:
                    IR = min(IB + 1, N)
                    IL = IR - 1
                    VALUE = VALUE + dchfie((X_, oX+IL), (X_, oX+IR), (F_, oF+IL*s1F+1), (F_, oF+IR*s1F+1), (D_, oD+IL*s1D+1), (D_, oD+IR*s1D+1), (X_, oX+IB), ([XB], 0))
                if A > B:
                    VALUE = -VALUE
    DPCHIA = VALUE
    return DPCHIA
