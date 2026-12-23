from .dbnfac import dbnfac
from .dbnslv import dbnslv
from .dbspvn import dbspvn
from .xermsg import xermsg

def dbintk(_X, _Y, _T, _N, _K, _BCOEF, _Q, _WORK):
    """Compute the B-representation of a spline which interpolates given data."""
    N = _N[0][_N[1]]
    K = _K[0][_K[1]]
    IFLAG_ = [0]
    IWORK_ = [0]
    I = ILP1MX = J = JJ = KM1 = KPKM2 = LEFT = LENQ = NP1 = 0
    XI = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    T_, oT_ = _T
    oT = oT_ - 1
    BCOEF_, oBCOEF_ = _BCOEF
    oBCOEF = oBCOEF_ - 1
    Q_, oQ_ = _Q
    oQ = oQ_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            if K < 1:
                xermsg((['SLATEC'], 0), (['DBINTK'], 0), (['K DOES NOT SATISFY K.GE.1'], 0), ([2], 0), ([1], 0))
                return
            if N < K:
                xermsg((['SLATEC'], 0), (['DBINTK'], 0), (['N DOES NOT SATISFY N.GE.K'], 0), ([2], 0), ([1], 0))
                return
            JJ = N - 1
            if JJ != 0:
                for I in range(1, JJ + 1):
                    if X_[oX+I] >= X_[oX+I+1]:
                        xermsg((['SLATEC'], 0), (['DBINTK'], 0), (['X(I) DOES NOT SATISFY X(I).LT.X(I+1) FOR SOME I'], 0), ([2], 0), ([1], 0))
                        return
            NP1 = N + 1
            KM1 = K - 1
            KPKM2 = 2*KM1
            LEFT = K
            LENQ = N*(K + KM1)
            for I in range(1, LENQ + 1):
                Q_[oQ+I] = 0.0
            for I in range(1, N + 1):
                XI = X_[oX+I]
                ILP1MX = min(I + K, NP1)
                LEFT = max(LEFT, I)
                if XI < T_[oT+LEFT]:
                    xermsg((['SLATEC'], 0), (['DBINTK'], 0), (['SOME ABSCISSA WAS NOT IN THE SUPPORT OF THE CORRESPONDING ' + 'BASIS FUNCTION AND THE SYSTEM IS SINGULAR.'], 0), ([2], 0), ([1], 0))
                    return
                while True:
                    if not XI < T_[oT+LEFT+1]:
                        LEFT = LEFT + 1
                        if LEFT < ILP1MX:
                            continue
                        LEFT = LEFT - 1
                        if XI > T_[oT+LEFT+1]:
                            xermsg((['SLATEC'], 0), (['DBINTK'], 0), (['SOME ABSCISSA WAS NOT IN THE SUPPORT OF THE CORRESPONDING ' + 'BASIS FUNCTION AND THE SYSTEM IS SINGULAR.'], 0), ([2], 0), ([1], 0))
                            return
                    break
                dbspvn(_T, _K, _K, ([1], 0), ([XI], 0), ([LEFT], 0), _BCOEF, _WORK, (IWORK_, 0))
                JJ = I - LEFT + 1 + (LEFT - K)*(K + KM1)
                for J in range(1, K + 1):
                    JJ = JJ + KPKM2
                    Q_[oQ+JJ] = BCOEF_[oBCOEF+J]
            dbnfac(_Q, ([K + KM1], 0), _N, ([KM1], 0), ([KM1], 0), (IFLAG_, 0))
            _t2 = IFLAG_[0]
            if _t2 == 1:
                _p1 = 60
                continue
            if _t2 == 2:
                _p1 = 90
                continue
            _p1 = 60
        if _p1 == 60:
            for I in range(1, N + 1):
                BCOEF_[oBCOEF+I] = Y_[oY+I]
            dbnslv(_Q, ([K + KM1], 0), _N, ([KM1], 0), ([KM1], 0), _BCOEF)
            return
        if _p1 == 90:
            xermsg((['SLATEC'], 0), (['DBINTK'], 0), (['THE SYSTEM OF SOLVER DETECTS A SINGULAR SYSTEM ALTHOUGH ' + 'THE THEORETICAL CONDITIONS FOR A SOLUTION WERE SATISFIED.'], 0), ([8], 0), ([1], 0))
            return
        break
