from .dchfdv import dchfdv
from .xermsg import xermsg

def dpchfd(_N, _X, _F, _D, _INCFD, _SKIP, _NE, _XE, _FE, _DE, _IERR):
    """Evaluate a piecewise cubic Hermite function and its first derivative at an array of points.  May be used by itself for Hermite interpolation, or as an evaluator for DPCHIM or DPCHIC. If only function values are required, use DPCHFE instead."""
    N = _N[0][_N[1]]
    INCFD = _INCFD[0][_INCFD[1]]
    SKIP_, oSKIP = _SKIP
    NE = _NE[0][_NE[1]]
    IERR_, oIERR = _IERR
    IERC_ = [0]
    I = IR = J = JFIRST = NJ = 0
    X_, oX_ = _X
    oX = oX_ - 1
    F_, oF_ = _F
    s1F = INCFD
    oF = oF_ - s1F - 1
    D_, oD_ = _D
    s1D = INCFD
    oD = oD_ - s1D - 1
    XE_, oXE_ = _XE
    oXE = oXE_ - 1
    FE_, oFE_ = _FE
    oFE = oFE_ - 1
    DE_, oDE_ = _DE
    oDE = oDE_ - 1
    NEXT = [0, 0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if not SKIP_[oSKIP]:
                if N < 2:
                    IERR_[oIERR] = -1
                    xermsg((['SLATEC'], 0), (['DPCHFD'], 0), (['NUMBER OF DATA POINTS LESS THAN TWO'], 0), _IERR, ([1], 0))
                    return
                if INCFD < 1:
                    IERR_[oIERR] = -2
                    xermsg((['SLATEC'], 0), (['DPCHFD'], 0), (['INCREMENT LESS THAN ONE'], 0), _IERR, ([1], 0))
                    return
                _r2 = range(2, N + 1)
                for I in _r2:
                    if X_[oX+I] <= X_[oX+I-1]:
                        IERR_[oIERR] = -3
                        xermsg((['SLATEC'], 0), (['DPCHFD'], 0), (['X-ARRAY NOT STRICTLY INCREASING'], 0), _IERR, ([1], 0))
                        return
                else: I = _r2.start + len(_r2)*_r2.step
            if NE < 1:
                IERR_[oIERR] = -4
                xermsg((['SLATEC'], 0), (['DPCHFD'], 0), (['NUMBER OF EVALUATION POINTS LESS THAN ONE'], 0), _IERR, ([1], 0))
                return
            IERR_[oIERR] = 0
            SKIP_[oSKIP] = True
            JFIRST = 1
            IR = 2
            while True:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        if JFIRST > NE:
                            return
                        _r4 = range(JFIRST, NE + 1)
                        for J in _r4:
                            if XE_[oXE+J] >= X_[oX+IR]:
                                _p3 = 30
                                _j = 30
                                break
                        else: J = _r4.start + len(_r4)*_r4.step
                        if _j:
                            _j = 0; continue
                        J = NE + 1
                        _p3 = 40
                        continue
                    if _p3 == 30:
                        if IR == N:
                            J = NE + 1
                        _p3 = 40
                    if _p3 == 40:
                        NJ = J - JFIRST
                        if NJ != 0:
                            _p5 = 0
                            while True:
                                if _p5 == 0:
                                    dchfdv((X_, oX+IR-1), (X_, oX+IR), (F_, oF+(IR - 1)*s1F+1), (F_, oF+IR*s1F+1), (D_, oD+(IR - 1)*s1D+1), (D_, oD+IR*s1D+1), ([NJ], 0), (XE_, oXE+JFIRST), (FE_, oFE+JFIRST), (DE_, oDE+JFIRST), (NEXT, 0), (IERC_, 0))
                                    if IERC_[0] < 0:
                                        _p1 = 5005
                                        _j = 5005
                                        break
                                    if NEXT[1] != 0:
                                        if not IR < N:
                                            IERR_[oIERR] = IERR_[oIERR] + NEXT[1]
                                            _p5 = 42
                                            continue
                                        _p1 = 5005
                                        _j = 5005
                                        break
                                    _p5 = 42
                                if _p5 == 42:
                                    if NEXT[0] != 0:
                                        _p6 = 0
                                        while True:
                                            if _p6 == 0:
                                                if not IR > 2:
                                                    IERR_[oIERR] = IERR_[oIERR] + NEXT[0]
                                                    _p5 = 49
                                                    _j = 49
                                                    break
                                                _r7 = range(JFIRST, J)
                                                for I in _r7:
                                                    if XE_[oXE+I] < X_[oX+IR-1]:
                                                        _p6 = 45
                                                        _j = 45
                                                        break
                                                else: I = _r7.start + len(_r7)*_r7.step
                                                if _j:
                                                    _j = 0; continue
                                                _p1 = 5005
                                                _j = 5005
                                                break
                                            if _p6 == 45:
                                                J = I
                                                _r8 = range(1, IR)
                                                for I in _r8:
                                                    if XE_[oXE+J] < X_[oX+I]:
                                                        _p6 = 47
                                                        _j = 47
                                                        break
                                                else: I = _r8.start + len(_r8)*_r8.step
                                                if _j:
                                                    _j = 0; continue
                                                _p6 = 47
                                            if _p6 == 47:
                                                IR = max(1, I - 1)
                                            break
                                        if _j in (49,):
                                            _j = 0; continue
                                        if _j: break
                                    _p5 = 49
                                if _p5 == 49:
                                    JFIRST = J
                                break
                            if _j: break
                        IR = IR + 1
                        if IR <= N:
                            _j = 10
                            break
                    break
                if _j in (10,):
                    _j = 0; continue
                if _j: break
                break
            if _j:
                _j = 0; continue
            return
        if _p1 == 5005:
            IERR_[oIERR] = -5
            xermsg((['SLATEC'], 0), (['DPCHFD'], 0), (['ERROR RETURN FROM DCHFDV -- FATAL'], 0), _IERR, ([2], 0))
            return
        break
