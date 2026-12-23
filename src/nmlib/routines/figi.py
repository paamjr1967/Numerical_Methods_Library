from .._rt import sqrt

def figi(_NM, _N, _T, _D, _E, _E2, _IERR):
    """Transforms certain real non-symmetric tridiagonal matrix to symmetric tridiagonal matrix."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    IERR_, oIERR = _IERR
    I = 0
    T_, oT_ = _T
    s1T = NM
    oT = oT_ - s1T - 1
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    E2_, oE2_ = _E2
    oE2 = oE2_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 0
            _r2 = range(1, N + 1)
            for I in _r2:
                if I != 1:
                    _p3 = 0
                    while True:
                        if _p3 == 0:
                            E2_[oE2+I] = T_[oT+I+s1T]*T_[oT+I+3*s1T-1]
                            _t4 = E2_[oE2+I]
                            if _t4 < 0:
                                _p1 = 1000
                                _j = 1000
                                break
                            if _t4 == 0:
                                _p3 = 60
                                continue
                            _p3 = 80
                            continue
                        if _p3 == 60:
                            if not (T_[oT+I+s1T] == 0.0 and T_[oT+I+3*s1T-1] == 0.0):
                                IERR_[oIERR] = -(3*N + I)
                            _p3 = 80
                        if _p3 == 80:
                            E_[oE+I] = sqrt(E2_[oE2+I])
                        break
                    if _j: break
                D_[oD+I] = T_[oT+I+2*s1T]
            else: I = _r2.start + len(_r2)*_r2.step
            if _j:
                _j = 0; continue
            return
        if _p1 == 1000:
            IERR_[oIERR] = N + I
            return
        break
