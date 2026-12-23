from .._rt import sqrt

def figi2(_NM, _N, _T, _D, _E, _Z, _IERR):
    """Transforms certain real non-symmetric tridiagonal matrix to symmetric tridiagonal matrix."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    IERR_, oIERR = _IERR
    I = J = 0
    H = 0.0
    T_, oT_ = _T
    s1T = NM
    oT = oT_ - s1T - 1
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 0
            _r2 = range(1, N + 1)
            for I in _r2:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        for J in range(1, N + 1):
                            Z_[oZ+I+J*s1Z] = 0.0
                        if I != 1:
                            _p4 = 0
                            while True:
                                if _p4 == 0:
                                    H = T_[oT+I+s1T]*T_[oT+I+3*s1T-1]
                                    _t5 = H
                                    if _t5 < 0:
                                        _p1 = 900
                                        _j = 900
                                        break
                                    if _t5 == 0:
                                        _p4 = 60
                                        continue
                                    _p3 = 80
                                    _j = 80
                                    break
                                if _p4 == 60:
                                    if T_[oT+I+s1T] != 0.0 or T_[oT+I+3*s1T-1] != 0.0:
                                        IERR_[oIERR] = 2*N + I
                                        return
                                    E_[oE+I] = 0.0
                                break
                            if _j in (80,):
                                _j = 0; continue
                            if _j: break
                        Z_[oZ+I+I*s1Z] = 1.0
                        _p3 = 90
                        continue
                    if _p3 == 80:
                        E_[oE+I] = sqrt(H)
                        Z_[oZ+I+I*s1Z] = Z_[oZ+I+(I - 1)*s1Z-1]*E_[oE+I]/T_[oT+I+3*s1T-1]
                        _p3 = 90
                    if _p3 == 90:
                        D_[oD+I] = T_[oT+I+2*s1T]
                    break
                if _j: break
            else: I = _r2.start + len(_r2)*_r2.step
            if _j:
                _j = 0; continue
            return
        if _p1 == 900:
            IERR_[oIERR] = N + I
            return
        break
