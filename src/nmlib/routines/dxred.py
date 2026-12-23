from .._rt import _common, _idiv, _imod, _pow, _sign

C_DXBLK2 = _common('DXBLK2', 7)

def dxred(_X, _IX, _IERROR):
    """To provide double-precision floating-point arithmetic with an extended exponent range."""
    X_, oX = _X
    IX_, oIX = _IX
    IERROR_, oIERROR = _IERROR
    XA = 0.0
    IXA = IXA1 = IXA2 = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERROR_[oIERROR] = 0
            if X_[oX] == 0.0:
                IX_[oIX] = 0
                return
            XA = abs(X_[oX])
            if IX_[oIX] != 0:
                IXA = abs(IX_[oIX])
                IXA1 = _idiv(IXA, C_DXBLK2[5])
                IXA2 = _imod(IXA, C_DXBLK2[5])
                if not IX_[oIX] > 0:
                    while True:
                        if not XA > 1.0:
                            XA = XA*C_DXBLK2[2]
                            IXA1 = IXA1 + 1
                            continue
                        break
                    XA = XA/_pow(C_DXBLK2[0], IXA2)
                    if IXA1 == 0:
                        _p1 = 70
                        continue
                    for I in range(1, IXA1 + 1):
                        if XA < 1.0:
                            return
                        XA = XA/C_DXBLK2[2]
                    _p1 = 70
                    continue
                while True:
                    if not XA < 1.0:
                        XA = XA/C_DXBLK2[2]
                        IXA1 = IXA1 + 1
                        continue
                    break
                XA = XA*_pow(C_DXBLK2[0], IXA2)
                if IXA1 == 0:
                    _p1 = 70
                    continue
                for I in range(1, IXA1 + 1):
                    if XA > 1.0:
                        return
                    XA = XA*C_DXBLK2[2]
            _p1 = 70
        if _p1 == 70:
            if XA > C_DXBLK2[2]:
                return
            if XA > 1.0:
                X_[oX] = _sign(XA, X_[oX])
                IX_[oIX] = 0
                return
            if C_DXBLK2[2]*XA < 1.0:
                return
            X_[oX] = _sign(XA, X_[oX])
            IX_[oIX] = 0
            return
        break
