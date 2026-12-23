from .._rt import _common
from .xermsg import xermsg

C_DXBLK2 = _common('DXBLK2', 7)

def dxadj(_X, _IX, _IERROR):
    """To provide double-precision floating-point arithmetic with an extended exponent range."""
    X_, oX = _X
    IX_, oIX = _IX
    IERROR_, oIERROR = _IERROR
    _p1 = 0
    while True:
        if _p1 == 0:
            IERROR_[oIERROR] = 0
            if X_[oX] != 0.0:
                if not abs(X_[oX]) >= 1.0:
                    if C_DXBLK2[1]*abs(X_[oX]) >= 1.0:
                        _p1 = 60
                        continue
                    X_[oX] = X_[oX]*C_DXBLK2[2]
                    if IX_[oIX] < 0:
                        if IX_[oIX] < -C_DXBLK2[6] + C_DXBLK2[5]:
                            xermsg((['SLATEC'], 0), (['DXADJ'], 0), (['overflow in auxiliary index'], 0), ([207], 0), ([1], 0))
                            IERROR_[oIERROR] = 207
                            return
                        IX_[oIX] = IX_[oIX] - C_DXBLK2[5]
                        return
                    IX_[oIX] = IX_[oIX] - C_DXBLK2[5]
                    return
                if abs(X_[oX]) < C_DXBLK2[1]:
                    _p1 = 60
                    continue
                X_[oX] = X_[oX]/C_DXBLK2[2]
                if IX_[oIX] > 0:
                    if IX_[oIX] > C_DXBLK2[6] - C_DXBLK2[5]:
                        xermsg((['SLATEC'], 0), (['DXADJ'], 0), (['overflow in auxiliary index'], 0), ([207], 0), ([1], 0))
                        IERROR_[oIERROR] = 207
                        return
                    IX_[oIX] = IX_[oIX] + C_DXBLK2[5]
                    return
                IX_[oIX] = IX_[oIX] + C_DXBLK2[5]
                return
            IX_[oIX] = 0
            _p1 = 60
        if _p1 == 60:
            if abs(IX_[oIX]) > C_DXBLK2[6]:
                xermsg((['SLATEC'], 0), (['DXADJ'], 0), (['overflow in auxiliary index'], 0), ([207], 0), ([1], 0))
                IERROR_[oIERROR] = 207
                return
            return
        break
