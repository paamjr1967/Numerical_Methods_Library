from .._rt import _common
from .xermsg import xermsg

C_XBLK2 = _common('XBLK2', 7)

def xadj(_X, _IX, _IERROR):
    """To provide single-precision floating-point arithmetic with an extended exponent range."""
    X_, oX = _X
    IX_, oIX = _IX
    IERROR_, oIERROR = _IERROR
    _p1 = 0
    while True:
        if _p1 == 0:
            IERROR_[oIERROR] = 0
            if X_[oX] != 0.0:
                if not abs(X_[oX]) >= 1.0:
                    if C_XBLK2[1]*abs(X_[oX]) >= 1.0:
                        _p1 = 60
                        continue
                    X_[oX] = X_[oX]*C_XBLK2[2]
                    if IX_[oIX] < 0:
                        if IX_[oIX] < -C_XBLK2[6] + C_XBLK2[5]:
                            xermsg((['SLATEC'], 0), (['XADJ'], 0), (['overflow in auxiliary index'], 0), ([107], 0), ([1], 0))
                            IERROR_[oIERROR] = 107
                            return
                        IX_[oIX] = IX_[oIX] - C_XBLK2[5]
                        return
                    IX_[oIX] = IX_[oIX] - C_XBLK2[5]
                    return
                if abs(X_[oX]) < C_XBLK2[1]:
                    _p1 = 60
                    continue
                X_[oX] = X_[oX]/C_XBLK2[2]
                if IX_[oIX] > 0:
                    if IX_[oIX] > C_XBLK2[6] - C_XBLK2[5]:
                        xermsg((['SLATEC'], 0), (['XADJ'], 0), (['overflow in auxiliary index'], 0), ([107], 0), ([1], 0))
                        IERROR_[oIERROR] = 107
                        return
                    IX_[oIX] = IX_[oIX] + C_XBLK2[5]
                    return
                IX_[oIX] = IX_[oIX] + C_XBLK2[5]
                return
            IX_[oIX] = 0
            _p1 = 60
        if _p1 == 60:
            if abs(IX_[oIX]) > C_XBLK2[6]:
                xermsg((['SLATEC'], 0), (['XADJ'], 0), (['overflow in auxiliary index'], 0), ([107], 0), ([1], 0))
                IERROR_[oIERROR] = 107
                return
            return
        break
