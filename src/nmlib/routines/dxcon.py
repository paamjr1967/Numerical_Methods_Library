from .._rt import _common, _idiv, _isign, _pow, log10
from .dxadj import dxadj
from .dxc210 import dxc210
from .dxred import dxred

C_DXBLK2 = _common('DXBLK2', 7)
ISPACE = 1

def dxcon(_X, _IX, _IERROR):
    """To provide double-precision floating-point arithmetic with an extended exponent range."""
    X_, oX = _X
    IX_, oIX = _IX
    IERROR_, oIERROR = _IERROR
    Z_ = [0.0]
    J_ = [0]
    A = B = 0.0
    ITEMP = ICASE = I = I1 = J1 = J2 = 0
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERROR_[oIERROR] = 0
            dxred(_X, _IX, _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            if IX_[oIX] == 0:
                return
            dxadj(_X, _IX, _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            ITEMP = 1
            ICASE = _idiv(3 + _isign(ITEMP, IX_[oIX]), 2)
            _t2 = ICASE
            if _t2 == 1:
                _p1 = 10
                continue
            if _t2 == 2:
                _p1 = 20
                continue
            _p1 = 10
        if _p1 == 10:
            if abs(X_[oX]) < 1.0:
                _p1 = 30
                continue
            X_[oX] = X_[oX]/C_DXBLK2[1]
            IX_[oIX] = IX_[oIX] + C_DXBLK2[4]
            _p1 = 30
            continue
        if _p1 == 20:
            if not abs(X_[oX]) >= 1.0:
                X_[oX] = X_[oX]*C_DXBLK2[1]
                IX_[oIX] = IX_[oIX] - C_DXBLK2[4]
            _p1 = 30
        if _p1 == 30:
            I = int(log10(abs(X_[oX]))/C_DXBLK2[3])
            A = _pow(C_DXBLK2[0], I)
            _t3 = ICASE
            if _t3 == 1:
                _p1 = 40
                continue
            if _t3 == 2:
                _p1 = 60
                continue
            _p1 = 40
        if _p1 == 40:
            if not A <= C_DXBLK2[0]*abs(X_[oX]):
                I = I - 1
                A = A/C_DXBLK2[0]
                _p1 = 40
                continue
            while True:
                if abs(X_[oX]) < A:
                    _p1 = 80
                    _j = 80
                    break
                I = I + 1
                A = A*C_DXBLK2[0]
                continue
            if _j:
                _j = 0; continue
            _p1 = 60
        if _p1 == 60:
            if not A <= abs(X_[oX]):
                I = I - 1
                A = A/C_DXBLK2[0]
                _p1 = 60
                continue
            while True:
                if not abs(X_[oX]) < C_DXBLK2[0]*A:
                    I = I + 1
                    A = A*C_DXBLK2[0]
                    continue
                break
            _p1 = 80
        if _p1 == 80:
            ITEMP = int(ISPACE/C_DXBLK2[3])
            A = _pow(C_DXBLK2[0], ITEMP)
            B = _pow(10.0, ISPACE)
            while True:
                if not A <= B:
                    ITEMP = ITEMP - 1
                    A = A/C_DXBLK2[0]
                    continue
                break
            while True:
                if not B < A*C_DXBLK2[0]:
                    ITEMP = ITEMP + 1
                    A = A*C_DXBLK2[0]
                    continue
                break
            if not ITEMP > 0:
                X_[oX] = X_[oX]*_pow(C_DXBLK2[0], -I)
                IX_[oIX] = IX_[oIX] + I
                dxc210(_IX, (Z_, 0), (J_, 0), _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
                X_[oX] = X_[oX]*Z_[0]
                IX_[oIX] = J_[0]
                _t4 = ICASE
                if _t4 == 1:
                    _p1 = 130
                    continue
                if _t4 == 2:
                    _p1 = 140
                    continue
            I1 = _idiv(I, ITEMP)
            X_[oX] = X_[oX]*_pow(C_DXBLK2[0], -(I1*ITEMP))
            IX_[oIX] = IX_[oIX] + I1*ITEMP
            dxc210(_IX, (Z_, 0), (J_, 0), _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            J1 = _idiv(J_[0], ISPACE)
            J2 = J_[0] - J1*ISPACE
            X_[oX] = X_[oX]*Z_[0]*_pow(10.0, J2)
            IX_[oIX] = J1*ISPACE
            _t5 = ICASE
            if _t5 == 1:
                _p1 = 130
                continue
            if _t5 == 2:
                _p1 = 140
                continue
            _p1 = 130
        if _p1 == 130:
            if B*abs(X_[oX]) >= 1.0:
                return
            X_[oX] = X_[oX]*B
            IX_[oIX] = IX_[oIX] - ISPACE
            _p1 = 130
            continue
        if _p1 == 140:
            if 10.0*abs(X_[oX]) < B:
                return
            X_[oX] = X_[oX]/B
            IX_[oIX] = IX_[oIX] + ISPACE
            _p1 = 140
            continue
        break
