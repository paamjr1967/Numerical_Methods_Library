from .._rt import _common, _idiv, _imod, _pow
from .dxadj import dxadj

C_DXBLK2 = _common('DXBLK2', 7)

def dxadd(_X, _IX, _Y, _IY, _Z, _IZ, _IERROR):
    """To provide double-precision floating-point arithmetic with an extended exponent range."""
    X = _X[0][_X[1]]
    IX = _IX[0][_IX[1]]
    Y = _Y[0][_Y[1]]
    IY = _IY[0][_IY[1]]
    Z_, oZ = _Z
    IZ_, oIZ = _IZ
    IERROR_, oIERROR = _IERROR
    S = T = 0.0
    I = IS = I1 = I2 = J = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERROR_[oIERROR] = 0
            if X == 0.0:
                Z_[oZ] = Y
                IZ_[oIZ] = IY
                dxadj(_Z, _IZ, _IERROR)
                return
            if Y == 0.0:
                Z_[oZ] = X
                IZ_[oIZ] = IX
                dxadj(_Z, _IZ, _IERROR)
                return
            if not (IX >= 0 and IY >= 0):
                if IX < 0 and IY < 0:
                    _p1 = 40
                    continue
                if abs(IX) <= 6*C_DXBLK2[4] and abs(IY) <= 6*C_DXBLK2[4]:
                    _p1 = 40
                    continue
                if IX >= 0:
                    Z_[oZ] = X
                    IZ_[oIZ] = IX
                    dxadj(_Z, _IZ, _IERROR)
                    return
                Z_[oZ] = Y
                IZ_[oIZ] = IY
                dxadj(_Z, _IZ, _IERROR)
                return
            _p1 = 40
        if _p1 == 40:
            I = IX - IY
            _t2 = I
            if _t2 < 0:
                _p1 = 80
                continue
            if _t2 == 0:
                _p1 = 50
                continue
            _p1 = 90
            continue
        if _p1 == 50:
            if abs(X) > 1.0 and abs(Y) > 1.0:
                S = X/C_DXBLK2[1]
                T = Y/C_DXBLK2[1]
                Z_[oZ] = S + T
                IZ_[oIZ] = IX + C_DXBLK2[4]
                dxadj(_Z, _IZ, _IERROR)
                return
            if abs(X) < 1.0 and abs(Y) < 1.0:
                S = X*C_DXBLK2[1]
                T = Y*C_DXBLK2[1]
                Z_[oZ] = S + T
                IZ_[oIZ] = IX - C_DXBLK2[4]
                dxadj(_Z, _IZ, _IERROR)
                return
            Z_[oZ] = X + Y
            IZ_[oIZ] = IX
            dxadj(_Z, _IZ, _IERROR)
            return
        if _p1 == 80:
            S = Y
            IS = IY
            T = X
            _p1 = 100
            continue
        if _p1 == 90:
            S = X
            IS = IX
            T = Y
            _p1 = 100
        if _p1 == 100:
            I1 = _idiv(abs(I), C_DXBLK2[4])
            I2 = _imod(abs(I), C_DXBLK2[4])
            if abs(T) >= C_DXBLK2[1]:
                _p1 = 130
                continue
            if abs(T) >= 1.0:
                _p1 = 120
                continue
            if not C_DXBLK2[1]*abs(T) >= 1.0:
                J = I1 + 1
                T = T*_pow(C_DXBLK2[0], C_DXBLK2[4] - I2)
                _p1 = 140
                continue
            _p1 = 110
        if _p1 == 110:
            J = I1
            T = T*_pow(C_DXBLK2[0], -I2)
            _p1 = 140
            continue
        if _p1 == 120:
            J = I1 - 1
            if J < 0:
                _p1 = 110
                continue
            T = T*_pow(C_DXBLK2[0], -I2)/C_DXBLK2[1]
            _p1 = 140
            continue
        if _p1 == 130:
            J = I1 - 2
            if J < 0:
                _p1 = 120
                continue
            T = T*_pow(C_DXBLK2[0], -I2)/C_DXBLK2[2]
            _p1 = 140
        if _p1 == 140:
            if J != 0:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        if not (abs(S) >= C_DXBLK2[1] or J > 3):
                            if abs(S) >= 1.0:
                                _t4 = J
                                if _t4 == 1:
                                    _p3 = 180
                                    continue
                                if _t4 == 2:
                                    _p3 = 150
                                    continue
                                if _t4 == 3:
                                    _p3 = 150
                                    continue
                            if C_DXBLK2[1]*abs(S) >= 1.0:
                                _t5 = J
                                if _t5 == 1:
                                    _p3 = 180
                                    continue
                                if _t5 == 2:
                                    _p3 = 170
                                    continue
                                if _t5 == 3:
                                    _p3 = 150
                                    continue
                            _t6 = J
                            if _t6 == 1:
                                _p3 = 180
                                continue
                            if _t6 == 2:
                                _p3 = 170
                                continue
                            if _t6 == 3:
                                _p3 = 160
                                continue
                        _p3 = 150
                    if _p3 == 150:
                        Z_[oZ] = S
                        IZ_[oIZ] = IS
                        dxadj(_Z, _IZ, _IERROR)
                        return
                    if _p3 == 160:
                        S = S*C_DXBLK2[1]
                        _p3 = 170
                    if _p3 == 170:
                        S = S*C_DXBLK2[1]
                        _p3 = 180
                    if _p3 == 180:
                        S = S*C_DXBLK2[1]
                    break
            if abs(S) > 1.0 and abs(T) > 1.0:
                S = S/C_DXBLK2[1]
                T = T/C_DXBLK2[1]
                Z_[oZ] = S + T
                IZ_[oIZ] = IS - J*C_DXBLK2[4] + C_DXBLK2[4]
                dxadj(_Z, _IZ, _IERROR)
                return
            if abs(S) < 1.0 and abs(T) < 1.0:
                S = S*C_DXBLK2[1]
                T = T*C_DXBLK2[1]
                Z_[oZ] = S + T
                IZ_[oIZ] = IS - J*C_DXBLK2[4] - C_DXBLK2[4]
                dxadj(_Z, _IZ, _IERROR)
                return
            Z_[oZ] = S + T
            IZ_[oIZ] = IS - J*C_DXBLK2[4]
            dxadj(_Z, _IZ, _IERROR)
            return
        break
