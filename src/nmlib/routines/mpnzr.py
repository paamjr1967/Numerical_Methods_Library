from .._rt import _common, _idiv, _imod, _io
from .mperr import mperr
from .mpovfl import mpovfl
from .mpunfl import mpunfl

C_MPCOM = _common('MPCOM', 35)

def mpnzr(_RS, _RE, _Z, _TRUNC):
    """Subsidiary to DQDOTA and DQDOTI"""
    RS = _RS[0][_RS[1]]
    RE_, oRE = _RE
    TRUNC = _TRUNC[0][_TRUNC[1]]
    B2 = I2 = I = IS = I2M = J = K = I2P = IT = 0
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            I2 = C_MPCOM[1] + 4
            if RS == 0:
                Z_[oZ+1] = 0
                return
            if not abs(RS) <= 1:
                _io.write(C_MPCOM[3], "' *** SIGN NOT 0, +1 OR -1 IN CALL TO MPNZR,',                    ' POSSIBLE OVERWRITING PROBLEM ***'", [])
                mperr()
                Z_[oZ+1] = 0
                return
            _r2 = range(1, I2 + 1)
            for I in _r2:
                IS = I - 1
                if C_MPCOM[I+4] > 0:
                    _p1 = 60
                    _j = 60
                    break
            else: I = _r2.start + len(_r2)*_r2.step
            if _j:
                _j = 0; continue
            Z_[oZ+1] = 0
            return
        if _p1 == 60:
            if IS != 0:
                RE_[oRE] = RE_[oRE] - IS
                I2M = I2 - IS
                for J in range(1, I2M + 1):
                    K = J + IS
                    C_MPCOM[J+4] = C_MPCOM[K+4]
                I2P = I2M + 1
                for J in range(I2P, I2 + 1):
                    C_MPCOM[J+4] = 0
            if TRUNC == 0:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        B2 = _idiv(C_MPCOM[0], 2)
                        if 2*B2 != C_MPCOM[0]:
                            _p3 = 130
                            continue
                        _t4 = C_MPCOM[C_MPCOM[1]+5] - B2
                        if _t4 < 0:
                            _p1 = 150
                            _j = 150
                            break
                        if _t4 == 0:
                            _p3 = 100
                            continue
                        _p3 = 110
                        continue
                    if _p3 == 100:
                        if _imod(C_MPCOM[C_MPCOM[1]+4], 2) != 0:
                            if C_MPCOM[C_MPCOM[1]+6] + C_MPCOM[C_MPCOM[1]+7] + C_MPCOM[C_MPCOM[1]+8] == 0:
                                _p1 = 150
                                _j = 150
                                break
                        _p3 = 110
                    if _p3 == 110:
                        for J in range(1, C_MPCOM[1] + 1):
                            I = C_MPCOM[1] + 1 - J
                            C_MPCOM[I+4] = C_MPCOM[I+4] + 1
                            if C_MPCOM[I+4] < C_MPCOM[0]:
                                _p1 = 150
                                _j = 150
                                break
                            C_MPCOM[I+4] = 0
                        if _j: break
                        RE_[oRE] = RE_[oRE] + 1
                        C_MPCOM[5] = 1
                        _p1 = 150
                        _j = 150
                        break
                    if _p3 == 130:
                        _r5 = range(1, 5)
                        for I in _r5:
                            IT = C_MPCOM[1] + I
                            _t6 = C_MPCOM[IT+4] - B2
                            if _t6 < 0:
                                _p1 = 150
                                _j = 150
                                break
                            if _t6 == 0:
                                continue
                            _p3 = 110
                            _j = 110
                            break
                        else: I = _r5.start + len(_r5)*_r5.step
                        if _j in (110,):
                            _j = 0; continue
                        if _j: break
                    break
                if _j:
                    _j = 0; continue
            _p1 = 150
        if _p1 == 150:
            if RE_[oRE] <= C_MPCOM[2]:
                if RE_[oRE] < -C_MPCOM[2]:
                    mpunfl(_Z)
                    return
                Z_[oZ+1] = RS
                Z_[oZ+2] = RE_[oRE]
                _r7 = range(1, C_MPCOM[1] + 1)
                for I in _r7:
                    Z_[oZ+I+2] = C_MPCOM[I+4]
                else: I = _r7.start + len(_r7)*_r7.step
                return
            _io.write(C_MPCOM[3], "' *** OVERFLOW OCCURRED IN MPNZR ***'", [])
            mpovfl(_Z)
            return
        break
