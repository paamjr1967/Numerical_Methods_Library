from .._rt import _common, _idiv, _io
from .mpchk import mpchk
from .mperr import mperr
from .mpmlp import mpmlp
from .mpnzr import mpnzr

C_MPCOM = _common('MPCOM', 35)

def mpmul(_X, _Y, _Z):
    """Subsidiary to DQDOTA and DQDOTI"""
    RE_ = [0]
    RS = XI = C = RI = I2 = I2P = I = J = J1 = 0
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            mpchk(([1], 0), ([4], 0))
            I2 = C_MPCOM[1] + 4
            I2P = I2 + 1
            RS = X_[oX+1]*Y_[oY+1]
            if RS == 0:
                Z_[oZ+1] = 0
                return
            RE_[0] = X_[oX+2] + Y_[oY+2]
            for I in range(1, I2 + 1):
                C_MPCOM[I+4] = 0
            C = 8
            for I in range(1, C_MPCOM[1] + 1):
                XI = X_[oX+I+2]
                if XI != 0:
                    mpmlp((C_MPCOM, I+5), (Y_, oY+3), ([XI], 0), ([min(C_MPCOM[1], I2 - I)], 0))
                    C = C - 1
                    if C > 0:
                        continue
                    if XI < 0 or XI >= C_MPCOM[0]:
                        _p1 = 90
                        _j = 90
                        break
                    for J in range(1, I2 + 1):
                        J1 = I2P - J
                        RI = C_MPCOM[J1+4] + C
                        if RI < 0:
                            _p1 = 70
                            _j = 70
                            break
                        C = _idiv(RI, C_MPCOM[0])
                        C_MPCOM[J1+4] = RI - C_MPCOM[0]*C
                    if _j: break
                    if C != 0:
                        _p1 = 90
                        _j = 90
                        break
                    C = 8
            if _j:
                _j = 0; continue
            if C == 8:
                mpnzr(([RS], 0), (RE_, 0), _Z, ([0], 0))
                return
            if XI < 0 or XI >= C_MPCOM[0]:
                _p1 = 90
                continue
            C = 0
            for J in range(1, I2 + 1):
                J1 = I2P - J
                RI = C_MPCOM[J1+4] + C
                if RI < 0:
                    _p1 = 70
                    _j = 70
                    break
                C = _idiv(RI, C_MPCOM[0])
                C_MPCOM[J1+4] = RI - C_MPCOM[0]*C
            if _j:
                _j = 0; continue
            if C != 0:
                _p1 = 90
                continue
            mpnzr(([RS], 0), (RE_, 0), _Z, ([0], 0))
            return
        if _p1 == 70:
            _io.write(C_MPCOM[3], "' *** INTEGER OVERFLOW IN MPMUL, B TOO LARGE ***'", [])
            mperr()
            Z_[oZ+1] = 0
            return
        if _p1 == 90:
            _io.write(C_MPCOM[3], "' *** ILLEGAL BASE B DIGIT IN CALL TO MPMUL,',                    ' POSSIBLE OVERWRITING PROBLEM ***'", [])
            mperr()
            Z_[oZ+1] = 0
            return
        break
