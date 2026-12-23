from .._rt import _common, _idiv, _io
from .mpchk import mpchk
from .mperr import mperr
from .mpnzr import mpnzr
from .mpovfl import mpovfl
from .mpstr import mpstr

C_MPCOM = _common('MPCOM', 35)

def mpmul2(_X, _IY, _Z, _TRUNC):
    """Subsidiary to DQDOTA and DQDOTI"""
    IY = _IY[0][_IY[1]]
    TRUNC = _TRUNC[0][_TRUNC[1]]
    RE_ = [0]
    RS = C = C1 = C2 = RI = T1 = T3 = T4 = J = IJ = I = J1 = 0
    J2 = IX = IS = 0
    X_, oX_ = _X
    oX = oX_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            RS = X_[oX+1]
            if RS != 0:
                J = IY
                _t2 = J
                if _t2 < 0:
                    _p1 = 20
                    continue
                if _t2 == 0:
                    _p1 = 10
                    continue
                _p1 = 50
                continue
            _p1 = 10
        if _p1 == 10:
            Z_[oZ+1] = 0
            return
        if _p1 == 20:
            J = -J
            RS = -RS
            if J == C_MPCOM[0]:
                if X_[oX+2] < C_MPCOM[2]:
                    mpstr(_X, _Z)
                    Z_[oZ+1] = RS
                    Z_[oZ+2] = X_[oX+2] + 1
                    return
                mpchk(([1], 0), ([4], 0))
                _io.write(C_MPCOM[3], "' *** OVERFLOW OCCURRED IN MPMUL2 ***'", [])
                mpovfl(_Z)
                return
            _p1 = 50
        if _p1 == 50:
            RE_[0] = X_[oX+2] + 4
            C = 0
            T1 = C_MPCOM[1] + 1
            T3 = C_MPCOM[1] + 3
            T4 = C_MPCOM[1] + 4
            if J >= max(8*C_MPCOM[0], _idiv(32767, C_MPCOM[0])):
                _p1 = 110
                continue
            for IJ in range(1, C_MPCOM[1] + 1):
                I = T1 - IJ
                RI = J*X_[oX+I+2] + C
                C = _idiv(RI, C_MPCOM[0])
                C_MPCOM[I+8] = RI - C_MPCOM[0]*C
            if RI < 0:
                _p1 = 130
                continue
            for IJ in range(1, 5):
                I = 5 - IJ
                RI = C
                C = _idiv(RI, C_MPCOM[0])
                C_MPCOM[I+4] = RI - C_MPCOM[0]*C
            if C == 0:
                _p1 = 100
                continue
            _p1 = 80
        if _p1 == 80:
            for IJ in range(1, T3 + 1):
                I = T4 - IJ
                C_MPCOM[I+5] = C_MPCOM[I+4]
            RI = C
            C = _idiv(RI, C_MPCOM[0])
            C_MPCOM[5] = RI - C_MPCOM[0]*C
            RE_[0] = RE_[0] + 1
            _t3 = C
            if _t3 < 0:
                _p1 = 130
                continue
            if _t3 == 0:
                _p1 = 100
                continue
            _p1 = 80
            continue
        if _p1 == 100:
            mpnzr(([RS], 0), (RE_, 0), _Z, _TRUNC)
            return
        if _p1 == 110:
            J1 = _idiv(J, C_MPCOM[0])
            J2 = J - J1*C_MPCOM[0]
            for IJ in range(1, T4 + 1):
                C1 = _idiv(C, C_MPCOM[0])
                C2 = C - C_MPCOM[0]*C1
                I = T1 - IJ
                IX = 0
                if I > 0:
                    IX = X_[oX+I+2]
                RI = J2*IX + C2
                IS = _idiv(RI, C_MPCOM[0])
                C = J1*IX + C1 + IS
                C_MPCOM[I+8] = RI - C_MPCOM[0]*IS
            _t4 = C
            if _t4 < 0:
                _p1 = 130
                continue
            if _t4 == 0:
                _p1 = 100
                continue
            _p1 = 80
            continue
        if _p1 == 130:
            mpchk(([1], 0), ([4], 0))
            _io.write(C_MPCOM[3], "' *** INTEGER OVERFLOW IN MPMUL2, B TOO LARGE ***'", [])
            mperr()
            _p1 = 10
            continue
        break
