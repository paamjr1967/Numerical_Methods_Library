from .._rt import _common, _io
from .mpadd3 import mpadd3
from .mpchk import mpchk
from .mperr import mperr
from .mpnzr import mpnzr
from .mpstr import mpstr

C_MPCOM = _common('MPCOM', 35)

def mpadd2(_X, _Y, _Z, _Y1, _TRUNC):
    """Subsidiary to DQDOTA and DQDOTI"""
    TRUNC = _TRUNC[0][_TRUNC[1]]
    RE_ = [0]
    S = ED = RS = MED = J = 0
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    Y1_, oY1_ = _Y1
    oY1 = oY1_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if X_[oX+1] == 0:
                mpstr(_Y, _Z)
                Z_[oZ+1] = Y1_[oY1+1]
                return
            if Y1_[oY1+1] == 0:
                mpstr(_X, _Z)
                return
            S = X_[oX+1]*Y1_[oY1+1]
            if not abs(S) <= 1:
                mpchk(([1], 0), ([4], 0))
                _io.write(C_MPCOM[3], "' *** SIGN NOT 0, +1 OR -1 IN CALL TO MPADD2,',                   ' POSSIBLE OVERWRITING PROBLEM ***'", [])
                mperr()
                Z_[oZ+1] = 0
                return
            ED = X_[oX+2] - Y_[oY+2]
            MED = abs(ED)
            _t2 = ED
            if _t2 < 0:
                _p1 = 90
                continue
            if _t2 == 0:
                _p1 = 70
                continue
            _p1 = 120
            continue
        if _p1 == 70:
            if S > 0:
                _p1 = 100
                continue
            for J in range(1, C_MPCOM[1] + 1):
                _t3 = X_[oX+J+2] - Y_[oY+J+2]
                if _t3 < 0:
                    _p1 = 100
                    _j = 100
                    break
                if _t3 == 0:
                    continue
                _p1 = 130
                _j = 130
                break
            if _j:
                _j = 0; continue
            Z_[oZ+1] = 0
            return
        if _p1 == 90:
            if MED > C_MPCOM[1]:
                mpstr(_Y, _Z)
                Z_[oZ+1] = Y1_[oY1+1]
                return
            _p1 = 100
        if _p1 == 100:
            RS = Y1_[oY1+1]
            RE_[0] = Y_[oY+2]
            mpadd3(_X, _Y, ([S], 0), ([MED], 0), (RE_, 0))
            mpnzr(([RS], 0), (RE_, 0), _Z, _TRUNC)
            return
        if _p1 == 120:
            if MED > C_MPCOM[1]:
                mpstr(_X, _Z)
                return
            _p1 = 130
        if _p1 == 130:
            RS = X_[oX+1]
            RE_[0] = X_[oX+2]
            mpadd3(_Y, _X, ([S], 0), ([MED], 0), (RE_, 0))
            mpnzr(([RS], 0), (RE_, 0), _Z, _TRUNC)
            return
        break
