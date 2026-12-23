from .._rt import _common, _idiv
from .mpchk import mpchk
from .mpdivi import mpdivi
from .mpmuli import mpmuli
from .mpnzr import mpnzr

C_MPCOM = _common('MPCOM', 35)

def mpcdm(_DX, _Z):
    """Subsidiary to DQDOTA and DQDOTI"""
    DX = _DX[0][_DX[1]]
    RE_ = [0]
    DB = DJ = 0.0
    RS = TP = I2 = IE = I = IB = K = 0
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            mpchk(([1], 0), ([4], 0))
            I2 = C_MPCOM[1] + 4
            _t2 = DX
            if _t2 < 0:
                _p1 = 20
                continue
            if _t2 == 0:
                _p1 = 10
                continue
            _p1 = 30
            continue
        if _p1 == 10:
            Z_[oZ+1] = 0
            return
        if _p1 == 20:
            RS = -1
            DJ = -DX
            _p1 = 40
            continue
        if _p1 == 30:
            RS = 1
            DJ = DX
            _p1 = 40
        if _p1 == 40:
            IE = 0
            while True:
                if not DJ < 1.0:
                    IE = IE + 1
                    DJ = 0.0625*DJ
                    continue
                break
            while True:
                if not DJ >= 0.0625:
                    IE = IE - 1
                    DJ = 16.0*DJ
                    continue
                break
            RE_[0] = 0
            DB = float(C_MPCOM[0])
            for I in range(1, I2 + 1):
                DJ = DB*DJ
                C_MPCOM[I+4] = int(DJ)
                DJ = DJ - float(C_MPCOM[I+4])
            mpnzr(([RS], 0), (RE_, 0), _Z, ([0], 0))
            IB = _idiv(max(7*C_MPCOM[0]*C_MPCOM[0], 32767), 16)
            TP = 1
            _t3 = IE
            if _t3 < 0:
                _p1 = 90
                continue
            if _t3 == 0:
                _p1 = 130
                continue
            _p1 = 110
            continue
        if _p1 == 90:
            K = -IE
            for I in range(1, K + 1):
                TP = 16*TP
                if not (TP <= IB and TP != C_MPCOM[0] and I < K):
                    mpdivi(_Z, ([TP], 0), _Z)
                    TP = 1
            return
        if _p1 == 110:
            for I in range(1, IE + 1):
                TP = 16*TP
                if not (TP <= IB and TP != C_MPCOM[0] and I < IE):
                    mpmuli(_Z, ([TP], 0), _Z)
                    TP = 1
            _p1 = 130
        if _p1 == 130:
            return
        break
