from .._rt import _common, _io, _pow, log
from .mpchk import mpchk
from .mperr import mperr

C_MPCOM = _common('MPCOM', 35)

def mpcmd(_X, _DZ):
    """Subsidiary to DQDOTA and DQDOTI"""
    DZ_, oDZ = _DZ
    DB = DZ2 = 0.0
    TM = I = 0
    X_, oX_ = _X
    oX = oX_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            mpchk(([1], 0), ([4], 0))
            DZ_[oDZ] = 0.0
            if X_[oX+1] == 0:
                return
            DB = float(C_MPCOM[0])
            for I in range(1, C_MPCOM[1] + 1):
                DZ_[oDZ] = DB*DZ_[oDZ] + float(X_[oX+I+2])
                TM = I
                DZ2 = DZ_[oDZ] + 1.0
                if DZ2 - DZ_[oDZ] <= 0.0:
                    _p1 = 20
                    _j = 20
                    break
            if _j:
                _j = 0; continue
            _p1 = 20
        if _p1 == 20:
            DZ_[oDZ] = DZ_[oDZ]*_pow(DB, X_[oX+2] - TM)
            if DZ_[oDZ] <= 0.0:
                _io.write(C_MPCOM[3], "' *** FLOATING-POINT OVER/UNDER-FLOW IN MPCMD ***'", [])
                mperr()
                return
            if abs(float(X_[oX+2]) - (log(DZ_[oDZ])/log(float(C_MPCOM[0])) + 0.5)) > 0.6:
                _io.write(C_MPCOM[3], "' *** FLOATING-POINT OVER/UNDER-FLOW IN MPCMD ***'", [])
                mperr()
                return
            if X_[oX+1] < 0:
                DZ_[oDZ] = -DZ_[oDZ]
            return
        break
