from .cunk1 import cunk1
from .cunk2 import cunk2

def cbunk(_Z, _FNU, _KODE, _MR, _N, _Y, _NZ, _TOL, _ELIM, _ALIM):
    """Subsidiary to CBESH and CBESK"""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    MR = _MR[0][_MR[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    AX = AY = XX = YY = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    NZ_[oNZ] = 0
    XX = Z.real
    YY = Z.imag
    AX = abs(XX)*1.7321
    AY = abs(YY)
    if AY > AX:
        cunk2(_Z, _FNU, _KODE, _MR, _N, _Y, _NZ, _TOL, _ELIM, _ALIM)
        return
    cunk1(_Z, _FNU, _KODE, _MR, _N, _Y, _NZ, _TOL, _ELIM, _ALIM)
    return
