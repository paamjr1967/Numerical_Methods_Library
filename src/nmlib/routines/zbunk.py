from .zunk1 import zunk1
from .zunk2 import zunk2

def zbunk(_ZR, _ZI, _FNU, _KODE, _MR, _N, _YR, _YI, _NZ, _TOL, _ELIM, _ALIM):
    """Subsidiary to ZBESH and ZBESK"""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    MR = _MR[0][_MR[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    AX = AY = 0.0
    YR_, oYR_ = _YR
    oYR = oYR_ - 1
    YI_, oYI_ = _YI
    oYI = oYI_ - 1
    NZ_[oNZ] = 0
    AX = abs(ZR)*1.7321
    AY = abs(ZI)
    if AY > AX:
        zunk2(_ZR, _ZI, _FNU, _KODE, _MR, _N, _YR, _YI, _NZ, _TOL, _ELIM, _ALIM)
        return
    zunk1(_ZR, _ZI, _FNU, _KODE, _MR, _N, _YR, _YI, _NZ, _TOL, _ELIM, _ALIM)
    return
