from .zabs import zabs
from .zasyi import zasyi
from .zbuni import zbuni
from .zmlri import zmlri
from .zseri import zseri
from .zuoik import zuoik
from .zwrsk import zwrsk

ZEROI = 0.0
ZEROR = 0.0

def zbinu(_ZR, _ZI, _FNU, _KODE, _N, _CYR, _CYI, _NZ, _RL, _FNUL, _TOL, _ELIM, _ALIM):
    """Subsidiary to ZAIRY, ZBESH, ZBESI, ZBESJ, ZBESK and ZBIRY"""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    RL = _RL[0][_RL[1]]
    FNUL = _FNUL[0][_FNUL[1]]
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    NLAST_ = [0]
    NW_ = [0]
    AZ = DFNU = 0.0
    I = INW = NN = NUI = 0
    CYR_, oCYR_ = _CYR
    oCYR = oCYR_ - 1
    CYI_, oCYI_ = _CYI
    oCYI = oCYI_ - 1
    CWI = [0.0, 0.0]
    CWR = [0.0, 0.0]
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            AZ = zabs(_ZR, _ZI)
            NN = N
            DFNU = FNU + (N - 1)
            if not AZ <= 2.0:
                if AZ*AZ*0.25 > DFNU + 1.0:
                    _p1 = 20
                    continue
            zseri(_ZR, _ZI, _FNU, _KODE, ([NN], 0), _CYR, _CYI, (NW_, 0), _TOL, _ELIM, _ALIM)
            INW = abs(NW_[0])
            NZ_[oNZ] = NZ_[oNZ] + INW
            NN = NN - INW
            if NN == 0:
                return
            if NW_[0] >= 0:
                return
            DFNU = FNU + (NN - 1)
            _p1 = 20
        if _p1 == 20:
            if not AZ < RL:
                if not DFNU <= 1.0:
                    if AZ + AZ < DFNU*DFNU:
                        _p1 = 50
                        continue
                zasyi(_ZR, _ZI, _FNU, _KODE, ([NN], 0), _CYR, _CYI, (NW_, 0), _RL, _TOL, _ELIM, _ALIM)
                if NW_[0] < 0:
                    _p1 = 130
                    continue
                return
            if DFNU <= 1.0:
                _p1 = 70
                continue
            _p1 = 50
        if _p1 == 50:
            zuoik(_ZR, _ZI, _FNU, _KODE, ([1], 0), ([NN], 0), _CYR, _CYI, (NW_, 0), _TOL, _ELIM, _ALIM)
            if NW_[0] < 0:
                _p1 = 130
                continue
            NZ_[oNZ] = NZ_[oNZ] + NW_[0]
            NN = NN - NW_[0]
            if NN == 0:
                return
            DFNU = FNU + (NN - 1)
            if DFNU > FNUL:
                _p1 = 110
                continue
            if AZ > FNUL:
                _p1 = 110
                continue
            _p1 = 60
        if _p1 == 60:
            if AZ > RL:
                _p1 = 80
                continue
            _p1 = 70
        if _p1 == 70:
            zmlri(_ZR, _ZI, _FNU, _KODE, ([NN], 0), _CYR, _CYI, (NW_, 0), _TOL)
            if NW_[0] < 0:
                _p1 = 130
                continue
            return
        if _p1 == 80:
            zuoik(_ZR, _ZI, _FNU, _KODE, ([2], 0), ([2], 0), (CWR, 0), (CWI, 0), (NW_, 0), _TOL, _ELIM, _ALIM)
            if not NW_[0] >= 0:
                NZ_[oNZ] = NN
                for I in range(1, NN + 1):
                    CYR_[oCYR+I] = ZEROR
                    CYI_[oCYI+I] = ZEROI
                return
            if NW_[0] > 0:
                _p1 = 130
                continue
            zwrsk(_ZR, _ZI, _FNU, _KODE, ([NN], 0), _CYR, _CYI, (NW_, 0), (CWR, 0), (CWI, 0), _TOL, _ELIM, _ALIM)
            if NW_[0] < 0:
                _p1 = 130
                continue
            return
        if _p1 == 110:
            NUI = int(FNUL - DFNU + 1)
            NUI = max(NUI, 0)
            zbuni(_ZR, _ZI, _FNU, _KODE, ([NN], 0), _CYR, _CYI, (NW_, 0), ([NUI], 0), (NLAST_, 0), _FNUL, _TOL, _ELIM, _ALIM)
            if not NW_[0] < 0:
                NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                if NLAST_[0] == 0:
                    return
                NN = NLAST_[0]
                _p1 = 60
                continue
            _p1 = 130
        if _p1 == 130:
            NZ_[oNZ] = -1
            if NW_[0] == -2:
                NZ_[oNZ] = -2
            return
        break
