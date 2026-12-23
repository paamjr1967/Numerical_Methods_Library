from .casyi import casyi
from .cbuni import cbuni
from .cmlri import cmlri
from .cseri import cseri
from .cuoik import cuoik
from .cwrsk import cwrsk

CZERO = complex(0.0, 0.0)

def cbinu(_Z, _FNU, _KODE, _N, _CY, _NZ, _RL, _FNUL, _TOL, _ELIM, _ALIM):
    """Subsidiary to CAIRY, CBESH, CBESI, CBESJ, CBESK and CBIRY"""
    Z = _Z[0][_Z[1]]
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
    CY_, oCY_ = _CY
    oCY = oCY_ - 1
    CW = [complex(0.0, 0.0), complex(0.0, 0.0)]
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            AZ = abs(Z)
            NN = N
            DFNU = FNU + (N - 1)
            if not AZ <= 2.0:
                if AZ*AZ*0.25 > DFNU + 1.0:
                    _p1 = 20
                    continue
            cseri(_Z, _FNU, _KODE, ([NN], 0), _CY, (NW_, 0), _TOL, _ELIM, _ALIM)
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
                casyi(_Z, _FNU, _KODE, ([NN], 0), _CY, (NW_, 0), _RL, _TOL, _ELIM, _ALIM)
                if NW_[0] < 0:
                    _p1 = 130
                    continue
                return
            if DFNU <= 1.0:
                _p1 = 70
                continue
            _p1 = 50
        if _p1 == 50:
            cuoik(_Z, _FNU, _KODE, ([1], 0), ([NN], 0), _CY, (NW_, 0), _TOL, _ELIM, _ALIM)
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
            cmlri(_Z, _FNU, _KODE, ([NN], 0), _CY, (NW_, 0), _TOL)
            if NW_[0] < 0:
                _p1 = 130
                continue
            return
        if _p1 == 80:
            cuoik(_Z, _FNU, _KODE, ([2], 0), ([2], 0), (CW, 0), (NW_, 0), _TOL, _ELIM, _ALIM)
            if not NW_[0] >= 0:
                NZ_[oNZ] = NN
                for I in range(1, NN + 1):
                    CY_[oCY+I] = CZERO
                return
            if NW_[0] > 0:
                _p1 = 130
                continue
            cwrsk(_Z, _FNU, _KODE, ([NN], 0), _CY, (NW_, 0), (CW, 0), _TOL, _ELIM, _ALIM)
            if NW_[0] < 0:
                _p1 = 130
                continue
            return
        if _p1 == 110:
            NUI = int(FNUL - DFNU + 1)
            NUI = max(NUI, 0)
            cbuni(_Z, _FNU, _KODE, ([NN], 0), _CY, (NW_, 0), ([NUI], 0), (NLAST_, 0), _FNUL, _TOL, _ELIM, _ALIM)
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
