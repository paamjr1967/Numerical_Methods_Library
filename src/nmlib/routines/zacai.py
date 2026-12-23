from .._rt import _imod, _sign, cos, sin
from .d1mach import d1mach
from .zabs import zabs
from .zasyi import zasyi
from .zbknu import zbknu
from .zmlri import zmlri
from .zs1s2 import zs1s2
from .zseri import zseri

PI = 3.141592653589793

def zacai(_ZR, _ZI, _FNU, _KODE, _MR, _N, _YR, _YI, _NZ, _RL, _TOL, _ELIM, _ALIM):
    """Subsidiary to ZAIRY"""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    MR = _MR[0][_MR[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    RL = _RL[0][_RL[1]]
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    C1R_ = [0.0]
    C1I_ = [0.0]
    C2R_ = [0.0]
    C2I_ = [0.0]
    IUF_ = [0]
    NW_ = [0]
    ARG = ASCLE = AZ = CSGNR = CSGNI = CSPNR = CSPNI = DFNU = FMR = SGN = YY = ZNR = 0.0
    ZNI = 0.0
    INU = NN = 0
    YR_, oYR_ = _YR
    oYR = oYR_ - 1
    YI_, oYI_ = _YI
    oYI = oYI_ - 1
    CYR = [0.0, 0.0]
    CYI = [0.0, 0.0]
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            ZNR = -ZR
            ZNI = -ZI
            AZ = zabs(_ZR, _ZI)
            NN = N
            DFNU = FNU + (N - 1)
            if not AZ <= 2.0:
                if AZ*AZ*0.25 > DFNU + 1.0:
                    _p1 = 20
                    continue
            zseri(([ZNR], 0), ([ZNI], 0), _FNU, _KODE, ([NN], 0), _YR, _YI, (NW_, 0), _TOL, _ELIM, _ALIM)
            _p1 = 40
            continue
        if _p1 == 20:
            if not AZ < RL:
                zasyi(([ZNR], 0), ([ZNI], 0), _FNU, _KODE, ([NN], 0), _YR, _YI, (NW_, 0), _RL, _TOL, _ELIM, _ALIM)
                if NW_[0] < 0:
                    _p1 = 80
                    continue
            else:
                zmlri(([ZNR], 0), ([ZNI], 0), _FNU, _KODE, ([NN], 0), _YR, _YI, (NW_, 0), _TOL)
                if NW_[0] < 0:
                    _p1 = 80
                    continue
            _p1 = 40
        if _p1 == 40:
            zbknu(([ZNR], 0), ([ZNI], 0), _FNU, _KODE, ([1], 0), (CYR, 0), (CYI, 0), (NW_, 0), _TOL, _ELIM, _ALIM)
            if NW_[0] == 0:
                FMR = float(MR)
                SGN = -_sign(PI, FMR)
                CSGNR = 0.0
                CSGNI = SGN
                if KODE != 1:
                    YY = -ZNI
                    CSGNR = -(CSGNI*sin(YY))
                    CSGNI = CSGNI*cos(YY)
                INU = int(FNU)
                ARG = (FNU - INU)*SGN
                CSPNR = cos(ARG)
                CSPNI = sin(ARG)
                if _imod(INU, 2) != 0:
                    CSPNR = -CSPNR
                    CSPNI = -CSPNI
                C1R_[0] = CYR[0]
                C1I_[0] = CYI[0]
                C2R_[0] = YR_[oYR+1]
                C2I_[0] = YI_[oYI+1]
                if KODE != 1:
                    IUF_[0] = 0
                    ASCLE = 1000.0*d1mach(([1], 0))/TOL
                    zs1s2(([ZNR], 0), ([ZNI], 0), (C1R_, 0), (C1I_, 0), (C2R_, 0), (C2I_, 0), (NW_, 0), ([ASCLE], 0), _ALIM, (IUF_, 0))
                    NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                YR_[oYR+1] = CSPNR*C1R_[0] - CSPNI*C1I_[0] + CSGNR*C2R_[0] - CSGNI*C2I_[0]
                YI_[oYI+1] = CSPNR*C1I_[0] + CSPNI*C1R_[0] + CSGNR*C2I_[0] + CSGNI*C2R_[0]
                return
            _p1 = 80
        if _p1 == 80:
            NZ_[oNZ] = -1
            if NW_[0] == -2:
                NZ_[oNZ] = -2
            return
        break
