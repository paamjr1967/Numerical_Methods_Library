from .._rt import _imod, _sign, cos, sin
from .casyi import casyi
from .cbknu import cbknu
from .cmlri import cmlri
from .cs1s2 import cs1s2
from .cseri import cseri
from .r1mach import r1mach

PI = 3.141592653589793

def cacai(_Z, _FNU, _KODE, _MR, _N, _Y, _NZ, _RL, _TOL, _ELIM, _ALIM):
    """Subsidiary to CAIRY"""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    MR = _MR[0][_MR[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    RL = _RL[0][_RL[1]]
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    C1_ = [complex(0.0, 0.0)]
    C2_ = [complex(0.0, 0.0)]
    IUF_ = [0]
    NW_ = [0]
    CSGN = CSPN = ZN = complex(0.0, 0.0)
    ARG = ASCLE = AZ = CPN = DFNU = FMR = SGN = SPN = YY = 0.0
    INU = NN = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    CY = [complex(0.0, 0.0), complex(0.0, 0.0)]
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            ZN = -Z
            AZ = abs(Z)
            NN = N
            DFNU = FNU + (N - 1)
            if not AZ <= 2.0:
                if AZ*AZ*0.25 > DFNU + 1.0:
                    _p1 = 20
                    continue
            cseri(([ZN], 0), _FNU, _KODE, ([NN], 0), _Y, (NW_, 0), _TOL, _ELIM, _ALIM)
            _p1 = 40
            continue
        if _p1 == 20:
            if not AZ < RL:
                casyi(([ZN], 0), _FNU, _KODE, ([NN], 0), _Y, (NW_, 0), _RL, _TOL, _ELIM, _ALIM)
                if NW_[0] < 0:
                    _p1 = 70
                    continue
            else:
                cmlri(([ZN], 0), _FNU, _KODE, ([NN], 0), _Y, (NW_, 0), _TOL)
                if NW_[0] < 0:
                    _p1 = 70
                    continue
            _p1 = 40
        if _p1 == 40:
            cbknu(([ZN], 0), _FNU, _KODE, ([1], 0), (CY, 0), (NW_, 0), _TOL, _ELIM, _ALIM)
            if NW_[0] == 0:
                FMR = float(MR)
                SGN = -_sign(PI, FMR)
                CSGN = complex(0.0, SGN)
                if KODE != 1:
                    YY = -ZN.imag
                    CPN = cos(YY)
                    SPN = sin(YY)
                    CSGN = CSGN*complex(CPN, SPN)
                INU = int(FNU)
                ARG = (FNU - INU)*SGN
                CPN = cos(ARG)
                SPN = sin(ARG)
                CSPN = complex(CPN, SPN)
                if _imod(INU, 2) == 1:
                    CSPN = -CSPN
                C1_[0] = CY[0]
                C2_[0] = Y_[oY+1]
                if KODE == 1:
                    Y_[oY+1] = CSPN*C1_[0] + CSGN*C2_[0]
                    return
                IUF_[0] = 0
                ASCLE = 1000.0*r1mach(([1], 0))/TOL
                cs1s2(([ZN], 0), (C1_, 0), (C2_, 0), (NW_, 0), ([ASCLE], 0), _ALIM, (IUF_, 0))
                NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                Y_[oY+1] = CSPN*C1_[0] + CSGN*C2_[0]
                return
            _p1 = 70
        if _p1 == 70:
            NZ_[oNZ] = -1
            if NW_[0] == -2:
                NZ_[oNZ] = -2
            return
        break
