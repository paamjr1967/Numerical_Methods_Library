from .._rt import cos, sin
from .cbknu import cbknu
from .crati import crati
from .r1mach import r1mach

def cwrsk(_ZR, _FNU, _KODE, _N, _Y, _NZ, _CW, _TOL, _ELIM, _ALIM):
    """Subsidiary to CBESI and CBESK"""
    ZR = _ZR[0][_ZR[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    NW_ = [0]
    CINU = CSCL = CT = C1 = C2 = RCT = ST = complex(0.0, 0.0)
    ACT = ACW = ASCLE = S1 = S2 = YY = 0.0
    I = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    CW_, oCW_ = _CW
    oCW = oCW_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            cbknu(_ZR, _FNU, _KODE, ([2], 0), _CW, (NW_, 0), _TOL, _ELIM, _ALIM)
            if NW_[0] != 0:
                NZ_[oNZ] = -1
                if NW_[0] == -2:
                    NZ_[oNZ] = -2
                return
            crati(_ZR, _FNU, _N, _Y, _TOL)
            CINU = complex(1.0, 0.0)
            if KODE != 1:
                YY = ZR.imag
                S1 = cos(YY)
                S2 = sin(YY)
                CINU = complex(S1, S2)
            ACW = abs(CW_[oCW+2])
            ASCLE = 1000.0*r1mach(([1], 0))/TOL
            CSCL = complex(1.0, 0.0)
            if not ACW > ASCLE:
                CSCL = complex(1.0/TOL, 0.0)
            else:
                ASCLE = 1.0/ASCLE
                if ACW < ASCLE:
                    _p1 = 30
                    continue
                CSCL = complex(TOL, 0.0)
            _p1 = 30
        if _p1 == 30:
            C1 = CW_[oCW+1]*CSCL
            C2 = CW_[oCW+2]*CSCL
            ST = Y_[oY+1]
            CT = ZR*(C2 + ST*C1)
            ACT = abs(CT)
            RCT = complex(1.0/ACT, 0.0)
            CT = CT.conjugate()*RCT
            CINU = CINU*RCT*CT
            Y_[oY+1] = CINU*CSCL
            if N == 1:
                return
            for I in range(2, N + 1):
                CINU = ST*CINU
                ST = Y_[oY+I]
                Y_[oY+I] = CINU*CSCL
            return
        break
