from .._rt import _imod, _sign, cos, sin
from .cbinu import cbinu
from .cbknu import cbknu
from .cs1s2 import cs1s2
from .r1mach import r1mach

CONE = complex(1.0, 0.0)
PI = 3.141592653589793

def cacon(_Z, _FNU, _KODE, _MR, _N, _Y, _NZ, _RL, _FNUL, _TOL, _ELIM, _ALIM):
    """Subsidiary to CBESH and CBESK"""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    MR = _MR[0][_MR[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    RL = _RL[0][_RL[1]]
    FNUL = _FNUL[0][_FNUL[1]]
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    C1_ = [complex(0.0, 0.0)]
    C2_ = [complex(0.0, 0.0)]
    IUF_ = [0]
    NW_ = [0]
    CK = CS = CSCL = CSCR = CSGN = CSPN = RZ = SC1 = SC2 = ST = S1 = S2 = complex(0.0, 0.0)
    ZN = complex(0.0, 0.0)
    ARG = ASCLE = AS2 = BSCLE = CPN = C1I = C1M = C1R = FMR = SGN = SPN = YY = 0.0
    I = INU = KFLAG = NN = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    CSS = [complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0)]
    CSR = [complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0)]
    CY = [complex(0.0, 0.0), complex(0.0, 0.0)]
    BRY = [0.0, 0.0, 0.0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            ZN = -Z
            NN = N
            cbinu(([ZN], 0), _FNU, _KODE, ([NN], 0), _Y, (NW_, 0), _RL, _FNUL, _TOL, _ELIM, _ALIM)
            if not NW_[0] < 0:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        NN = min(2, N)
                        cbknu(([ZN], 0), _FNU, _KODE, ([NN], 0), (CY, 0), (NW_, 0), _TOL, _ELIM, _ALIM)
                        if NW_[0] != 0:
                            _p1 = 80
                            _j = 80
                            break
                        S1 = CY[0]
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
                        IUF_[0] = 0
                        C1_[0] = S1
                        C2_[0] = Y_[oY+1]
                        ASCLE = 1000.0*r1mach(([1], 0))/TOL
                        if KODE != 1:
                            cs1s2(([ZN], 0), (C1_, 0), (C2_, 0), (NW_, 0), ([ASCLE], 0), _ALIM, (IUF_, 0))
                            NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                            SC1 = C1_[0]
                        Y_[oY+1] = CSPN*C1_[0] + CSGN*C2_[0]
                        if N == 1:
                            return
                        CSPN = -CSPN
                        S2 = CY[1]
                        C1_[0] = S2
                        C2_[0] = Y_[oY+2]
                        if KODE != 1:
                            cs1s2(([ZN], 0), (C1_, 0), (C2_, 0), (NW_, 0), ([ASCLE], 0), _ALIM, (IUF_, 0))
                            NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                            SC2 = C1_[0]
                        Y_[oY+2] = CSPN*C1_[0] + CSGN*C2_[0]
                        if N == 2:
                            return
                        CSPN = -CSPN
                        RZ = complex(2.0, 0.0)/ZN
                        CK = complex(FNU + 1.0, 0.0)*RZ
                        CSCL = complex(1.0/TOL, 0.0)
                        CSCR = complex(TOL, 0.0)
                        CSS[0] = CSCL
                        CSS[1] = CONE
                        CSS[2] = CSCR
                        CSR[0] = CSCR
                        CSR[1] = CONE
                        CSR[2] = CSCL
                        BRY[0] = ASCLE
                        BRY[1] = 1.0/ASCLE
                        BRY[2] = r1mach(([2], 0))
                        AS2 = abs(S2)
                        KFLAG = 2
                        if not AS2 > BRY[0]:
                            KFLAG = 1
                        else:
                            if AS2 < BRY[1]:
                                _p2 = 50
                                continue
                            KFLAG = 3
                        _p2 = 50
                    if _p2 == 50:
                        BSCLE = BRY[KFLAG-1]
                        S1 = S1*CSS[KFLAG-1]
                        S2 = S2*CSS[KFLAG-1]
                        CS = CSR[KFLAG-1]
                        for I in range(3, N + 1):
                            _p3 = 0
                            while True:
                                if _p3 == 0:
                                    ST = S2
                                    S2 = CK*S2 + S1
                                    S1 = ST
                                    C1_[0] = S2*CS
                                    ST = C1_[0]
                                    C2_[0] = Y_[oY+I]
                                    if KODE != 1:
                                        if IUF_[0] < 0:
                                            _p3 = 60
                                            continue
                                        cs1s2(([ZN], 0), (C1_, 0), (C2_, 0), (NW_, 0), ([ASCLE], 0), _ALIM, (IUF_, 0))
                                        NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                                        SC1 = SC2
                                        SC2 = C1_[0]
                                        if IUF_[0] != 3:
                                            _p3 = 60
                                            continue
                                        IUF_[0] = -4
                                        S1 = SC1*CSS[KFLAG-1]
                                        S2 = SC2*CSS[KFLAG-1]
                                        ST = SC2
                                    _p3 = 60
                                if _p3 == 60:
                                    Y_[oY+I] = CSPN*C1_[0] + CSGN*C2_[0]
                                    CK = CK + RZ
                                    CSPN = -CSPN
                                    if not KFLAG >= 3:
                                        C1R = C1_[0].real
                                        C1I = C1_[0].imag
                                        C1R = abs(C1R)
                                        C1I = abs(C1I)
                                        C1M = max(C1R, C1I)
                                        if C1M <= BSCLE:
                                            _j = 70
                                            break
                                        KFLAG = KFLAG + 1
                                        BSCLE = BRY[KFLAG-1]
                                        S1 = S1*CS
                                        S2 = ST
                                        S1 = S1*CSS[KFLAG-1]
                                        S2 = S2*CSS[KFLAG-1]
                                        CS = CSR[KFLAG-1]
                                break
                            if _j:
                                _j = 0; continue
                        return
                    break
                if _j:
                    _j = 0; continue
            _p1 = 80
        if _p1 == 80:
            NZ_[oNZ] = -1
            if NW_[0] == -2:
                NZ_[oNZ] = -2
            return
        break
