from .._rt import _imod, cexp, cos, csqrt, sin, sqrt
from .r1mach import r1mach

CONE = complex(1.0, 0.0)
CZERO = complex(0.0, 0.0)
PI = 3.141592653589793
RTPI = 0.15915494309189535

def casyi(_Z, _FNU, _KODE, _N, _Y, _NZ, _RL, _TOL, _ELIM, _ALIM):
    """Subsidiary to CBESI and CBESK"""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    RL = _RL[0][_RL[1]]
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    AK1 = CK = CS1 = CS2 = CZ = DK = EZ = P1 = RZ = S2 = complex(0.0, 0.0)
    AA = ACZ = AEZ = AK = ARG = ARM = ATOL = AZ = BB = BK = DFNU = DNU2 = 0.0
    FDN = RTR1 = S = SGN = SQK = X = YY = 0.0
    I = IB = IL = INU = JL = K = KODED = M = NN = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    _j = 0
    NZ_[oNZ] = 0
    AZ = abs(Z)
    X = Z.real
    ARM = 1000.0*r1mach(([1], 0))
    RTR1 = sqrt(ARM)
    IL = min(2, N)
    DFNU = FNU + (N - IL)
    AK1 = complex(RTPI, 0.0)/Z
    AK1 = csqrt(AK1)
    CZ = Z
    if KODE == 2:
        CZ = Z - complex(X, 0.0)
    ACZ = CZ.real
    if abs(ACZ) > ELIM:
        NZ_[oNZ] = -1
        return
    DNU2 = DFNU + DFNU
    KODED = 1
    if not (abs(ACZ) > ALIM and N > 2):
        KODED = 0
        AK1 = AK1*cexp(CZ)
    FDN = 0.0
    if DNU2 > RTR1:
        FDN = DNU2*DNU2
    EZ = Z*complex(8.0, 0.0)
    AEZ = 8.0*AZ
    S = TOL/AEZ
    JL = int(RL + RL + 2)
    YY = Z.imag
    P1 = CZERO
    if YY != 0.0:
        INU = int(FNU)
        ARG = (FNU - INU)*PI
        INU = INU + N - IL
        AK = -sin(ARG)
        BK = cos(ARG)
        if YY < 0.0:
            BK = -BK
        P1 = complex(AK, BK)
        if _imod(INU, 2) == 1:
            P1 = -P1
    _r1 = range(1, IL + 1)
    for K in _r1:
        _p2 = 0
        while True:
            if _p2 == 0:
                SQK = FDN - 1.0
                ATOL = S*abs(SQK)
                SGN = 1.0
                CS1 = CONE
                CS2 = CONE
                CK = CONE
                AK = 0.0
                AA = 1.0
                BB = AEZ
                DK = EZ
                for J in range(1, JL + 1):
                    CK = CK*complex(SQK, 0.0)/DK
                    CS2 = CS2 + CK
                    SGN = -SGN
                    CS1 = CS1 + CK*complex(SGN, 0.0)
                    DK = DK + EZ
                    AA = AA*abs(SQK)/BB
                    BB = BB + AEZ
                    AK = AK + 8.0
                    SQK = SQK - AK
                    if AA <= ATOL:
                        _p2 = 40
                        _j = 40
                        break
                if _j:
                    _j = 0; continue
                NZ_[oNZ] = -2
                return
            if _p2 == 40:
                S2 = CS1
                if X + X < ELIM:
                    S2 = S2 + P1*CS2*cexp(-Z - Z)
                FDN = FDN + 8.0*DFNU + 4.0
                P1 = -P1
                M = N - IL + K
                Y_[oY+M] = S2*AK1
            break
    else: K = _r1.start + len(_r1)*_r1.step
    if N <= 2:
        return
    NN = N
    K = NN - 2
    AK = float(K)
    RZ = (CONE + CONE)/Z
    IB = 3
    for I in range(IB, NN + 1):
        Y_[oY+K] = complex(AK + FNU, 0.0)*RZ*Y_[oY+K+1] + Y_[oY+K+2]
        AK = AK - 1.0
        K = K - 1
    if KODED == 0:
        return
    CK = cexp(CZ)
    for I in range(1, NN + 1):
        Y_[oY+I] = Y_[oY+I]*CK
    return
