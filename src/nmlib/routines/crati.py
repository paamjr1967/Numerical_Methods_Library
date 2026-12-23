from .._rt import sqrt

CONE = complex(1.0, 0.0)
CZERO = complex(0.0, 0.0)

def crati(_Z, _FNU, _N, _CY, _TOL):
    """Subsidiary to CBESH, CBESI and CBESK"""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    N = _N[0][_N[1]]
    TOL = _TOL[0][_TOL[1]]
    CDFNU = PT = P1 = P2 = RZ = T1 = complex(0.0, 0.0)
    AK = AMAGZ = AP1 = AP2 = ARG = AZ = DFNU = FDNU = FLAM = FNUP = RAP1 = RHO = 0.0
    TEST = TEST1 = 0.0
    ID = IDNU = INU = ITIME = K = KK = MAGZ = 0
    CY_, oCY_ = _CY
    oCY = oCY_ - 1
    AZ = abs(Z)
    INU = int(FNU)
    IDNU = INU + N - 1
    FDNU = float(IDNU)
    MAGZ = int(AZ)
    AMAGZ = float(MAGZ + 1)
    FNUP = max(AMAGZ, FDNU)
    ID = IDNU - MAGZ - 1
    ITIME = 1
    K = 1
    RZ = (CONE + CONE)/Z
    T1 = complex(FNUP, 0.0)*RZ
    P2 = -T1
    P1 = CONE
    T1 = T1 + RZ
    if ID > 0:
        ID = 0
    AP2 = abs(P2)
    AP1 = abs(P1)
    ARG = (AP2 + AP2)/(AP1*TOL)
    TEST1 = sqrt(ARG)
    TEST = TEST1
    RAP1 = 1.0/AP1
    P1 = P1*complex(RAP1, 0.0)
    P2 = P2*complex(RAP1, 0.0)
    AP2 = AP2*RAP1
    while True:
        K = K + 1
        AP1 = AP2
        PT = P2
        P2 = P1 - T1*P2
        P1 = PT
        T1 = T1 + RZ
        AP2 = abs(P2)
        if AP1 <= TEST:
            continue
        if ITIME != 2:
            AK = abs(T1)*0.5
            FLAM = AK + sqrt(AK*AK - 1.0)
            RHO = min(AP2/AP1, FLAM)
            TEST = TEST1*sqrt(RHO/(RHO*RHO - 1.0))
            ITIME = 2
            continue
        break
    KK = K + 1 - ID
    AK = float(KK)
    DFNU = FNU + (N - 1)
    CDFNU = complex(DFNU, 0.0)
    T1 = complex(AK, 0.0)
    P1 = complex(1.0/AP2, 0.0)
    P2 = CZERO
    for I in range(1, KK + 1):
        PT = P1
        P1 = RZ*(CDFNU + T1)*P1 + P2
        P2 = PT
        T1 = T1 - CONE
    if not (P1.real != 0.0 or P1.imag != 0.0):
        P1 = complex(TOL, TOL)
    CY_[oCY+N] = P2/P1
    if N == 1:
        return
    K = N - 1
    AK = float(K)
    T1 = complex(AK, 0.0)
    CDFNU = complex(FNU, 0.0)*RZ
    for I in range(2, N + 1):
        PT = CDFNU + T1*RZ + CY_[oCY+K+1]
        if not (PT.real != 0.0 or PT.imag != 0.0):
            PT = complex(TOL, TOL)
        CY_[oCY+K] = CONE/PT
        T1 = T1 - CONE
        K = K - 1
    return
