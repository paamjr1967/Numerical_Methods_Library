from .._rt import sqrt
from .zabs import zabs
from .zdiv import zdiv

CONEI = 0.0
CONER = 1.0
CZEROI = 0.0
CZEROR = 0.0
RT2 = 1.4142135623730951

def zrati(_ZR, _ZI, _FNU, _N, _CYR, _CYI, _TOL):
    """Subsidiary to ZBESH, ZBESI and ZBESK"""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    N = _N[0][_N[1]]
    TOL = _TOL[0][_TOL[1]]
    AK = AMAGZ = AP1 = AP2 = ARG = AZ = CDFNUI = CDFNUR = DFNU = FDNU = FLAM = FNUP = 0.0
    PTI = PTR = P1I = P1R = P2I = P2R = RAK = RAP1 = RHO = RZI = RZR = TEST = 0.0
    TEST1 = TTI = TTR = T1I = T1R = 0.0
    ID = IDNU = INU = ITIME = K = KK = MAGZ = 0
    CYR_, oCYR_ = _CYR
    oCYR = oCYR_ - 1
    CYI_, oCYI_ = _CYI
    oCYI = oCYI_ - 1
    AZ = zabs(_ZR, _ZI)
    INU = int(FNU)
    IDNU = INU + N - 1
    MAGZ = int(AZ)
    AMAGZ = float(MAGZ + 1)
    FDNU = float(IDNU)
    FNUP = max(AMAGZ, FDNU)
    ID = IDNU - MAGZ - 1
    ITIME = 1
    K = 1
    PTR = 1.0/AZ
    RZR = PTR*(ZR + ZR)*PTR
    RZI = -(PTR*(ZI + ZI)*PTR)
    T1R = RZR*FNUP
    T1I = RZI*FNUP
    P2R = -T1R
    P2I = -T1I
    P1R = CONER
    P1I = CONEI
    T1R = T1R + RZR
    T1I = T1I + RZI
    if ID > 0:
        ID = 0
    AP2 = zabs(([P2R], 0), ([P2I], 0))
    AP1 = zabs(([P1R], 0), ([P1I], 0))
    ARG = (AP2 + AP2)/(AP1*TOL)
    TEST1 = sqrt(ARG)
    TEST = TEST1
    RAP1 = 1.0/AP1
    P1R = P1R*RAP1
    P1I = P1I*RAP1
    P2R = P2R*RAP1
    P2I = P2I*RAP1
    AP2 = AP2*RAP1
    while True:
        K = K + 1
        AP1 = AP2
        PTR = P2R
        PTI = P2I
        P2R = P1R - (T1R*PTR - T1I*PTI)
        P2I = P1I - (T1R*PTI + T1I*PTR)
        P1R = PTR
        P1I = PTI
        T1R = T1R + RZR
        T1I = T1I + RZI
        AP2 = zabs(([P2R], 0), ([P2I], 0))
        if AP1 <= TEST:
            continue
        if ITIME != 2:
            AK = zabs(([T1R], 0), ([T1I], 0))*0.5
            FLAM = AK + sqrt(AK*AK - 1.0)
            RHO = min(AP2/AP1, FLAM)
            TEST = TEST1*sqrt(RHO/(RHO*RHO - 1.0))
            ITIME = 2
            continue
        break
    KK = K + 1 - ID
    AK = float(KK)
    T1R = AK
    T1I = CZEROI
    DFNU = FNU + (N - 1)
    P1R = 1.0/AP2
    P1I = CZEROI
    P2R = CZEROR
    P2I = CZEROI
    for I in range(1, KK + 1):
        PTR = P1R
        PTI = P1I
        RAP1 = DFNU + T1R
        TTR = RZR*RAP1
        TTI = RZI*RAP1
        P1R = PTR*TTR - PTI*TTI + P2R
        P1I = PTR*TTI + PTI*TTR + P2I
        P2R = PTR
        P2I = PTI
        T1R = T1R - CONER
    if not (P1R != CZEROR or P1I != CZEROI):
        P1R = TOL
        P1I = TOL
    zdiv(([P2R], 0), ([P2I], 0), ([P1R], 0), ([P1I], 0), (CYR_, oCYR+N), (CYI_, oCYI+N))
    if N == 1:
        return
    K = N - 1
    AK = float(K)
    T1R = AK
    T1I = CZEROI
    CDFNUR = FNU*RZR
    CDFNUI = FNU*RZI
    for I in range(2, N + 1):
        PTR = CDFNUR + (T1R*RZR - T1I*RZI) + CYR_[oCYR+K+1]
        PTI = CDFNUI + (T1R*RZI + T1I*RZR) + CYI_[oCYI+K+1]
        AK = zabs(([PTR], 0), ([PTI], 0))
        if AK == CZEROR:
            PTR = TOL
            PTI = TOL
            AK = TOL*RT2
        RAK = CONER/AK
        CYR_[oCYR+K] = RAK*PTR*RAK
        CYI_[oCYI+K] = -(RAK*PTI*RAK)
        T1R = T1R - CONER
        K = K - 1
    return
