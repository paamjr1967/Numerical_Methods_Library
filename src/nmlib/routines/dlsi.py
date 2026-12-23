from .._rt import sqrt
from .d1mach import d1mach
from .dasum import dasum
from .daxpy import daxpy
from .dcopy import dcopy
from .ddot import ddot
from .dh12 import dh12
from .dhfti import dhfti
from .dlpdp import dlpdp
from .dscal import dscal
from .dswap import dswap

DRELPR_ = [0.0]
FIRST_ = [True]

def dlsi(_W, _MDW, _MA, _MG, _N, _PRGOPT, _X, _RNORM, _MODE, _WS, _IP):
    """Subsidiary to DLSEI"""
    MDW = _MDW[0][_MDW[1]]
    MA = _MA[0][_MA[1]]
    MG = _MG[0][_MG[1]]
    N = _N[0][_N[1]]
    RNORM_, oRNORM = _RNORM
    MODE_, oMODE = _MODE
    XNORM_ = [0.0]
    KRANK_ = [0]
    MDLPDP_ = [0]
    ANORM = FAC = GAM = RB = TAU = TOL = 0.0
    I = J = K = KEY = KRM1 = KRP1 = L = LAST = LINK = M = MAP1 = MINMAN = 0
    N1 = N2 = N3 = NEXT = NP1 = 0
    COV = SCLCOV = False
    W_, oW_ = _W
    s1W = MDW
    oW = oW_ - s1W - 1
    PRGOPT_, oPRGOPT_ = _PRGOPT
    oPRGOPT = oPRGOPT_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    WS_, oWS_ = _WS
    oWS = oWS_ - 1
    IP_, oIP_ = _IP
    oIP = oIP_ - 1
    if FIRST_[0]:
        DRELPR_[0] = d1mach(([4], 0))
    FIRST_[0] = False
    TOL = sqrt(DRELPR_[0])
    MODE_[oMODE] = 0
    RNORM_[oRNORM] = 0.0
    M = MA + MG
    NP1 = N + 1
    KRANK_[0] = 0
    if N <= 0 or M <= 0:
        IP_[oIP+1] = KRANK_[0]
        IP_[oIP+2] = N + max(M, N) + (MG + 2)*(N + 7)
        return
    COV = False
    SCLCOV = True
    LAST = 1
    LINK = int(PRGOPT_[oPRGOPT+1])
    while True:
        if LINK > 1:
            KEY = int(PRGOPT_[oPRGOPT+LAST+1])
            if KEY == 1:
                COV = PRGOPT_[oPRGOPT+LAST+2] != 0.0
            if KEY == 10:
                SCLCOV = PRGOPT_[oPRGOPT+LAST+2] == 0.0
            if KEY == 5:
                TOL = max(DRELPR_[0], PRGOPT_[oPRGOPT+LAST+2])
            NEXT = int(PRGOPT_[oPRGOPT+LINK])
            LAST = LINK
            LINK = NEXT
            continue
        break
    ANORM = 0.0
    for J in range(1, N + 1):
        ANORM = max(ANORM, dasum(_MA, (W_, oW+J*s1W+1), ([1], 0)))
    TAU = TOL*ANORM
    dcopy(_N, ([0.0], 0), ([0], 0), _WS, ([1], 0))
    dcopy(_MA, (W_, oW+NP1*s1W+1), ([1], 0), _WS, ([1], 0))
    K = max(M, N)
    MINMAN = min(MA, N)
    N1 = K + 1
    N2 = N1 + N
    dhfti(_W, _MDW, _MA, _N, _WS, _MA, ([1], 0), ([TAU], 0), (KRANK_, 0), _RNORM, (WS_, oWS+N2), (WS_, oWS+N1), _IP)
    FAC = 1.0
    GAM = float(MA - KRANK_[0])
    if KRANK_[0] < MA and SCLCOV:
        FAC = RNORM_[oRNORM]*RNORM_[oRNORM]/GAM
    MAP1 = MA + 1
    if MA < M:
        if MINMAN > 0:
            for I in range(MAP1, M + 1):
                W_[oW+I+NP1*s1W] = W_[oW+I+NP1*s1W] - ddot(_N, (W_, oW+I+s1W), _MDW, _WS, ([1], 0))
            for I in range(1, MINMAN + 1):
                dswap(_MG, (W_, oW+MAP1+I*s1W), ([1], 0), (W_, oW+MAP1+IP_[oIP+I]*s1W), ([1], 0))
            if KRANK_[0] > 0 and KRANK_[0] < N:
                for I in range(KRANK_[0], 0, -1):
                    dh12(([2], 0), ([I], 0), ([KRANK_[0] + 1], 0), _N, (W_, oW+I+s1W), _MDW, (WS_, oWS+N1 + I-1), (W_, oW+MAP1+s1W), _MDW, ([1], 0), _MG)
            for I in range(MAP1, M + 1):
                for J in range(1, KRANK_[0] + 1):
                    W_[oW+I+J*s1W] = (W_[oW+I+J*s1W] - ddot(([J - 1], 0), (W_, oW+J*s1W+1), ([1], 0), (W_, oW+I+s1W), _MDW))/W_[oW+J+J*s1W]
        dlpdp((W_, oW+MAP1+s1W), _MDW, _MG, (KRANK_, 0), ([N - KRANK_[0]], 0), _PRGOPT, _X, (XNORM_, 0), (MDLPDP_, 0), (WS_, oWS+N2), (IP_, oIP+N+1))
        if MDLPDP_[0] == 1:
            for I in range(KRANK_[0], 0, -1):
                X_[oX+I] = (X_[oX+I] - ddot(([KRANK_[0] - I], 0), (W_, oW+I+(I + 1)*s1W), _MDW, (X_, oX+I+1), ([1], 0)))/W_[oW+I+I*s1W]
            if KRANK_[0] < N:
                for I in range(1, KRANK_[0] + 1):
                    dh12(([2], 0), ([I], 0), ([KRANK_[0] + 1], 0), _N, (W_, oW+I+s1W), _MDW, (WS_, oWS+N1 + I-1), _X, ([1], 0), ([1], 0), ([1], 0))
            if MINMAN > 0:
                for I in range(MINMAN, 0, -1):
                    dswap(([1], 0), (X_, oX+I), ([1], 0), (X_, oX+IP_[oIP+I]), ([1], 0))
                for I in range(1, N + 1):
                    X_[oX+I] = X_[oX+I] + WS_[oWS+I]
                RNORM_[oRNORM] = sqrt(RNORM_[oRNORM]*RNORM_[oRNORM] + XNORM_[0]*XNORM_[0])
        else:
            MODE_[oMODE] = 2
    else:
        dcopy(_N, _WS, ([1], 0), _X, ([1], 0))
    if not COV or KRANK_[0] <= 0:
        IP_[oIP+1] = KRANK_[0]
        IP_[oIP+2] = N + max(M, N) + (MG + 2)*(N + 7)
        return
    KRM1 = KRANK_[0] - 1
    KRP1 = KRANK_[0] + 1
    dcopy((KRANK_, 0), _W, ([MDW + 1], 0), (WS_, oWS+N2), ([1], 0))
    for J in range(1, KRANK_[0] + 1):
        W_[oW+J+J*s1W] = 1.0/W_[oW+J+J*s1W]
    if KRANK_[0] > 1:
        for I in range(1, KRM1 + 1):
            for J in range(I + 1, KRANK_[0] + 1):
                W_[oW+I+J*s1W] = -(ddot(([J - I], 0), (W_, oW+I+I*s1W), _MDW, (W_, oW+I+J*s1W), ([1], 0))*W_[oW+J+J*s1W])
    for I in range(1, KRANK_[0] + 1):
        for J in range(I, KRANK_[0] + 1):
            W_[oW+I+J*s1W] = ddot(([KRANK_[0] + 1 - J], 0), (W_, oW+I+J*s1W), _MDW, (W_, oW+J+J*s1W), _MDW)
    if KRANK_[0] < N:
        for J in range(1, KRANK_[0] + 1):
            dcopy(([J], 0), (W_, oW+J*s1W+1), ([1], 0), (W_, oW+J+s1W), _MDW)
        for I in range(KRP1, N + 1):
            dcopy(([I], 0), ([0.0], 0), ([0], 0), (W_, oW+I+s1W), _MDW)
        N3 = N2 + KRP1
        for I in range(1, KRANK_[0] + 1):
            L = N1 + I
            K = N2 + I
            RB = WS_[oWS+L-1]*WS_[oWS+K-1]
            if RB < 0.0:
                RB = 1.0/RB
                dcopy(_N, ([0.0], 0), ([0], 0), (WS_, oWS+N3), ([1], 0))
                L = N1 + I
                K = N3 + I
                WS_[oWS+K-1] = WS_[oWS+L-1]
                for J in range(KRP1, N + 1):
                    WS_[oWS+N3 + J-1] = W_[oW+I+J*s1W]
                for J in range(1, N + 1):
                    WS_[oWS+J] = RB*(ddot(([J - I], 0), (W_, oW+J+I*s1W), _MDW, (WS_, oWS+N3 + I-1), ([1], 0)) + ddot(([N - J + 1], 0), (W_, oW+J+J*s1W), ([1], 0), (WS_, oWS+N3 + J-1), ([1], 0)))
                L = N3 + I
                GAM = 0.5*RB*ddot(([N - I + 1], 0), (WS_, oWS+L-1), ([1], 0), (WS_, oWS+I), ([1], 0))
                daxpy(([N - I + 1], 0), ([GAM], 0), (WS_, oWS+L-1), ([1], 0), (WS_, oWS+I), ([1], 0))
                for J in range(I, N + 1):
                    _r1 = range(1, I)
                    for L in _r1:
                        W_[oW+J+L*s1W] = W_[oW+J+L*s1W] + WS_[oWS+N3 + J-1]*WS_[oWS+L]
                    else: L = _r1.start + len(_r1)*_r1.step
                    _r2 = range(I, J + 1)
                    for L in _r2:
                        W_[oW+J+L*s1W] = W_[oW+J+L*s1W] + WS_[oWS+J]*WS_[oWS+N3 + L-1] + WS_[oWS+L]*WS_[oWS+N3 + J-1]
                    else: L = _r2.start + len(_r2)*_r2.step
        for I in range(1, N + 1):
            dcopy(([I], 0), (W_, oW+I+s1W), _MDW, (W_, oW+I*s1W+1), ([1], 0))
    for I in range(MINMAN, 0, -1):
        K = IP_[oIP+I]
        if I != K:
            dswap(([1], 0), (W_, oW+I+I*s1W), ([1], 0), (W_, oW+K+K*s1W), ([1], 0))
            dswap(([I - 1], 0), (W_, oW+I*s1W+1), ([1], 0), (W_, oW+K*s1W+1), ([1], 0))
            dswap(([K - I - 1], 0), (W_, oW+I+(I + 1)*s1W), _MDW, (W_, oW+I+K*s1W+1), ([1], 0))
            dswap(([N - K], 0), (W_, oW+I+(K + 1)*s1W), _MDW, (W_, oW+K+(K + 1)*s1W), _MDW)
    for J in range(1, N + 1):
        dscal(([J], 0), ([FAC], 0), (W_, oW+J*s1W+1), ([1], 0))
        dcopy(([J], 0), (W_, oW+J*s1W+1), ([1], 0), (W_, oW+J+s1W), _MDW)
    IP_[oIP+1] = KRANK_[0]
    IP_[oIP+2] = N + max(M, N) + (MG + 2)*(N + 7)
    return
