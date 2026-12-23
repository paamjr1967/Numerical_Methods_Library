from .._rt import _idiv, _imod, _sign, sqrt
from .daxpy import daxpy
from .ddot import ddot
from .dnrm2 import dnrm2
from .drot import drot
from .drotg import drotg
from .dscal import dscal
from .dswap import dswap

def dsvdc(_X, _LDX, _N, _P, _S, _E, _U, _LDU, _V, _LDV, _WORK, _JOB, _INFO):
    """Perform the singular value decomposition of a rectangular matrix."""
    LDX = _LDX[0][_LDX[1]]
    N = _N[0][_N[1]]
    P = _P[0][_P[1]]
    LDU = _LDU[0][_LDU[1]]
    LDV = _LDV[0][_LDV[1]]
    JOB = _JOB[0][_JOB[1]]
    INFO_, oINFO = _INFO
    CS_ = [0.0]
    F_ = [0.0]
    G_ = [0.0]
    SN_ = [0.0]
    T1_ = [0.0]
    I = ITER = J = JOBU = K = KASE = KK = L = LL = LLS = LM1 = LP1 = 0
    LS = LU = M = MAXIT = MM = MM1 = MP1 = NCT = NCTP1 = NCU = NRT = NRTP1 = 0
    T = B = C = EL = EMM1 = SCALE = SHIFT = SL = SM = SMM1 = TEST = ZTEST = 0.0
    WANTU = WANTV = False
    X_, oX_ = _X
    s1X = LDX
    oX = oX_ - s1X - 1
    S_, oS_ = _S
    oS = oS_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    U_, oU_ = _U
    s1U = LDU
    oU = oU_ - s1U - 1
    V_, oV_ = _V
    s1V = LDV
    oV = oV_ - s1V - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    _j = 0
    MAXIT = 30
    WANTU = False
    WANTV = False
    JOBU = _idiv(_imod(JOB, 100), 10)
    NCU = N
    if JOBU > 1:
        NCU = min(N, P)
    if JOBU != 0:
        WANTU = True
    if _imod(JOB, 10) != 0:
        WANTV = True
    INFO_[oINFO] = 0
    NCT = min(N - 1, P)
    NRT = max(0, min(P - 2, N))
    LU = max(NCT, NRT)
    if not LU < 1:
        _r1 = range(1, LU + 1)
        for L in _r1:
            LP1 = L + 1
            if not L > NCT:
                S_[oS+L] = dnrm2(([N - L + 1], 0), (X_, oX+L+L*s1X), ([1], 0))
                if S_[oS+L] != 0.0:
                    if X_[oX+L+L*s1X] != 0.0:
                        S_[oS+L] = _sign(S_[oS+L], X_[oX+L+L*s1X])
                    dscal(([N - L + 1], 0), ([1.0/S_[oS+L]], 0), (X_, oX+L+L*s1X), ([1], 0))
                    X_[oX+L+L*s1X] = 1.0 + X_[oX+L+L*s1X]
                S_[oS+L] = -S_[oS+L]
            if not P < LP1:
                for J in range(LP1, P + 1):
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            if not L > NCT:
                                if S_[oS+L] == 0.0:
                                    _p2 = 30
                                    continue
                                T = -(ddot(([N - L + 1], 0), (X_, oX+L+L*s1X), ([1], 0), (X_, oX+L+J*s1X), ([1], 0))/X_[oX+L+L*s1X])
                                daxpy(([N - L + 1], 0), ([T], 0), (X_, oX+L+L*s1X), ([1], 0), (X_, oX+L+J*s1X), ([1], 0))
                            _p2 = 30
                        if _p2 == 30:
                            E_[oE+J] = X_[oX+L+J*s1X]
                        break
            if not (not WANTU or L > NCT):
                for I in range(L, N + 1):
                    U_[oU+I+L*s1U] = X_[oX+I+L*s1X]
            if not L > NRT:
                E_[oE+L] = dnrm2(([P - L], 0), (E_, oE+LP1), ([1], 0))
                if E_[oE+L] != 0.0:
                    if E_[oE+LP1] != 0.0:
                        E_[oE+L] = _sign(E_[oE+L], E_[oE+LP1])
                    dscal(([P - L], 0), ([1.0/E_[oE+L]], 0), (E_, oE+LP1), ([1], 0))
                    E_[oE+LP1] = 1.0 + E_[oE+LP1]
                E_[oE+L] = -E_[oE+L]
                if not (LP1 > N or E_[oE+L] == 0.0):
                    for I in range(LP1, N + 1):
                        WORK_[oWORK+I] = 0.0
                    for J in range(LP1, P + 1):
                        daxpy(([N - L], 0), (E_, oE+J), (X_, oX+LP1+J*s1X), ([1], 0), (WORK_, oWORK+LP1), ([1], 0))
                    for J in range(LP1, P + 1):
                        daxpy(([N - L], 0), ([-(E_[oE+J]/E_[oE+LP1])], 0), (WORK_, oWORK+LP1), ([1], 0), (X_, oX+LP1+J*s1X), ([1], 0))
                if WANTV:
                    for I in range(LP1, P + 1):
                        V_[oV+I+L*s1V] = E_[oE+I]
        else: L = _r1.start + len(_r1)*_r1.step
    M = min(P, N + 1)
    NCTP1 = NCT + 1
    NRTP1 = NRT + 1
    if NCT < P:
        S_[oS+NCTP1] = X_[oX+NCTP1+NCTP1*s1X]
    if N < M:
        S_[oS+M] = 0.0
    if NRTP1 < M:
        E_[oE+NRTP1] = X_[oX+NRTP1+M*s1X]
    E_[oE+M] = 0.0
    if WANTU:
        if not NCU < NCTP1:
            for J in range(NCTP1, NCU + 1):
                for I in range(1, N + 1):
                    U_[oU+I+J*s1U] = 0.0
                U_[oU+J+J*s1U] = 1.0
        if not NCT < 1:
            for LL in range(1, NCT + 1):
                L = NCT - LL + 1
                if S_[oS+L] != 0.0:
                    LP1 = L + 1
                    if not NCU < LP1:
                        for J in range(LP1, NCU + 1):
                            T = -(ddot(([N - L + 1], 0), (U_, oU+L+L*s1U), ([1], 0), (U_, oU+L+J*s1U), ([1], 0))/U_[oU+L+L*s1U])
                            daxpy(([N - L + 1], 0), ([T], 0), (U_, oU+L+L*s1U), ([1], 0), (U_, oU+L+J*s1U), ([1], 0))
                    dscal(([N - L + 1], 0), ([-1.0], 0), (U_, oU+L+L*s1U), ([1], 0))
                    U_[oU+L+L*s1U] = 1.0 + U_[oU+L+L*s1U]
                    LM1 = L - 1
                    if not LM1 < 1:
                        for I in range(1, LM1 + 1):
                            U_[oU+I+L*s1U] = 0.0
                else:
                    for I in range(1, N + 1):
                        U_[oU+I+L*s1U] = 0.0
                    U_[oU+L+L*s1U] = 1.0
    if WANTV:
        for LL in range(1, P + 1):
            _p3 = 0
            while True:
                if _p3 == 0:
                    L = P - LL + 1
                    LP1 = L + 1
                    if not L > NRT:
                        if E_[oE+L] == 0.0:
                            _p3 = 320
                            continue
                        for J in range(LP1, P + 1):
                            T = -(ddot(([P - L], 0), (V_, oV+LP1+L*s1V), ([1], 0), (V_, oV+LP1+J*s1V), ([1], 0))/V_[oV+LP1+L*s1V])
                            daxpy(([P - L], 0), ([T], 0), (V_, oV+LP1+L*s1V), ([1], 0), (V_, oV+LP1+J*s1V), ([1], 0))
                    _p3 = 320
                if _p3 == 320:
                    for I in range(1, P + 1):
                        V_[oV+I+L*s1V] = 0.0
                    V_[oV+L+L*s1V] = 1.0
                break
    MM = M
    ITER = 0
    while True:
        _p4 = 0
        while True:
            if _p4 == 0:
                if M == 0:
                    return
                if not ITER < MAXIT:
                    INFO_[oINFO] = M
                    return
                for LL in range(1, M + 1):
                    L = M - LL
                    if L == 0:
                        _p4 = 400
                        _j = 400
                        break
                    TEST = abs(S_[oS+L]) + abs(S_[oS+L+1])
                    ZTEST = TEST + abs(E_[oE+L])
                    if ZTEST == TEST:
                        E_[oE+L] = 0.0
                        _p4 = 400
                        _j = 400
                        break
                if _j:
                    _j = 0; continue
                _p4 = 400
            if _p4 == 400:
                if L == M - 1:
                    KASE = 4
                else:
                    _p5 = 0
                    while True:
                        if _p5 == 0:
                            LP1 = L + 1
                            MP1 = M + 1
                            for LLS in range(LP1, MP1 + 1):
                                LS = M - LLS + LP1
                                if LS == L:
                                    _p5 = 440
                                    _j = 440
                                    break
                                TEST = 0.0
                                if LS != M:
                                    TEST = TEST + abs(E_[oE+LS])
                                if LS != L + 1:
                                    TEST = TEST + abs(E_[oE+LS-1])
                                ZTEST = TEST + abs(S_[oS+LS])
                                if ZTEST == TEST:
                                    S_[oS+LS] = 0.0
                                    _p5 = 440
                                    _j = 440
                                    break
                            if _j:
                                _j = 0; continue
                            _p5 = 440
                        if _p5 == 440:
                            if LS == L:
                                KASE = 3
                            else:
                                if LS == M:
                                    KASE = 1
                                    _p5 = 470
                                    continue
                                KASE = 2
                                L = LS
                            _p5 = 470
                        if _p5 == 470:
                            pass
                        break
                L = L + 1
                _t6 = KASE
                if _t6 == 1:
                    _p4 = 490
                    continue
                if _t6 == 2:
                    _p4 = 520
                    continue
                if _t6 == 3:
                    _p4 = 540
                    continue
                if _t6 == 4:
                    _p4 = 570
                    continue
                _p4 = 490
            if _p4 == 490:
                MM1 = M - 1
                F_[0] = E_[oE+M-1]
                E_[oE+M-1] = 0.0
                for KK in range(L, MM1 + 1):
                    K = MM1 - KK + L
                    T1_[0] = S_[oS+K]
                    drotg((T1_, 0), (F_, 0), (CS_, 0), (SN_, 0))
                    S_[oS+K] = T1_[0]
                    if K != L:
                        F_[0] = -(SN_[0]*E_[oE+K-1])
                        E_[oE+K-1] = CS_[0]*E_[oE+K-1]
                    if WANTV:
                        drot(_P, (V_, oV+K*s1V+1), ([1], 0), (V_, oV+M*s1V+1), ([1], 0), (CS_, 0), (SN_, 0))
                _p4 = 610
                continue
            if _p4 == 520:
                F_[0] = E_[oE+L-1]
                E_[oE+L-1] = 0.0
                _r7 = range(L, M + 1)
                for K in _r7:
                    T1_[0] = S_[oS+K]
                    drotg((T1_, 0), (F_, 0), (CS_, 0), (SN_, 0))
                    S_[oS+K] = T1_[0]
                    F_[0] = -(SN_[0]*E_[oE+K])
                    E_[oE+K] = CS_[0]*E_[oE+K]
                    if WANTU:
                        drot(_N, (U_, oU+K*s1U+1), ([1], 0), (U_, oU+(L - 1)*s1U+1), ([1], 0), (CS_, 0), (SN_, 0))
                else: K = _r7.start + len(_r7)*_r7.step
                _p4 = 610
                continue
            if _p4 == 540:
                SCALE = max(abs(S_[oS+M]), abs(S_[oS+M-1]), abs(E_[oE+M-1]), abs(S_[oS+L]), abs(E_[oE+L]))
                SM = S_[oS+M]/SCALE
                SMM1 = S_[oS+M-1]/SCALE
                EMM1 = E_[oE+M-1]/SCALE
                SL = S_[oS+L]/SCALE
                EL = E_[oE+L]/SCALE
                B = ((SMM1 + SM)*(SMM1 - SM) + EMM1*EMM1)/2.0
                C = (SM*EMM1)**2
                SHIFT = 0.0
                if not (B == 0.0 and C == 0.0):
                    SHIFT = sqrt(B*B + C)
                    if B < 0.0:
                        SHIFT = -SHIFT
                    SHIFT = C/(B + SHIFT)
                F_[0] = (SL + SM)*(SL - SM) - SHIFT
                G_[0] = SL*EL
                MM1 = M - 1
                _r8 = range(L, MM1 + 1)
                for K in _r8:
                    drotg((F_, 0), (G_, 0), (CS_, 0), (SN_, 0))
                    if K != L:
                        E_[oE+K-1] = F_[0]
                    F_[0] = CS_[0]*S_[oS+K] + SN_[0]*E_[oE+K]
                    E_[oE+K] = CS_[0]*E_[oE+K] - SN_[0]*S_[oS+K]
                    G_[0] = SN_[0]*S_[oS+K+1]
                    S_[oS+K+1] = CS_[0]*S_[oS+K+1]
                    if WANTV:
                        drot(_P, (V_, oV+K*s1V+1), ([1], 0), (V_, oV+(K + 1)*s1V+1), ([1], 0), (CS_, 0), (SN_, 0))
                    drotg((F_, 0), (G_, 0), (CS_, 0), (SN_, 0))
                    S_[oS+K] = F_[0]
                    F_[0] = CS_[0]*E_[oE+K] + SN_[0]*S_[oS+K+1]
                    S_[oS+K+1] = -(SN_[0]*E_[oE+K]) + CS_[0]*S_[oS+K+1]
                    G_[0] = SN_[0]*E_[oE+K+1]
                    E_[oE+K+1] = CS_[0]*E_[oE+K+1]
                    if WANTU and K < N:
                        drot(_N, (U_, oU+K*s1U+1), ([1], 0), (U_, oU+(K + 1)*s1U+1), ([1], 0), (CS_, 0), (SN_, 0))
                else: K = _r8.start + len(_r8)*_r8.step
                E_[oE+M-1] = F_[0]
                ITER = ITER + 1
                _p4 = 610
                continue
            if _p4 == 570:
                if not S_[oS+L] >= 0.0:
                    S_[oS+L] = -S_[oS+L]
                    if WANTV:
                        dscal(_P, ([-1.0], 0), (V_, oV+L*s1V+1), ([1], 0))
                while True:
                    if L != MM:
                        if S_[oS+L] >= S_[oS+L+1]:
                            _p4 = 600
                            _j = 600
                            break
                        T = S_[oS+L]
                        S_[oS+L] = S_[oS+L+1]
                        S_[oS+L+1] = T
                        if WANTV and L < P:
                            dswap(_P, (V_, oV+L*s1V+1), ([1], 0), (V_, oV+(L + 1)*s1V+1), ([1], 0))
                        if WANTU and L < N:
                            dswap(_N, (U_, oU+L*s1U+1), ([1], 0), (U_, oU+(L + 1)*s1U+1), ([1], 0))
                        L = L + 1
                        continue
                    break
                if _j:
                    _j = 0; continue
                _p4 = 600
            if _p4 == 600:
                ITER = 0
                M = M - 1
                _p4 = 610
            if _p4 == 610:
                _j = 360
                break
            break
        if _j:
            _j = 0; continue
        break
