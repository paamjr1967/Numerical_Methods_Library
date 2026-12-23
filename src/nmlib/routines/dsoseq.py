from .._rt import _io, sqrt
from .d1mach import d1mach
from .dsossl import dsossl
from .i1mach import i1mach

def dsoseq(_FNC, _N, _S, _RTOLX, _ATOLX, _TOLF, _IFLAG, _MXIT, _NCJS, _NSRRC, _NSRI, _IPRINT, _FMAX, _C, _NC, _B, _P, _TEMP, _X, _Y, _FAC, _IS):
    """Subsidiary to DSOS"""
    N = _N[0][_N[1]]
    RTOLX = _RTOLX[0][_RTOLX[1]]
    ATOLX = _ATOLX[0][_ATOLX[1]]
    TOLF = _TOLF[0][_TOLF[1]]
    IFLAG_, oIFLAG = _IFLAG
    MXIT_, oMXIT = _MXIT
    NCJS = _NCJS[0][_NCJS[1]]
    NSRRC = _NSRRC[0][_NSRRC[1]]
    NSRI = _NSRI[0][_NSRI[1]]
    IPRINT = _IPRINT[0][_IPRINT[1]]
    FMAX_, oFMAX = _FMAX
    NC = _NC[0][_NC[1]]
    K_ = [0]
    IC = ICR = ISJ = ISV = IT = ITEM = ITRY = J = JK = JS = KD = KJ = 0
    KK = KM1 = KN = KSV = L = LOUN = LS = M = MIT = MM = NP1 = 0
    CSV = F = FACT = FDIF = FMIN = FMXS = FN1 = FN2 = FP = H = HX = PMAX = 0.0
    RE = SRURO = TEST = URO = XNORM = YJ = YN1 = YN2 = YN3 = YNORM = YNS = ZERO = 0.0
    S_, oS_ = _S
    oS = oS_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    P_, oP_ = _P
    oP = oP_ - 1
    TEMP_, oTEMP_ = _TEMP
    oTEMP = oTEMP_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    FAC_, oFAC_ = _FAC
    oFAC = oFAC_ - 1
    IS_, oIS_ = _IS
    oIS = oIS_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            URO = d1mach(([4], 0))
            LOUN = i1mach(([2], 0))
            ZERO = d1mach(([1], 0))
            RE = max(RTOLX, URO)
            SRURO = sqrt(URO)
            IFLAG_[oIFLAG] = 0
            NP1 = N + 1
            ICR = 0
            IC = 0
            ITRY = NCJS
            YN1 = 0.0
            YN2 = 0.0
            YN3 = 0.0
            YNS = 0.0
            MIT = 0
            FN1 = 0.0
            FN2 = 0.0
            FMXS = 0.0
            for K_[0] in range(1, N + 1):
                IS_[oIS+K_[0]] = K_[0]
                X_[oX+K_[0]] = S_[oS+K_[0]]
                TEMP_[oTEMP+K_[0]] = X_[oX+K_[0]]
            _r2 = range(1, MXIT_[oMXIT] + 1)
            for M in _r2:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        for K_[0] in range(1, N + 1):
                            FAC_[oFAC+K_[0]] = SRURO
                        while True:
                            _p4 = 0
                            while True:
                                if _p4 == 0:
                                    KN = 1
                                    FMAX_[oFMAX] = 0.0
                                    for K_[0] in range(1, N + 1):
                                        _p5 = 0
                                        while True:
                                            if _p5 == 0:
                                                KM1 = K_[0] - 1
                                                if KM1 != 0:
                                                    dsossl((K_, 0), _N, ([KM1], 0), _Y, _C, _B, ([KN], 0))
                                                    for J in range(1, KM1 + 1):
                                                        JS = IS_[oIS+J]
                                                        X_[oX+JS] = TEMP_[oTEMP+JS] + Y_[oY+J]
                                                F = _FNC(_X, (K_, 0))
                                                FMAX_[oFMAX] = max(FMAX_[oFMAX], abs(F))
                                                if not ITRY < NCJS:
                                                    IT = 0
                                                    for J in range(K_[0], N + 1):
                                                        ITEM = IS_[oIS+J]
                                                        HX = X_[oX+ITEM]
                                                        H = FAC_[oFAC+ITEM]*HX
                                                        if abs(H) <= ZERO:
                                                            H = FAC_[oFAC+ITEM]
                                                        X_[oX+ITEM] = HX + H
                                                        if KM1 != 0:
                                                            Y_[oY+J] = H
                                                            dsossl((K_, 0), _N, ([J], 0), _Y, _C, _B, ([KN], 0))
                                                            for L in range(1, KM1 + 1):
                                                                LS = IS_[oIS+L]
                                                                X_[oX+LS] = TEMP_[oTEMP+LS] + Y_[oY+L]
                                                        FP = _FNC(_X, (K_, 0))
                                                        X_[oX+ITEM] = HX
                                                        FDIF = FP - F
                                                        if not abs(FDIF) > URO*abs(F):
                                                            FDIF = 0.0
                                                            IT = IT + 1
                                                        P_[oP+J] = FDIF/H
                                                    if not IT <= N - K_[0]:
                                                        for J in range(K_[0], N + 1):
                                                            ISJ = IS_[oIS+J]
                                                            FACT = 100.0*FAC_[oFAC+ISJ]
                                                            if FACT > 10000000000.0:
                                                                _p1 = 390
                                                                _j = 390
                                                                break
                                                            FAC_[oFAC+ISJ] = FACT
                                                        if _j: break
                                                        _p4 = 180
                                                        _j = 180
                                                        break
                                                    if K_[0] == N:
                                                        _p5 = 160
                                                        continue
                                                    PMAX = 0.0
                                                    for J in range(K_[0], N + 1):
                                                        TEST = abs(P_[oP+J])
                                                        if not TEST <= PMAX:
                                                            PMAX = TEST
                                                            ISV = J
                                                    if PMAX == 0.0:
                                                        _p1 = 390
                                                        _j = 390
                                                        break
                                                    PMAX = P_[oP+ISV]
                                                    KK = KN
                                                    for J in range(K_[0], N + 1):
                                                        if J != ISV:
                                                            C_[oC+KK] = -(P_[oP+J]/PMAX)
                                                        KK = KK + 1
                                                    P_[oP+K_[0]] = PMAX
                                                    if ISV == K_[0]:
                                                        _p5 = 160
                                                        continue
                                                    KSV = IS_[oIS+K_[0]]
                                                    IS_[oIS+K_[0]] = IS_[oIS+ISV]
                                                    IS_[oIS+ISV] = KSV
                                                    KD = ISV - K_[0]
                                                    KJ = K_[0]
                                                    for J in range(1, K_[0] + 1):
                                                        CSV = C_[oC+KJ]
                                                        JK = KJ + KD
                                                        C_[oC+KJ] = C_[oC+JK]
                                                        C_[oC+JK] = CSV
                                                        KJ = KJ + N - J
                                                _p5 = 160
                                            if _p5 == 160:
                                                KN = KN + NP1 - K_[0]
                                                B_[oB+K_[0]] = -(F/P_[oP+K_[0]])
                                            break
                                        if _j: break
                                    if _j in (180,):
                                        _j = 0; continue
                                    if _j: break
                                    _p3 = 190
                                    _j = 190
                                    break
                                if _p4 == 180:
                                    _j = 30
                                    break
                                break
                            if _j in (30,):
                                _j = 0; continue
                            if _j: break
                            break
                        if _j in (190,):
                            _j = 0; continue
                        if _j: break
                        _p3 = 190
                    if _p3 == 190:
                        KN = KN - 1
                        Y_[oY+N] = B_[oB+N]
                        if N > 1:
                            dsossl(_N, _N, _N, _Y, _C, _B, ([KN], 0))
                        XNORM = 0.0
                        YNORM = 0.0
                        for J in range(1, N + 1):
                            YJ = Y_[oY+J]
                            YNORM = max(YNORM, abs(YJ))
                            JS = IS_[oIS+J]
                            X_[oX+JS] = TEMP_[oTEMP+JS] + YJ
                            XNORM = max(XNORM, abs(X_[oX+JS]))
                        if IPRINT == -1:
                            MM = M - 1
                            _io.write(LOUN, "'0RESIDUAL NORM =', D9.2, / 1X,                                   'SOLUTION ITERATE (', I3, ')', /                                  (1X, 5D26.14)", [FMAX_[oFMAX], MM, *[_x for J_i in range(1, N + 1) for _x in [X_[oX+J_i]]]])
                        for J in range(1, N + 1):
                            JS = IS_[oIS+J]
                            if abs(Y_[oY+J]) > RE*abs(X_[oX+JS]) + ATOLX:
                                _p3 = 240
                                _j = 240
                                break
                        if _j:
                            _j = 0; continue
                        if FMAX_[oFMAX] <= FMXS:
                            IFLAG_[oIFLAG] = 1
                        _p3 = 240
                    if _p3 == 240:
                        if FMAX_[oFMAX] <= TOLF:
                            IFLAG_[oIFLAG] = IFLAG_[oIFLAG] + 2
                        if IFLAG_[oIFLAG] > 0:
                            _p1 = 410
                            _j = 410
                            break
                        if not M > 1:
                            FMIN = FMAX_[oFMAX]
                        else:
                            _p6 = 0
                            while True:
                                if _p6 == 0:
                                    if not FMAX_[oFMAX] >= FMIN:
                                        MIT = M + 1
                                        YN1 = YNORM
                                        YN2 = YNS
                                        FN1 = FMXS
                                        FMIN = FMAX_[oFMAX]
                                        for J in range(1, N + 1):
                                            S_[oS+J] = X_[oX+J]
                                        IC = 0
                                    if not YNORM > SRURO*XNORM:
                                        if FMAX_[oFMAX] < 0.2*FMXS or FMAX_[oFMAX] > 5.0*FMXS:
                                            _p6 = 290
                                            continue
                                        if YNORM < 0.2*YNS or YNORM > 5.0*YNS:
                                            _p6 = 290
                                            continue
                                        ICR = ICR + 1
                                        if ICR >= NSRRC:
                                            IFLAG_[oIFLAG] = 4
                                            FMAX_[oFMAX] = FMIN
                                            MXIT_[oMXIT] = M
                                            return
                                        IC = 0
                                        _p6 = 320
                                        continue
                                    _p6 = 290
                                if _p6 == 290:
                                    ICR = 0
                                    if not (YNORM > 2.0*YNS or FMAX_[oFMAX] > 2.0*FMXS):
                                        IC = 0
                                    else:
                                        IC = IC + 1
                                        if IC < NSRI:
                                            _p6 = 320
                                            continue
                                        IFLAG_[oIFLAG] = 7
                                        _p1 = 410
                                        _j = 410
                                        break
                                    _p6 = 320
                                if _p6 == 320:
                                    pass
                                break
                            if _j: break
                        ITRY = ITRY - 1
                        if ITRY != 0:
                            if 20.0*YNORM > XNORM:
                                _p3 = 340
                                continue
                            if YNORM > 2.0*YNS:
                                _p3 = 340
                                continue
                            if FMAX_[oFMAX] < 2.0*FMXS:
                                _p3 = 350
                                continue
                        _p3 = 340
                    if _p3 == 340:
                        ITRY = NCJS
                        _p3 = 350
                    if _p3 == 350:
                        for J in range(1, N + 1):
                            TEMP_[oTEMP+J] = X_[oX+J]
                        if M == MIT:
                            FN2 = FMAX_[oFMAX]
                            YN3 = YNORM
                        FMXS = FMAX_[oFMAX]
                        YNS = YNORM
                    break
                if _j: break
            else: M = _r2.start + len(_r2)*_r2.step
            if _j:
                _j = 0; continue
            M = MXIT_[oMXIT]
            IFLAG_[oIFLAG] = 5
            if YN1 > 10.0*YN2 or YN3 > 10.0*YN1:
                IFLAG_[oIFLAG] = 6
            if FN1 > 5.0*FMIN or FN2 > 5.0*FMIN:
                IFLAG_[oIFLAG] = 6
            if FMAX_[oFMAX] > 5.0*FMIN:
                IFLAG_[oIFLAG] = 6
            _p1 = 410
            continue
        if _p1 == 390:
            IFLAG_[oIFLAG] = 8
            for J in range(1, N + 1):
                S_[oS+J] = TEMP_[oTEMP+J]
            MXIT_[oMXIT] = M
            return
        if _p1 == 410:
            for J in range(1, N + 1):
                S_[oS+J] = X_[oX+J]
            MXIT_[oMXIT] = M
            return
        break
