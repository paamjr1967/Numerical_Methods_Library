from .._rt import _sign, sqrt
from .daxpy import daxpy
from .ddot import ddot
from .dnrm2 import dnrm2
from .dscal import dscal
from .dswap import dswap
from .idamax import idamax
from .iswap import iswap
from .xermsg import xermsg

def du11ls(_A, _MDA, _M, _N, _UB, _DB, _MODE, _NP, _KRANK, _KSURE, _H, _W, _EB, _IC, _IR):
    """Subsidiary to DLLSIA"""
    MDA = _MDA[0][_MDA[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    MODE = _MODE[0][_MODE[1]]
    NP = _NP[0][_NP[1]]
    KRANK_, oKRANK = _KRANK
    KSURE_, oKSURE = _KSURE
    J = I = KK = JP1 = JM1 = KZ = MM = IMIN = L = LM1 = JMAX = KM1 = 0
    IS = KMI = II = NMK = KP1 = IM1 = 0
    RMIN = TT = TN = BB = T = TEMP = SUM = R2 = 0.0
    A_, oA_ = _A
    s1A = MDA
    oA = oA_ - s1A - 1
    UB_, oUB_ = _UB
    oUB = oUB_ - 1
    DB_, oDB_ = _DB
    oDB = oDB_ - 1
    H_, oH_ = _H
    oH = oH_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    EB_, oEB_ = _EB
    oEB = oEB_ - 1
    IC_, oIC_ = _IC
    oIC = oIC_ - 1
    IR_, oIR_ = _IR
    oIR = oIR_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            J = 0
            KRANK_[oKRANK] = N
            _r2 = range(1, N + 1)
            for I in _r2:
                IC_[oIC+I] = I
            else: I = _r2.start + len(_r2)*_r2.step
            _r3 = range(1, M + 1)
            for I in _r3:
                IR_[oIR+I] = I
            else: I = _r3.start + len(_r3)*_r3.step
            _r4 = range(1, N + 1)
            for I in _r4:
                H_[oH+I] = dnrm2(_M, (A_, oA+I*s1A+1), ([1], 0))
                W_[oW+I] = H_[oH+I]
            else: I = _r4.start + len(_r4)*_r4.step
            _r5 = range(1, N + 1)
            for I in _r5:
                EB_[oEB+I] = max(DB_[oDB+I], UB_[oUB+I]*H_[oH+I])
                UB_[oUB+I] = EB_[oEB+I]
                DB_[oDB+I] = 0.0
            else: I = _r5.start + len(_r5)*_r5.step
            I = 1
            while True:
                if not EB_[oEB+I] >= H_[oH+I]:
                    if I == KRANK_[oKRANK]:
                        _p1 = 70
                        _j = 70
                        break
                    I = I + 1
                    continue
                KK = KRANK_[oKRANK]
                KRANK_[oKRANK] = KRANK_[oKRANK] - 1
                if MODE == 0:
                    return
                if not I > NP:
                    xermsg((['SLATEC'], 0), (['DU11LS'], 0), (['FIRST NP COLUMNS ARE LINEARLY DEPENDENT'], 0), ([8], 0), ([0], 0))
                    KRANK_[oKRANK] = I - 1
                    return
                if not I > KRANK_[oKRANK]:
                    dswap(([1], 0), (EB_, oEB+I), ([1], 0), (EB_, oEB+KK), ([1], 0))
                    dswap(([1], 0), (UB_, oUB+I), ([1], 0), (UB_, oUB+KK), ([1], 0))
                    dswap(([1], 0), (W_, oW+I), ([1], 0), (W_, oW+KK), ([1], 0))
                    dswap(([1], 0), (H_, oH+I), ([1], 0), (H_, oH+KK), ([1], 0))
                    iswap(([1], 0), (IC_, oIC+I), ([1], 0), (IC_, oIC+KK), ([1], 0))
                    dswap(_M, (A_, oA+I*s1A+1), ([1], 0), (A_, oA+KK*s1A+1), ([1], 0))
                    continue
                break
            if _j:
                _j = 0; continue
            _p1 = 70
        if _p1 == 70:
            if not KRANK_[oKRANK] > 0:
                KRANK_[oKRANK] = 0
                KSURE_[oKSURE] = 0
                return
            while True:
                _p6 = 0
                while True:
                    if _p6 == 0:
                        J = J + 1
                        JP1 = J + 1
                        JM1 = J - 1
                        KZ = KRANK_[oKRANK]
                        if J <= NP:
                            KZ = J
                        MM = M - J + 1
                        _p6 = 115
                    if _p6 == 115:
                        IMIN = J
                        if H_[oH+J] != 0.0:
                            RMIN = UB_[oUB+J]/H_[oH+J]
                            _r7 = range(J, KZ + 1)
                            for I in _r7:
                                if not UB_[oUB+I] >= H_[oH+I]*RMIN:
                                    RMIN = UB_[oUB+I]/H_[oH+I]
                                    IMIN = I
                            else: I = _r7.start + len(_r7)*_r7.step
                            if RMIN < 1.0:
                                _p6 = 200
                                continue
                            TT = (EB_[oEB+IMIN] + abs(DB_[oDB+IMIN]))/H_[oH+IMIN]
                            if TT >= 1.0:
                                _p6 = 170
                                continue
                            _r8 = range(1, JM1 + 1)
                            for I in _r8:
                                W_[oW+I] = A_[oA+I+IMIN*s1A]
                            else: I = _r8.start + len(_r8)*_r8.step
                            L = JM1
                            while True:
                                W_[oW+L] = W_[oW+L]/A_[oA+L+L*s1A]
                                if L != 1:
                                    LM1 = L - 1
                                    _r9 = range(L, JM1 + 1)
                                    for I in _r9:
                                        W_[oW+LM1] = W_[oW+LM1] - A_[oA+LM1+I*s1A]*W_[oW+I]
                                    else: I = _r9.start + len(_r9)*_r9.step
                                    L = LM1
                                    continue
                                break
                            TT = EB_[oEB+IMIN]
                            _r10 = range(1, JM1 + 1)
                            for I in _r10:
                                TT = TT + abs(W_[oW+I])*EB_[oEB+I]
                            else: I = _r10.start + len(_r10)*_r10.step
                            UB_[oUB+IMIN] = TT
                            if UB_[oUB+IMIN]/H_[oH+IMIN] >= 1.0:
                                _p6 = 170
                                continue
                            _p6 = 200
                            continue
                        _p6 = 170
                    if _p6 == 170:
                        KK = KRANK_[oKRANK]
                        KRANK_[oKRANK] = KRANK_[oKRANK] - 1
                        KZ = KRANK_[oKRANK]
                        if MODE == 0:
                            return
                        if not J > NP:
                            xermsg((['SLATEC'], 0), (['DU11LS'], 0), (['FIRST NP COLUMNS ARE LINEARLY DEPENDENT'], 0), ([8], 0), ([0], 0))
                            KRANK_[oKRANK] = J - 1
                            return
                        if not IMIN > KRANK_[oKRANK]:
                            iswap(([1], 0), (IC_, oIC+IMIN), ([1], 0), (IC_, oIC+KK), ([1], 0))
                            dswap(_M, (A_, oA+IMIN*s1A+1), ([1], 0), (A_, oA+KK*s1A+1), ([1], 0))
                            dswap(([1], 0), (EB_, oEB+IMIN), ([1], 0), (EB_, oEB+KK), ([1], 0))
                            dswap(([1], 0), (UB_, oUB+IMIN), ([1], 0), (UB_, oUB+KK), ([1], 0))
                            dswap(([1], 0), (DB_, oDB+IMIN), ([1], 0), (DB_, oDB+KK), ([1], 0))
                            dswap(([1], 0), (W_, oW+IMIN), ([1], 0), (W_, oW+KK), ([1], 0))
                            dswap(([1], 0), (H_, oH+IMIN), ([1], 0), (H_, oH+KK), ([1], 0))
                        if J > KRANK_[oKRANK]:
                            _p1 = 300
                            _j = 300
                            break
                        _p6 = 115
                        continue
                    if _p6 == 200:
                        if IMIN != J:
                            dswap(([1], 0), (H_, oH+J), ([1], 0), (H_, oH+IMIN), ([1], 0))
                            dswap(_M, (A_, oA+J*s1A+1), ([1], 0), (A_, oA+IMIN*s1A+1), ([1], 0))
                            dswap(([1], 0), (EB_, oEB+J), ([1], 0), (EB_, oEB+IMIN), ([1], 0))
                            dswap(([1], 0), (UB_, oUB+J), ([1], 0), (UB_, oUB+IMIN), ([1], 0))
                            dswap(([1], 0), (DB_, oDB+J), ([1], 0), (DB_, oDB+IMIN), ([1], 0))
                            dswap(([1], 0), (W_, oW+J), ([1], 0), (W_, oW+IMIN), ([1], 0))
                            iswap(([1], 0), (IC_, oIC+J), ([1], 0), (IC_, oIC+IMIN), ([1], 0))
                        JMAX = idamax(([MM], 0), (A_, oA+J+J*s1A), ([1], 0))
                        JMAX = JMAX + J - 1
                        if JMAX != J:
                            dswap(_N, (A_, oA+J+s1A), _MDA, (A_, oA+JMAX+s1A), _MDA)
                            iswap(([1], 0), (IR_, oIR+J), ([1], 0), (IR_, oIR+JMAX), ([1], 0))
                        TN = dnrm2(([MM], 0), (A_, oA+J+J*s1A), ([1], 0))
                        if TN == 0.0:
                            _p6 = 170
                            continue
                        if A_[oA+J+J*s1A] != 0.0:
                            TN = _sign(TN, A_[oA+J+J*s1A])
                        dscal(([MM], 0), ([1.0/TN], 0), (A_, oA+J+J*s1A), ([1], 0))
                        A_[oA+J+J*s1A] = A_[oA+J+J*s1A] + 1.0
                        if J != N:
                            _r11 = range(JP1, N + 1)
                            for I in _r11:
                                BB = -(ddot(([MM], 0), (A_, oA+J+J*s1A), ([1], 0), (A_, oA+J+I*s1A), ([1], 0))/A_[oA+J+J*s1A])
                                daxpy(([MM], 0), ([BB], 0), (A_, oA+J+J*s1A), ([1], 0), (A_, oA+J+I*s1A), ([1], 0))
                                if not I <= NP:
                                    if H_[oH+I] == 0.0:
                                        continue
                                    TT = 1.0 - (abs(A_[oA+J+I*s1A])/H_[oH+I])**2
                                    TT = max(TT, 0.0)
                                    T = TT
                                    TT = 1.0 + 0.05*TT*(H_[oH+I]/W_[oW+I])**2
                                    if TT != 1.0:
                                        H_[oH+I] = H_[oH+I]*sqrt(T)
                                    else:
                                        H_[oH+I] = dnrm2(([M - J], 0), (A_, oA+J+I*s1A+1), ([1], 0))
                                        W_[oW+I] = H_[oH+I]
                            else: I = _r11.start + len(_r11)*_r11.step
                        H_[oH+J] = A_[oA+J+J*s1A]
                        A_[oA+J+J*s1A] = -TN
                        UB_[oUB+J] = UB_[oUB+J]/abs(A_[oA+J+J*s1A])
                        DB_[oDB+J] = (_sign(EB_[oEB+J], DB_[oDB+J]) + DB_[oDB+J])/A_[oA+J+J*s1A]
                        if J != KRANK_[oKRANK]:
                            _r12 = range(JP1, KRANK_[oKRANK] + 1)
                            for I in _r12:
                                UB_[oUB+I] = UB_[oUB+I] + abs(A_[oA+J+I*s1A])*UB_[oUB+J]
                                DB_[oDB+I] = DB_[oDB+I] - A_[oA+J+I*s1A]*DB_[oDB+J]
                            else: I = _r12.start + len(_r12)*_r12.step
                            _j = 110
                            break
                    break
                if _j in (110,):
                    _j = 0; continue
                if _j: break
                break
            if _j:
                _j = 0; continue
            _p1 = 300
        if _p1 == 300:
            KM1 = KRANK_[oKRANK] - 1
            _r13 = range(1, KM1 + 1)
            for I in _r13:
                IS = 0
                KMI = KRANK_[oKRANK] - I
                for II in range(1, KMI + 1):
                    if not UB_[oUB+II] <= UB_[oUB+II+1]:
                        IS = 1
                        TEMP = UB_[oUB+II]
                        UB_[oUB+II] = UB_[oUB+II+1]
                        UB_[oUB+II+1] = TEMP
                if IS == 0:
                    _p1 = 320
                    _j = 320
                    break
            else: I = _r13.start + len(_r13)*_r13.step
            if _j:
                _j = 0; continue
            _p1 = 320
        if _p1 == 320:
            KSURE_[oKSURE] = 0
            SUM = 0.0
            _r14 = range(1, KRANK_[oKRANK] + 1)
            for I in _r14:
                R2 = UB_[oUB+I]*UB_[oUB+I]
                if R2 + SUM >= 1.0:
                    _p1 = 330
                    _j = 330
                    break
                SUM = SUM + R2
                KSURE_[oKSURE] = KSURE_[oKSURE] + 1
            else: I = _r14.start + len(_r14)*_r14.step
            if _j:
                _j = 0; continue
            _p1 = 330
        if _p1 == 330:
            if KRANK_[oKRANK] == N or MODE < 2:
                return
            NMK = N - KRANK_[oKRANK]
            KP1 = KRANK_[oKRANK] + 1
            I = KRANK_[oKRANK]
            while True:
                TN = dnrm2(([NMK], 0), (A_, oA+I+KP1*s1A), _MDA)/A_[oA+I+I*s1A]
                TN = A_[oA+I+I*s1A]*sqrt(1.0 + TN*TN)
                dscal(([NMK], 0), ([1.0/TN], 0), (A_, oA+I+KP1*s1A), _MDA)
                W_[oW+I] = A_[oA+I+I*s1A]/TN + 1.0
                A_[oA+I+I*s1A] = -TN
                if I == 1:
                    return
                IM1 = I - 1
                for II in range(1, IM1 + 1):
                    TT = -(ddot(([NMK], 0), (A_, oA+II+KP1*s1A), _MDA, (A_, oA+I+KP1*s1A), _MDA)/W_[oW+I])
                    TT = TT - A_[oA+II+I*s1A]
                    daxpy(([NMK], 0), ([TT], 0), (A_, oA+I+KP1*s1A), _MDA, (A_, oA+II+KP1*s1A), _MDA)
                    A_[oA+II+I*s1A] = A_[oA+II+I*s1A] + TT*W_[oW+I]
                I = I - 1
                continue
        break
