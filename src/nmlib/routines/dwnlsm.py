from .._rt import sqrt
from .d1mach import d1mach
from .dasum import dasum
from .daxpy import daxpy
from .dcopy import dcopy
from .dh12 import dh12
from .dnrm2 import dnrm2
from .drotm import drotm
from .drotmg import drotmg
from .dscal import dscal
from .dswap import dswap
from .dwnlit import dwnlit
from .idamax import idamax
from .xermsg import xermsg

DRELPR_ = [0.0]
FIRST_ = [True]

def dwnlsm(_W, _MDW, _MME, _MA, _N, _L, _PRGOPT, _X, _RNORM, _MODE, _IPIVOT, _ITYPE, _WD, _H, _SCALE, _Z, _TEMP, _D):
    """Subsidiary to DWNNLS"""
    MDW = _MDW[0][_MDW[1]]
    MME = _MME[0][_MME[1]]
    MA = _MA[0][_MA[1]]
    N = _N[0][_N[1]]
    L = _L[0][_L[1]]
    RNORM_, oRNORM = _RNORM
    MODE_, oMODE = _MODE
    DONE_ = [False]
    ALAMDA = ALPHA = ALSQ = AMAX = BLOWUP = BNORM = EANORM = FAC = SM = T = TAU = WMAX = 0.0
    Z2 = ZZ = 0.0
    I = IMAX = ISOL = ITEMP = ITER = ITMAX = IWMAX = J = JCON = JP = KEY = KRANK = 0
    L1 = LAST = LINK = M = ME = NEXT = NIV = NLINK = NOPT = NSOLN = NTIMES = 0
    FEASBL = HITCON = POS = False
    W_, oW_ = _W
    s1W = MDW
    oW = oW_ - s1W - 1
    PRGOPT_, oPRGOPT_ = _PRGOPT
    oPRGOPT = oPRGOPT_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    IPIVOT_, oIPIVOT_ = _IPIVOT
    oIPIVOT = oIPIVOT_ - 1
    ITYPE_, oITYPE_ = _ITYPE
    oITYPE = oITYPE_ - 1
    WD_, oWD_ = _WD
    oWD = oWD_ - 1
    H_, oH_ = _H
    oH = oH_ - 1
    SCALE_, oSCALE_ = _SCALE
    oSCALE = oSCALE_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    TEMP_, oTEMP_ = _TEMP
    oTEMP = oTEMP_ - 1
    D_, oD_ = _D
    oD = oD_ - 1
    DOPE = [0.0, 0.0, 0.0]
    SPARAM = [0.0]*5
    IDOPE = [0, 0, 0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                DRELPR_[0] = d1mach(([4], 0))
            FIRST_[0] = False
            TAU = sqrt(DRELPR_[0])
            M = MA + MME
            ME = MME
            MODE_[oMODE] = 2
            FAC = 0.0001
            BLOWUP = TAU
            dcopy(_N, ([1.0], 0), ([0], 0), _D, ([1], 0))
            NOPT = 1000
            NLINK = 100000
            NTIMES = 0
            LAST = 1
            LINK = int(PRGOPT_[oPRGOPT+1])
            if LINK <= 0 or LINK > NLINK:
                xermsg((['SLATEC'], 0), (['DWNLSM'], 0), (['IN DWNNLS, THE OPTION VECTOR IS UNDEFINED'], 0), ([3], 0), ([1], 0))
                return
            while True:
                if LINK > 1:
                    NTIMES = NTIMES + 1
                    if NTIMES > NOPT:
                        xermsg((['SLATEC'], 0), (['DWNLSM'], 0), (['IN DWNNLS, THE LINKS IN THE OPTION VECTOR ARE CYCLING.'], 0), ([3], 0), ([1], 0))
                        return
                    KEY = int(PRGOPT_[oPRGOPT+LAST+1])
                    if KEY == 6 and PRGOPT_[oPRGOPT+LAST+2] != 0.0:
                        _r2 = range(1, N + 1)
                        for J in _r2:
                            T = dnrm2(([M], 0), (W_, oW+J*s1W+1), ([1], 0))
                            if T != 0.0:
                                T = 1.0/T
                            D_[oD+J] = T
                        else: J = _r2.start + len(_r2)*_r2.step
                    if KEY == 7:
                        dcopy(_N, (PRGOPT_, oPRGOPT+LAST+2), ([1], 0), _D, ([1], 0))
                    if KEY == 8:
                        TAU = max(DRELPR_[0], PRGOPT_[oPRGOPT+LAST+2])
                    if KEY == 9:
                        BLOWUP = max(DRELPR_[0], PRGOPT_[oPRGOPT+LAST+2])
                    NEXT = int(PRGOPT_[oPRGOPT+LINK])
                    if NEXT <= 0 or NEXT > NLINK:
                        xermsg((['SLATEC'], 0), (['DWNLSM'], 0), (['IN DWNNLS, THE OPTION VECTOR IS UNDEFINED'], 0), ([3], 0), ([1], 0))
                        return
                    LAST = LINK
                    LINK = NEXT
                    continue
                break
            _r3 = range(1, N + 1)
            for J in _r3:
                dscal(([M], 0), (D_, oD+J), (W_, oW+J*s1W+1), ([1], 0))
            else: J = _r3.start + len(_r3)*_r3.step
            DONE_[0] = False
            ITER = 0
            ITMAX = 3*(N - L)
            MODE_[oMODE] = 0
            NSOLN = L
            L1 = min(M, L)
            _r4 = range(1, N + 1)
            for J in _r4:
                WD_[oWD+J] = dasum(([M], 0), (W_, oW+J*s1W+1), ([1], 0))
            else: J = _r4.start + len(_r4)*_r4.step
            IMAX = idamax(_N, _WD, ([1], 0))
            EANORM = WD_[oWD+IMAX]
            BNORM = dasum(([M], 0), (W_, oW+(N + 1)*s1W+1), ([1], 0))
            ALAMDA = EANORM/(DRELPR_[0]*FAC)
            ALAMDA = min(ALAMDA, sqrt(d1mach(([2], 0))))
            ALSQ = ALAMDA*ALAMDA
            _r5 = range(1, M + 1)
            for I in _r5:
                if I <= ME:
                    T = ALSQ
                    ITEMP = 0
                else:
                    T = 1.0
                    ITEMP = 1
                SCALE_[oSCALE+I] = T
                ITYPE_[oITYPE+I] = ITEMP
            else: I = _r5.start + len(_r5)*_r5.step
            dcopy(_N, ([0.0], 0), ([0], 0), _X, ([1], 0))
            _r6 = range(1, N + 1)
            for I in _r6:
                IPIVOT_[oIPIVOT+I] = I
            else: I = _r6.start + len(_r6)*_r6.step
            dcopy(_L, ([0.0], 0), ([0], 0), _WD, ([1], 0))
            IDOPE[0] = ME
            IDOPE[1] = NSOLN
            IDOPE[2] = L1
            DOPE[0] = ALSQ
            DOPE[1] = EANORM
            DOPE[2] = TAU
            dwnlit(_W, _MDW, ([M], 0), _N, _L, _IPIVOT, _ITYPE, _H, _SCALE, _RNORM, (IDOPE, 0), (DOPE, 0), (DONE_, 0))
            ME = IDOPE[0]
            KRANK = IDOPE[1]
            NIV = IDOPE[2]
            while True:
                if not DONE_[0]:
                    ISOL = L + 1
                    if NSOLN >= ISOL:
                        dcopy(([NIV], 0), (W_, oW+(N + 1)*s1W+1), ([1], 0), _TEMP, ([1], 0))
                        _r7 = range(NSOLN, ISOL - 1, -1)
                        for J in _r7:
                            if J > KRANK:
                                I = NIV - NSOLN + J
                            else:
                                I = J
                            if J > KRANK and J <= L:
                                Z_[oZ+J] = 0.0
                            else:
                                Z_[oZ+J] = TEMP_[oTEMP+I]/W_[oW+I+J*s1W]
                                daxpy(([I - 1], 0), ([-Z_[oZ+J]], 0), (W_, oW+J*s1W+1), ([1], 0), _TEMP, ([1], 0))
                        else: J = _r7.start + len(_r7)*_r7.step
                    ITER = ITER + 1
                    if ITER > ITMAX:
                        MODE_[oMODE] = 1
                        DONE_[0] = True
                    ALPHA = 2.0
                    HITCON = False
                    _r8 = range(L + 1, NSOLN + 1)
                    for J in _r8:
                        ZZ = Z_[oZ+J]
                        if ZZ <= 0.0:
                            T = X_[oX+J]/(X_[oX+J] - ZZ)
                            if T < ALPHA:
                                ALPHA = T
                                JCON = J
                            HITCON = True
                    else: J = _r8.start + len(_r8)*_r8.step
                    if HITCON:
                        _r9 = range(L + 1, NSOLN + 1)
                        for J in _r9:
                            X_[oX+J] = X_[oX+J] + ALPHA*(Z_[oZ+J] - X_[oX+J])
                        else: J = _r9.start + len(_r9)*_r9.step
                        FEASBL = False
                        while True:
                            _p10 = 0
                            while True:
                                if _p10 == 0:
                                    _r11 = range(1, M + 1)
                                    for I in _r11:
                                        T = W_[oW+I+JCON*s1W]
                                        dcopy(([N - JCON], 0), (W_, oW+I+(JCON + 1)*s1W), _MDW, (W_, oW+I+JCON*s1W), _MDW)
                                        W_[oW+I+N*s1W] = T
                                    else: I = _r11.start + len(_r11)*_r11.step
                                    ITEMP = IPIVOT_[oIPIVOT+JCON]
                                    _r12 = range(JCON, N)
                                    for I in _r12:
                                        IPIVOT_[oIPIVOT+I] = IPIVOT_[oIPIVOT+I+1]
                                    else: I = _r12.start + len(_r12)*_r12.step
                                    IPIVOT_[oIPIVOT+N] = ITEMP
                                    dcopy(([N - JCON], 0), (X_, oX+JCON+1), ([1], 0), (X_, oX+JCON), ([1], 0))
                                    X_[oX+N] = 0.0
                                    NSOLN = NSOLN - 1
                                    NIV = NIV - 1
                                    I = KRANK + JCON - L
                                    _r13 = range(JCON, NSOLN + 1)
                                    for J in _r13:
                                        if ITYPE_[oITYPE+I] == 0 and ITYPE_[oITYPE+I+1] == 0:
                                            if W_[oW+I+J*s1W+1] != 0.0:
                                                drotmg((SCALE_, oSCALE+I), (SCALE_, oSCALE+I+1), (W_, oW+I+J*s1W), (W_, oW+I+J*s1W+1), (SPARAM, 0))
                                                W_[oW+I+J*s1W+1] = 0.0
                                                drotm(([N + 1 - J], 0), (W_, oW+I+(J + 1)*s1W), _MDW, (W_, oW+I+(J + 1)*s1W+1), _MDW, (SPARAM, 0))
                                        elif ITYPE_[oITYPE+I] == 1 and ITYPE_[oITYPE+I+1] == 1:
                                            if W_[oW+I+J*s1W+1] != 0.0:
                                                drotmg((SCALE_, oSCALE+I), (SCALE_, oSCALE+I+1), (W_, oW+I+J*s1W), (W_, oW+I+J*s1W+1), (SPARAM, 0))
                                                W_[oW+I+J*s1W+1] = 0.0
                                                drotm(([N + 1 - J], 0), (W_, oW+I+(J + 1)*s1W), _MDW, (W_, oW+I+(J + 1)*s1W+1), _MDW, (SPARAM, 0))
                                        elif ITYPE_[oITYPE+I] == 1 and ITYPE_[oITYPE+I+1] == 0:
                                            dswap(([N + 1], 0), (W_, oW+I+s1W), _MDW, (W_, oW+I+s1W+1), _MDW)
                                            dswap(([1], 0), (SCALE_, oSCALE+I), ([1], 0), (SCALE_, oSCALE+I+1), ([1], 0))
                                            ITEMP = ITYPE_[oITYPE+I+1]
                                            ITYPE_[oITYPE+I+1] = ITYPE_[oITYPE+I]
                                            ITYPE_[oITYPE+I] = ITEMP
                                            if W_[oW+I+J*s1W+1] != 0.0:
                                                drotmg((SCALE_, oSCALE+I), (SCALE_, oSCALE+I+1), (W_, oW+I+J*s1W), (W_, oW+I+J*s1W+1), (SPARAM, 0))
                                                W_[oW+I+J*s1W+1] = 0.0
                                                drotm(([N + 1 - J], 0), (W_, oW+I+(J + 1)*s1W), _MDW, (W_, oW+I+(J + 1)*s1W+1), _MDW, (SPARAM, 0))
                                        elif ITYPE_[oITYPE+I] == 0 and ITYPE_[oITYPE+I+1] == 1:
                                            if SCALE_[oSCALE+I]*W_[oW+I+J*s1W]**2/ALSQ > (TAU*EANORM)**2:
                                                if W_[oW+I+J*s1W+1] != 0.0:
                                                    drotmg((SCALE_, oSCALE+I), (SCALE_, oSCALE+I+1), (W_, oW+I+J*s1W), (W_, oW+I+J*s1W+1), (SPARAM, 0))
                                                    W_[oW+I+J*s1W+1] = 0.0
                                                    drotm(([N + 1 - J], 0), (W_, oW+I+(J + 1)*s1W), _MDW, (W_, oW+I+(J + 1)*s1W+1), _MDW, (SPARAM, 0))
                                            else:
                                                dswap(([N + 1], 0), (W_, oW+I+s1W), _MDW, (W_, oW+I+s1W+1), _MDW)
                                                dswap(([1], 0), (SCALE_, oSCALE+I), ([1], 0), (SCALE_, oSCALE+I+1), ([1], 0))
                                                ITEMP = ITYPE_[oITYPE+I+1]
                                                ITYPE_[oITYPE+I+1] = ITYPE_[oITYPE+I]
                                                ITYPE_[oITYPE+I] = ITEMP
                                                W_[oW+I+J*s1W+1] = 0.0
                                        I = I + 1
                                    else: J = _r13.start + len(_r13)*_r13.step
                                    _r14 = range(L + 1, NSOLN + 1)
                                    for JCON in _r14:
                                        if X_[oX+JCON] <= 0.0:
                                            _p10 = 250
                                            _j = 250
                                            break
                                    else: JCON = _r14.start + len(_r14)*_r14.step
                                    if _j:
                                        _j = 0; continue
                                    FEASBL = True
                                    _p10 = 250
                                if _p10 == 250:
                                    if not FEASBL:
                                        _j = 200
                                        break
                                break
                            if _j:
                                _j = 0; continue
                            break
                    else:
                        dcopy(([NSOLN], 0), _Z, ([1], 0), _X, ([1], 0))
                        if NSOLN < N:
                            dcopy(([N - NSOLN], 0), ([0.0], 0), ([0], 0), (X_, oX+NSOLN+1), ([1], 0))
                        I = NIV + 1
                        while True:
                            if I <= ME:
                                if ITYPE_[oITYPE+I] == 0:
                                    I = I + 1
                                else:
                                    dswap(([N + 1], 0), (W_, oW+I+s1W), _MDW, (W_, oW+ME+s1W), _MDW)
                                    dswap(([1], 0), (SCALE_, oSCALE+I), ([1], 0), (SCALE_, oSCALE+ME), ([1], 0))
                                    ITEMP = ITYPE_[oITYPE+I]
                                    ITYPE_[oITYPE+I] = ITYPE_[oITYPE+ME]
                                    ITYPE_[oITYPE+ME] = ITEMP
                                    ME = ME - 1
                                continue
                            break
                        _r15 = range(NSOLN + 1, N + 1)
                        for J in _r15:
                            SM = 0.0
                            _r16 = range(NSOLN + 1, M + 1)
                            for I in _r16:
                                SM = SM + SCALE_[oSCALE+I]*W_[oW+I+J*s1W]*W_[oW+I+(N + 1)*s1W]
                            else: I = _r16.start + len(_r16)*_r16.step
                            WD_[oWD+J] = SM
                        else: J = _r15.start + len(_r15)*_r15.step
                        while True:
                            WMAX = 0.0
                            IWMAX = NSOLN + 1
                            _r17 = range(NSOLN + 1, N + 1)
                            for J in _r17:
                                if WD_[oWD+J] > WMAX:
                                    WMAX = WD_[oWD+J]
                                    IWMAX = J
                            else: J = _r17.start + len(_r17)*_r17.step
                            if WMAX <= 0.0:
                                _p1 = 330
                                _j = 330
                                break
                            WD_[oWD+IWMAX] = 0.0
                            NSOLN = NSOLN + 1
                            NIV = NIV + 1
                            if NSOLN != IWMAX:
                                dswap(([M], 0), (W_, oW+NSOLN*s1W+1), ([1], 0), (W_, oW+IWMAX*s1W+1), ([1], 0))
                                WD_[oWD+IWMAX] = WD_[oWD+NSOLN]
                                WD_[oWD+NSOLN] = 0.0
                                ITEMP = IPIVOT_[oIPIVOT+NSOLN]
                                IPIVOT_[oIPIVOT+NSOLN] = IPIVOT_[oIPIVOT+IWMAX]
                                IPIVOT_[oIPIVOT+IWMAX] = ITEMP
                            _r18 = range(M, NIV, -1)
                            for J in _r18:
                                JP = J - 1
                                if J == ME + 1:
                                    IMAX = ME
                                    AMAX = SCALE_[oSCALE+ME]*W_[oW+ME+NSOLN*s1W]**2
                                    _r19 = range(J - 1, NIV - 1, -1)
                                    for JP in _r19:
                                        T = SCALE_[oSCALE+JP]*W_[oW+JP+NSOLN*s1W]**2
                                        if T > AMAX:
                                            IMAX = JP
                                            AMAX = T
                                    else: JP = _r19.start + len(_r19)*_r19.step
                                    JP = IMAX
                                if W_[oW+J+NSOLN*s1W] != 0.0:
                                    drotmg((SCALE_, oSCALE+JP), (SCALE_, oSCALE+J), (W_, oW+JP+NSOLN*s1W), (W_, oW+J+NSOLN*s1W), (SPARAM, 0))
                                    W_[oW+J+NSOLN*s1W] = 0.0
                                    drotm(([N + 1 - NSOLN], 0), (W_, oW+JP+(NSOLN + 1)*s1W), _MDW, (W_, oW+J+(NSOLN + 1)*s1W), _MDW, (SPARAM, 0))
                            else: J = _r18.start + len(_r18)*_r18.step
                            if W_[oW+NIV+NSOLN*s1W] != 0.0:
                                ISOL = NIV
                                Z2 = W_[oW+ISOL+(N + 1)*s1W]/W_[oW+ISOL+NSOLN*s1W]
                                Z_[oZ+NSOLN] = Z2
                                POS = Z2 > 0.0
                                if Z2*EANORM >= BNORM and POS:
                                    POS = not BLOWUP*Z2*EANORM >= BNORM
                            elif NIV <= ME and W_[oW+ME+NSOLN*s1W+1] != 0.0:
                                ISOL = ME + 1
                                if POS:
                                    dswap(([N + 1], 0), (W_, oW+ME+s1W+1), _MDW, (W_, oW+NIV+s1W), _MDW)
                                    dswap(([1], 0), (SCALE_, oSCALE+ME+1), ([1], 0), (SCALE_, oSCALE+NIV), ([1], 0))
                                    ITEMP = ITYPE_[oITYPE+ME+1]
                                    ITYPE_[oITYPE+ME+1] = ITYPE_[oITYPE+NIV]
                                    ITYPE_[oITYPE+NIV] = ITEMP
                                    ME = ME + 1
                            else:
                                POS = False
                            if not POS:
                                NSOLN = NSOLN - 1
                                NIV = NIV - 1
                            if not (POS or DONE_[0]):
                                continue
                            break
                        if _j: break
                    continue
                break
            if _j:
                _j = 0; continue
            _p1 = 330
        if _p1 == 330:
            ISOL = 1
            if NSOLN >= ISOL:
                dcopy(([NIV], 0), (W_, oW+(N + 1)*s1W+1), ([1], 0), _TEMP, ([1], 0))
                _r20 = range(NSOLN, ISOL - 1, -1)
                for J in _r20:
                    if J > KRANK:
                        I = NIV - NSOLN + J
                    else:
                        I = J
                    if J > KRANK and J <= L:
                        Z_[oZ+J] = 0.0
                    else:
                        Z_[oZ+J] = TEMP_[oTEMP+I]/W_[oW+I+J*s1W]
                        daxpy(([I - 1], 0), ([-Z_[oZ+J]], 0), (W_, oW+J*s1W+1), ([1], 0), _TEMP, ([1], 0))
                else: J = _r20.start + len(_r20)*_r20.step
            dcopy(([NSOLN], 0), _Z, ([1], 0), _X, ([1], 0))
            if KRANK < L:
                _r21 = range(1, KRANK + 1)
                for I in _r21:
                    dh12(([2], 0), ([I], 0), ([KRANK + 1], 0), _L, (W_, oW+I+s1W), _MDW, (H_, oH+I), _X, ([1], 0), ([1], 0), ([1], 0))
                else: I = _r21.start + len(_r21)*_r21.step
            if NSOLN < N:
                dcopy(([N - NSOLN], 0), ([0.0], 0), ([0], 0), (X_, oX+NSOLN+1), ([1], 0))
            _r22 = range(1, N + 1)
            for I in _r22:
                J = I
                while True:
                    if IPIVOT_[oIPIVOT+J] != I:
                        J = J + 1
                        continue
                    break
                IPIVOT_[oIPIVOT+J] = IPIVOT_[oIPIVOT+I]
                IPIVOT_[oIPIVOT+I] = J
                dswap(([1], 0), (X_, oX+J), ([1], 0), (X_, oX+I), ([1], 0))
            else: I = _r22.start + len(_r22)*_r22.step
            _r23 = range(1, N + 1)
            for J in _r23:
                X_[oX+J] = X_[oX+J]*D_[oD+J]
            else: J = _r23.start + len(_r23)*_r23.step
            _r24 = range(NSOLN + 1, M + 1)
            for I in _r24:
                T = W_[oW+I+(N + 1)*s1W]
                if I <= ME:
                    T = T/ALAMDA
                T = SCALE_[oSCALE+I]*T*T
                RNORM_[oRNORM] = RNORM_[oRNORM] + T
            else: I = _r24.start + len(_r24)*_r24.step
            RNORM_[oRNORM] = sqrt(RNORM_[oRNORM])
            return
        break
