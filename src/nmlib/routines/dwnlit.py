from .._rt import sqrt
from .dcopy import dcopy
from .dh12 import dh12
from .drotm import drotm
from .drotmg import drotmg
from .dscal import dscal
from .dswap import dswap
from .dwnlt1 import dwnlt1
from .dwnlt2 import dwnlt2
from .dwnlt3 import dwnlt3
from .idamax import idamax

def dwnlit(_W, _MDW, _M, _N, _L, _IPIVOT, _ITYPE, _H, _SCALE, _RNORM, _IDOPE, _DOPE, _DONE):
    """Subsidiary to DWNNLS"""
    MDW = _MDW[0][_MDW[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    L = _L[0][_L[1]]
    RNORM_, oRNORM = _RNORM
    DONE_, oDONE = _DONE
    HBAR_ = [0.0]
    IMAX_ = [0]
    RECALC_ = [False]
    ALSQ = AMAX = EANORM = FACTOR = RN = T = TAU = 0.0
    I = I1 = IR = J = J1 = JJ = JP = KRANK = L1 = LB = LEND = ME = 0
    MEND = NIV = NSOLN = 0
    INDEP = False
    W_, oW_ = _W
    s1W = MDW
    oW = oW_ - s1W - 1
    IPIVOT_, oIPIVOT_ = _IPIVOT
    oIPIVOT = oIPIVOT_ - 1
    ITYPE_, oITYPE_ = _ITYPE
    oITYPE = oITYPE_ - 1
    H_, oH_ = _H
    oH = oH_ - 1
    SCALE_, oSCALE_ = _SCALE
    oSCALE = oSCALE_ - 1
    IDOPE_, oIDOPE_ = _IDOPE
    oIDOPE = oIDOPE_ - 1
    DOPE_, oDOPE_ = _DOPE
    oDOPE = oDOPE_ - 1
    SPARAM = [0.0]*5
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            ME = IDOPE_[oIDOPE+1]
            NSOLN = IDOPE_[oIDOPE+2]
            L1 = IDOPE_[oIDOPE+3]
            ALSQ = DOPE_[oDOPE+1]
            EANORM = DOPE_[oDOPE+2]
            TAU = DOPE_[oDOPE+3]
            LB = min(M - 1, L)
            RECALC_[0] = True
            RNORM_[oRNORM] = 0.0
            KRANK = 0
            FACTOR = 1.0
            LEND = L
            for I in range(1, LB + 1):
                IR = I
                MEND = M
                dwnlt1(([I], 0), ([LEND], 0), _M, ([IR], 0), _MDW, (RECALC_, 0), (IMAX_, 0), (HBAR_, 0), _H, _SCALE, _W)
                dwnlt3(([I], 0), (IMAX_, 0), _M, _MDW, _IPIVOT, _H, _W)
                while True:
                    if dwnlt2(([ME], 0), ([MEND], 0), ([IR], 0), ([FACTOR], 0), ([TAU], 0), _SCALE, (W_, oW+I*s1W+1)):
                        for J in range(M, I, -1):
                            JP = J - 1
                            if J == ME + 1:
                                IMAX_[0] = ME
                                AMAX = SCALE_[oSCALE+ME]*W_[oW+ME+I*s1W]**2
                                _r2 = range(J - 1, I - 1, -1)
                                for JP in _r2:
                                    T = SCALE_[oSCALE+JP]*W_[oW+JP+I*s1W]**2
                                    if T > AMAX:
                                        IMAX_[0] = JP
                                        AMAX = T
                                else: JP = _r2.start + len(_r2)*_r2.step
                                JP = IMAX_[0]
                            if W_[oW+J+I*s1W] != 0.0:
                                drotmg((SCALE_, oSCALE+JP), (SCALE_, oSCALE+J), (W_, oW+JP+I*s1W), (W_, oW+J+I*s1W), (SPARAM, 0))
                                W_[oW+J+I*s1W] = 0.0
                                drotm(([N + 1 - I], 0), (W_, oW+JP+(I + 1)*s1W), _MDW, (W_, oW+J+(I + 1)*s1W), _MDW, (SPARAM, 0))
                    elif LEND > I:
                        dwnlt3(([I], 0), ([LEND], 0), _M, _MDW, _IPIVOT, _H, _W)
                        LEND = LEND - 1
                        IMAX_[0] = idamax(([LEND - I + 1], 0), (H_, oH+I), ([1], 0)) + I - 1
                        HBAR_[0] = H_[oH+IMAX_[0]]
                        continue
                    else:
                        KRANK = I - 1
                        _p1 = 190
                        _j = 190
                        break
                    break
                if _j: break
            if _j:
                _j = 0; continue
            KRANK = L1
            _p1 = 190
        if _p1 == 190:
            if KRANK < ME:
                FACTOR = ALSQ
                for I in range(KRANK + 1, ME + 1):
                    dcopy(_L, ([0.0], 0), ([0], 0), (W_, oW+I+s1W), _MDW)
                RECALC_[0] = True
                LB = min(L + ME - KRANK, N)
                for I in range(L + 1, LB + 1):
                    IR = KRANK + I - L
                    LEND = N
                    MEND = ME
                    dwnlt1(([I], 0), ([LEND], 0), ([ME], 0), ([IR], 0), _MDW, (RECALC_, 0), (IMAX_, 0), (HBAR_, 0), _H, _SCALE, _W)
                    dwnlt3(([I], 0), (IMAX_, 0), _M, _MDW, _IPIVOT, _H, _W)
                    for J in range(ME, IR, -1):
                        if W_[oW+J+I*s1W] != 0.0:
                            drotmg((SCALE_, oSCALE+J-1), (SCALE_, oSCALE+J), (W_, oW+J+I*s1W-1), (W_, oW+J+I*s1W), (SPARAM, 0))
                            W_[oW+J+I*s1W] = 0.0
                            drotm(([N + 1 - I], 0), (W_, oW+J+(I + 1)*s1W-1), _MDW, (W_, oW+J+(I + 1)*s1W), _MDW, (SPARAM, 0))
                    if not dwnlt2(([ME], 0), ([MEND], 0), ([IR], 0), ([FACTOR], 0), ([TAU], 0), _SCALE, (W_, oW+I*s1W+1)):
                        JJ = IR
                        _r3 = range(JJ, ME + 1)
                        for IR in _r3:
                            dcopy(_N, ([0.0], 0), ([0], 0), (W_, oW+IR+s1W), _MDW)
                            RNORM_[oRNORM] = RNORM_[oRNORM] + SCALE_[oSCALE+IR]*W_[oW+IR+(N + 1)*s1W]/ALSQ*W_[oW+IR+(N + 1)*s1W]
                            W_[oW+IR+(N + 1)*s1W] = 0.0
                            SCALE_[oSCALE+IR] = 1.0
                            ITYPE_[oITYPE+IR] = 1
                        else: IR = _r3.start + len(_r3)*_r3.step
                        ME = JJ - 1
                        _p1 = 280
                        _j = 280
                        break
                if _j:
                    _j = 0; continue
            _p1 = 280
        if _p1 == 280:
            if KRANK < L1:
                RECALC_[0] = True
                FACTOR = ALSQ
                for I in range(KRANK + 1, L1 + 1):
                    IR = ME + 1
                    LEND = L
                    MEND = M
                    dwnlt1(([I], 0), _L, _M, ([IR], 0), _MDW, (RECALC_, 0), (IMAX_, 0), (HBAR_, 0), _H, _SCALE, _W)
                    dwnlt3(([I], 0), (IMAX_, 0), _M, _MDW, _IPIVOT, _H, _W)
                    for J in range(M, IR, -1):
                        if W_[oW+J+I*s1W] != 0.0:
                            drotmg((SCALE_, oSCALE+J-1), (SCALE_, oSCALE+J), (W_, oW+J+I*s1W-1), (W_, oW+J+I*s1W), (SPARAM, 0))
                            W_[oW+J+I*s1W] = 0.0
                            drotm(([N + 1 - I], 0), (W_, oW+J+(I + 1)*s1W-1), _MDW, (W_, oW+J+(I + 1)*s1W), _MDW, (SPARAM, 0))
                    T = SCALE_[oSCALE+IR]*W_[oW+IR+I*s1W]**2
                    INDEP = T > (TAU*EANORM)**2
                    if INDEP:
                        RN = 0.0
                        for I1 in range(IR, M + 1):
                            for J1 in range(I + 1, N + 1):
                                RN = max(RN, SCALE_[oSCALE+I1]*W_[oW+I1+J1*s1W]**2)
                        INDEP = T > RN*(TAU*TAU)
                    if not INDEP:
                        _p1 = 360
                        _j = 360
                        break
                    dswap(([N + 1], 0), (W_, oW+KRANK+s1W+1), _MDW, (W_, oW+IR+s1W), _MDW)
                    dswap(([1], 0), (SCALE_, oSCALE+KRANK+1), ([1], 0), (SCALE_, oSCALE+IR), ([1], 0))
                    ITYPE_[oITYPE+IR] = 0
                    T = sqrt(SCALE_[oSCALE+KRANK+1])
                    dscal(([N + 1], 0), ([T], 0), (W_, oW+KRANK+s1W+1), _MDW)
                    SCALE_[oSCALE+KRANK+1] = ALSQ
                    ME = ME + 1
                    KRANK = KRANK + 1
                if _j:
                    _j = 0; continue
            _p1 = 360
        if _p1 == 360:
            if KRANK < L:
                for J in range(KRANK, 0, -1):
                    dh12(([1], 0), ([J], 0), ([KRANK + 1], 0), _L, (W_, oW+J+s1W), _MDW, (H_, oH+J), _W, _MDW, ([1], 0), ([J - 1], 0))
            NIV = KRANK + NSOLN - L
            if L == N:
                DONE_[oDONE] = True
            IDOPE_[oIDOPE+1] = ME
            IDOPE_[oIDOPE+2] = KRANK
            IDOPE_[oIDOPE+3] = NIV
            return
        break
