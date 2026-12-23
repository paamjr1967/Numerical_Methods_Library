from .._rt import _pow, sqrt
from .cscale import cscale
from .r1mach import r1mach
from .sdot import sdot
from .xermsg import xermsg

def orthol(_A, _M, _N, _NRDA, _IFLAG, _IRANK, _ISCALE, _DIAG, _KPIVOT, _SCALES, _COLS, _CS):
    """Subsidiary to BVSUP"""
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    NRDA = _NRDA[0][_NRDA[1]]
    IFLAG_, oIFLAG = _IFLAG
    IRANK_, oIRANK = _IRANK
    ISCALE = _ISCALE[0][_ISCALE[1]]
    ANORM_ = [0.0]
    DUM_ = [0.0]
    URO = ACC = SRURO = SIGMA = CSS = SC = ASAVE = SIG = DIAGK = AKK = SAD = AS = 0.0
    J = K = MK = KP = JCOL = L = 0
    A_, oA_ = _A
    s1A = NRDA
    oA = oA_ - s1A - 1
    DIAG_, oDIAG_ = _DIAG
    oDIAG = oDIAG_ - 1
    KPIVOT_, oKPIVOT_ = _KPIVOT
    oKPIVOT = oKPIVOT_ - 1
    SCALES_, oSCALES_ = _SCALES
    oSCALES = oSCALES_ - 1
    COLS_, oCOLS_ = _COLS
    oCOLS = oCOLS_ - 1
    CS_, oCS_ = _CS
    oCS = oCS_ - 1
    URO = r1mach(([3], 0))
    if not (M >= N and N >= 1 and NRDA >= M):
        IFLAG_[oIFLAG] = 2
        xermsg((['SLATEC'], 0), (['ORTHOL'], 0), (['INVALID INPUT PARAMETERS.'], 0), ([2], 0), ([1], 0))
        return
    ACC = 10.0*URO
    if IFLAG_[oIFLAG] < 0:
        ACC = max(ACC, _pow(10.0, IFLAG_[oIFLAG]))
    SRURO = sqrt(URO)
    IFLAG_[oIFLAG] = 1
    IRANK_[oIRANK] = N
    ANORM_[0] = 0.0
    for J in range(1, N + 1):
        KPIVOT_[oKPIVOT+J] = J
        COLS_[oCOLS+J] = sdot(_M, (A_, oA+J*s1A+1), ([1], 0), (A_, oA+J*s1A+1), ([1], 0))
        CS_[oCS+J] = COLS_[oCOLS+J]
        ANORM_[0] = ANORM_[0] + COLS_[oCOLS+J]
    cscale(_A, _NRDA, _M, _N, _COLS, _CS, (DUM_, 0), (DUM_, 0), (ANORM_, 0), _SCALES, _ISCALE, ([0], 0))
    ANORM_[0] = sqrt(ANORM_[0])
    for K in range(1, N + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                MK = M - K + 1
                if K != N:
                    KP = K + 1
                    for J in range(K, N + 1):
                        if not COLS_[oCOLS+J] >= SRURO*CS_[oCS+J]:
                            COLS_[oCOLS+J] = sdot(([MK], 0), (A_, oA+K+J*s1A), ([1], 0), (A_, oA+K+J*s1A), ([1], 0))
                            CS_[oCS+J] = COLS_[oCOLS+J]
                        if J != K:
                            if SIGMA >= 0.99*COLS_[oCOLS+J]:
                                continue
                        SIGMA = COLS_[oCOLS+J]
                        JCOL = J
                    if JCOL == K:
                        _p1 = 25
                        continue
                    L = KPIVOT_[oKPIVOT+K]
                    KPIVOT_[oKPIVOT+K] = KPIVOT_[oKPIVOT+JCOL]
                    KPIVOT_[oKPIVOT+JCOL] = L
                    COLS_[oCOLS+JCOL] = COLS_[oCOLS+K]
                    COLS_[oCOLS+K] = SIGMA
                    CSS = CS_[oCS+K]
                    CS_[oCS+K] = CS_[oCS+JCOL]
                    CS_[oCS+JCOL] = CSS
                    SC = SCALES_[oSCALES+K]
                    SCALES_[oSCALES+K] = SCALES_[oSCALES+JCOL]
                    SCALES_[oSCALES+JCOL] = SC
                    _r2 = range(1, M + 1)
                    for L in _r2:
                        ASAVE = A_[oA+L+K*s1A]
                        A_[oA+L+K*s1A] = A_[oA+L+JCOL*s1A]
                        A_[oA+L+JCOL*s1A] = ASAVE
                    else: L = _r2.start + len(_r2)*_r2.step
                _p1 = 25
            if _p1 == 25:
                SIG = sdot(([MK], 0), (A_, oA+K+K*s1A), ([1], 0), (A_, oA+K+K*s1A), ([1], 0))
                DIAGK = sqrt(SIG)
                if not DIAGK > ACC*ANORM_[0]:
                    IFLAG_[oIFLAG] = 3
                    IRANK_[oIRANK] = K - 1
                    xermsg((['SLATEC'], 0), (['ORTHOL'], 0), (['RANK OF MATRIX IS LESS THAN THE NUMBER OF COLUMNS.'], 0), ([1], 0), ([1], 0))
                    return
                AKK = A_[oA+K+K*s1A]
                if AKK > 0.0:
                    DIAGK = -DIAGK
                DIAG_[oDIAG+K] = DIAGK
                A_[oA+K+K*s1A] = AKK - DIAGK
                if K != N:
                    SAD = DIAGK*AKK - SIG
                    for J in range(KP, N + 1):
                        AS = sdot(([MK], 0), (A_, oA+K+K*s1A), ([1], 0), (A_, oA+K+J*s1A), ([1], 0))/SAD
                        _r3 = range(K, M + 1)
                        for L in _r3:
                            A_[oA+L+J*s1A] = A_[oA+L+J*s1A] + AS*A_[oA+L+K*s1A]
                        else: L = _r3.start + len(_r3)*_r3.step
                        COLS_[oCOLS+J] = COLS_[oCOLS+J] - A_[oA+K+J*s1A]**2
            break
    return
