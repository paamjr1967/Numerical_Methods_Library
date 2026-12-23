from .._rt import _pow, sqrt
from .d1mach import d1mach
from .dcscal import dcscal
from .ddot import ddot
from .xermsg import xermsg

def dorthr(_A, _N, _M, _NRDA, _IFLAG, _IRANK, _ISCALE, _DIAG, _KPIVOT, _SCALES, _ROWS, _RS):
    """Subsidiary to DBVSUP and DSUDS"""
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    NRDA = _NRDA[0][_NRDA[1]]
    IFLAG_, oIFLAG = _IFLAG
    IRANK_, oIRANK = _IRANK
    ISCALE = _ISCALE[0][_ISCALE[1]]
    ANORM_ = [0.0]
    DUM_ = [0.0]
    J = JROW = K = KP = L = MK = 0
    ACC = AKK = AS = ASAVE = DIAGK = RSS = SAD = SIG = SIGMA = SRURO = URO = 0.0
    A_, oA_ = _A
    s1A = NRDA
    oA = oA_ - s1A - 1
    DIAG_, oDIAG_ = _DIAG
    oDIAG = oDIAG_ - 1
    KPIVOT_, oKPIVOT_ = _KPIVOT
    oKPIVOT = oKPIVOT_ - 1
    SCALES_, oSCALES_ = _SCALES
    oSCALES = oSCALES_ - 1
    ROWS_, oROWS_ = _ROWS
    oROWS = oROWS_ - 1
    RS_, oRS_ = _RS
    oRS = oRS_ - 1
    URO = d1mach(([4], 0))
    if not (M >= N and N >= 1 and NRDA >= N):
        IFLAG_[oIFLAG] = 2
        xermsg((['SLATEC'], 0), (['DORTHR'], 0), (['INVALID INPUT PARAMETERS.'], 0), ([2], 0), ([1], 0))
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
        ROWS_[oROWS+J] = ddot(_M, (A_, oA+J+s1A), _NRDA, (A_, oA+J+s1A), _NRDA)
        RS_[oRS+J] = ROWS_[oROWS+J]
        ANORM_[0] = ANORM_[0] + ROWS_[oROWS+J]
    dcscal(_A, _NRDA, _N, _M, _SCALES, (DUM_, 0), _ROWS, _RS, (ANORM_, 0), _SCALES, _ISCALE, ([1], 0))
    ANORM_[0] = sqrt(ANORM_[0])
    for K in range(1, N + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                MK = M - K + 1
                if K != N:
                    KP = K + 1
                    for J in range(K, N + 1):
                        if not ROWS_[oROWS+J] >= SRURO*RS_[oRS+J]:
                            ROWS_[oROWS+J] = ddot(([MK], 0), (A_, oA+J+K*s1A), _NRDA, (A_, oA+J+K*s1A), _NRDA)
                            RS_[oRS+J] = ROWS_[oROWS+J]
                        if J != K:
                            if SIGMA >= 0.99*ROWS_[oROWS+J]:
                                continue
                        SIGMA = ROWS_[oROWS+J]
                        JROW = J
                    if JROW == K:
                        _p1 = 80
                        continue
                    L = KPIVOT_[oKPIVOT+K]
                    KPIVOT_[oKPIVOT+K] = KPIVOT_[oKPIVOT+JROW]
                    KPIVOT_[oKPIVOT+JROW] = L
                    ROWS_[oROWS+JROW] = ROWS_[oROWS+K]
                    ROWS_[oROWS+K] = SIGMA
                    RSS = RS_[oRS+K]
                    RS_[oRS+K] = RS_[oRS+JROW]
                    RS_[oRS+JROW] = RSS
                    _r2 = range(1, M + 1)
                    for L in _r2:
                        ASAVE = A_[oA+K+L*s1A]
                        A_[oA+K+L*s1A] = A_[oA+JROW+L*s1A]
                        A_[oA+JROW+L*s1A] = ASAVE
                    else: L = _r2.start + len(_r2)*_r2.step
                _p1 = 80
            if _p1 == 80:
                SIG = ddot(([MK], 0), (A_, oA+K+K*s1A), _NRDA, (A_, oA+K+K*s1A), _NRDA)
                DIAGK = sqrt(SIG)
                if not DIAGK > ACC*ANORM_[0]:
                    IFLAG_[oIFLAG] = 3
                    IRANK_[oIRANK] = K - 1
                    xermsg((['SLATEC'], 0), (['DORTHR'], 0), (['RANK OF MATRIX IS LESS THAN THE NUMBER OF ROWS.'], 0), ([1], 0), ([1], 0))
                    return
                AKK = A_[oA+K+K*s1A]
                if AKK > 0.0:
                    DIAGK = -DIAGK
                DIAG_[oDIAG+K] = DIAGK
                A_[oA+K+K*s1A] = AKK - DIAGK
                if K != N:
                    SAD = DIAGK*AKK - SIG
                    for J in range(KP, N + 1):
                        AS = ddot(([MK], 0), (A_, oA+K+K*s1A), _NRDA, (A_, oA+J+K*s1A), _NRDA)/SAD
                        _r3 = range(K, M + 1)
                        for L in _r3:
                            A_[oA+J+L*s1A] = A_[oA+J+L*s1A] + AS*A_[oA+K+L*s1A]
                        else: L = _r3.start + len(_r3)*_r3.step
                        ROWS_[oROWS+J] = ROWS_[oROWS+J] - A_[oA+J+K*s1A]**2
            break
    return
