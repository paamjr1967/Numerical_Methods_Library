from .._rt import sqrt
from .j4save import j4save
from .ohtror import ohtror
from .orthol import orthol
from .r1mach import r1mach
from .sdot import sdot
from .sdsdot import sdsdot
from .xermax import xermax
from .xermsg import xermsg
from .xgetf import xgetf
from .xsetf import xsetf

def lssods(_A, _X, _B, _M, _N, _NRDA, _IFLAG, _IRANK, _ISCALE, _Q, _DIAG, _KPIVOT, _ITER, _RESNRM, _XNORM, _Z, _R, _DIV, _TD, _SCALES):
    """Subsidiary to BVSUP"""
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    NRDA = _NRDA[0][_NRDA[1]]
    IFLAG_, oIFLAG = _IFLAG
    IRANK_, oIRANK = _IRANK
    ISCALE = _ISCALE[0][_ISCALE[1]]
    ITER_, oITER = _ITER
    RESNRM_, oRESNRM = _RESNRM
    XNORM_, oXNORM = _XNORM
    NFATAL_ = [0]
    URO = ACC = GAMMA = GAM = ZNORM = ZNRM0 = 0.0
    MAXMES = NFAT = J = K = IRM = IRP = ITERP = IT = MJ = L = KP = NMIR = 0
    MMIR = 0
    A_, oA_ = _A
    s1A = NRDA
    oA = oA_ - s1A - 1
    X_, oX_ = _X
    oX = oX_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    Q_, oQ_ = _Q
    s1Q = NRDA
    oQ = oQ_ - s1Q - 1
    DIAG_, oDIAG_ = _DIAG
    oDIAG = oDIAG_ - 1
    KPIVOT_, oKPIVOT_ = _KPIVOT
    oKPIVOT = oKPIVOT_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    R_, oR_ = _R
    oR = oR_ - 1
    DIV_, oDIV_ = _DIV
    oDIV = oDIV_ - 1
    TD_, oTD_ = _TD
    oTD = oTD_ - 1
    SCALES_, oSCALES_ = _SCALES
    oSCALES = oSCALES_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            URO = r1mach(([3], 0))
            if N < 1 or M < N or NRDA < M:
                IFLAG_[oIFLAG] = 2
                xermsg((['SLATEC'], 0), (['LSSODS'], 0), (['INVALID INPUT PARAMETERS.'], 0), ([2], 0), ([1], 0))
                return
            if ITER_[oITER] < 0:
                IFLAG_[oIFLAG] = 2
                xermsg((['SLATEC'], 0), (['LSSODS'], 0), (['INVALID INPUT PARAMETERS.'], 0), ([2], 0), ([1], 0))
                return
            if not IFLAG_[oIFLAG] <= 0:
                if IFLAG_[oIFLAG] == 1:
                    _p1 = 15
                    continue
                IFLAG_[oIFLAG] = 2
                xermsg((['SLATEC'], 0), (['LSSODS'], 0), (['INVALID INPUT PARAMETERS.'], 0), ([2], 0), ([1], 0))
                return
            xgetf((NFATAL_, 0))
            MAXMES = j4save(([4], 0), ([0], 0), ([False], 0))
            if IFLAG_[oIFLAG] != 0:
                NFAT = -1
                if NFATAL_[0] == 0:
                    NFAT = 0
                xsetf(([NFAT], 0))
                xermax(([1], 0))
            for J in range(1, N + 1):
                _r2 = range(1, M + 1)
                for K in _r2:
                    Q_[oQ+K+J*s1Q] = A_[oA+K+J*s1A]
                else: K = _r2.start + len(_r2)*_r2.step
            orthol(_Q, _M, _N, _NRDA, _IFLAG, _IRANK, _ISCALE, _DIAG, _KPIVOT, _SCALES, _Z, _TD)
            xsetf((NFATAL_, 0))
            xermax(([MAXMES], 0))
            if IRANK_[oIRANK] != N:
                if IRANK_[oIRANK] != 0:
                    ohtror(_Q, _N, _NRDA, _DIAG, _IRANK, _DIV, _TD)
                return
            _r3 = range(1, N + 1)
            for K in _r3:
                DIV_[oDIV+K] = DIAG_[oDIAG+K]
            else: K = _r3.start + len(_r3)*_r3.step
            _p1 = 15
        if _p1 == 15:
            IRM = IRANK_[oIRANK] - 1
            IRP = IRANK_[oIRANK] + 1
            ITERP = min(ITER_[oITER] + 1, 11)
            ACC = 10.0*URO
            _r4 = range(1, N + 1)
            for K in _r4:
                X_[oX+K] = 0.0
            else: K = _r4.start + len(_r4)*_r4.step
            if not IRANK_[oIRANK] > 0:
                ITER_[oITER] = 0
                XNORM_[oXNORM] = 0.0
                RESNRM_[oRESNRM] = sqrt(sdot(_M, (B_, oB+1), ([1], 0), (B_, oB+1), ([1], 0)))
                return
            _r5 = range(1, M + 1)
            for K in _r5:
                R_[oR+K] = B_[oB+K]
            else: K = _r5.start + len(_r5)*_r5.step
            for IT in range(1, ITERP + 1):
                _p6 = 0
                while True:
                    if _p6 == 0:
                        ITER_[oITER] = IT - 1
                        for J in range(1, IRANK_[oIRANK] + 1):
                            MJ = M - J + 1
                            GAMMA = sdot(([MJ], 0), (Q_, oQ+J+J*s1Q), ([1], 0), (R_, oR+J), ([1], 0))/(DIAG_[oDIAG+J]*Q_[oQ+J+J*s1Q])
                            _r7 = range(J, M + 1)
                            for K in _r7:
                                R_[oR+K] = R_[oR+K] + GAMMA*Q_[oQ+K+J*s1Q]
                            else: K = _r7.start + len(_r7)*_r7.step
                        Z_[oZ+IRANK_[oIRANK]] = R_[oR+IRANK_[oIRANK]]/DIV_[oDIV+IRANK_[oIRANK]]
                        if IRM != 0:
                            _r8 = range(1, IRM + 1)
                            for L in _r8:
                                K = IRANK_[oIRANK] - L
                                KP = K + 1
                                Z_[oZ+K] = (R_[oR+K] - sdot(([L], 0), (Q_, oQ+K+KP*s1Q), _NRDA, (Z_, oZ+KP), ([1], 0)))/DIV_[oDIV+K]
                            else: L = _r8.start + len(_r8)*_r8.step
                        if IRANK_[oIRANK] != N:
                            NMIR = N - IRANK_[oIRANK]
                            _r9 = range(IRP, N + 1)
                            for K in _r9:
                                Z_[oZ+K] = 0.0
                            else: K = _r9.start + len(_r9)*_r9.step
                            _r10 = range(1, IRANK_[oIRANK] + 1)
                            for K in _r10:
                                GAM = (TD_[oTD+K]*Z_[oZ+K] + sdot(([NMIR], 0), (Q_, oQ+K+IRP*s1Q), _NRDA, (Z_, oZ+IRP), ([1], 0)))/(TD_[oTD+K]*DIV_[oDIV+K])
                                Z_[oZ+K] = Z_[oZ+K] + GAM*TD_[oTD+K]
                                for J in range(IRP, N + 1):
                                    Z_[oZ+J] = Z_[oZ+J] + GAM*Q_[oQ+K+J*s1Q]
                            else: K = _r10.start + len(_r10)*_r10.step
                        _r11 = range(1, N + 1)
                        for K in _r11:
                            Z_[oZ+K] = Z_[oZ+K]*SCALES_[oSCALES+K]
                            L = KPIVOT_[oKPIVOT+K]
                            X_[oX+L] = X_[oX+L] + Z_[oZ+K]
                        else: K = _r11.start + len(_r11)*_r11.step
                        ZNORM = sqrt(sdot(_N, (Z_, oZ+1), ([1], 0), (Z_, oZ+1), ([1], 0)))
                        if IT == 1:
                            XNORM_[oXNORM] = ZNORM
                        if not ITERP > 1:
                            MMIR = M - IRANK_[oIRANK]
                            if MMIR == 0:
                                RESNRM_[oRESNRM] = 0.0
                                return
                            RESNRM_[oRESNRM] = sqrt(sdot(([MMIR], 0), (R_, oR+IRP), ([1], 0), (R_, oR+IRP), ([1], 0)))
                            return
                        _r12 = range(1, M + 1)
                        for K in _r12:
                            R_[oR+K] = -sdsdot(_N, ([-B_[oB+K]], 0), (A_, oA+K+s1A), _NRDA, (X_, oX+1), ([1], 0))
                        else: K = _r12.start + len(_r12)*_r12.step
                        RESNRM_[oRESNRM] = sqrt(sdot(_M, (R_, oR+1), ([1], 0), (R_, oR+1), ([1], 0)))
                        if IT != 1:
                            if ZNORM <= ACC*XNORM_[oXNORM]:
                                return
                            if ZNORM <= 0.25*ZNRM0:
                                _p6 = 100
                                continue
                            if IT == 2:
                                IFLAG_[oIFLAG] = 5
                                xermsg((['SLATEC'], 0), (['LSSODS'], 0), (['PROBLEM IS VERY ILL-CONDITIONED.  ITERATIVE ' + 'IMPROVEMENT IS INEFFECTIVE.'], 0), ([8], 0), ([1], 0))
                                return
                            IFLAG_[oIFLAG] = 4
                            xermsg((['SLATEC'], 0), (['LSSODS'], 0), (['PROBLEM MAY BE ILL-CONDITIONED.  MAXIMAL MACHINE ACCURACY ' + 'IS NOT ACHIEVABLE.'], 0), ([3], 0), ([1], 0))
                            return
                        _p6 = 100
                    if _p6 == 100:
                        ZNRM0 = ZNORM
                    break
            IFLAG_[oIFLAG] = 6
            xermsg((['SLATEC'], 0), (['LSSODS'], 0), (['CONVERGENCE HAS NOT BEEN OBTAINED WITH ALLOWABLE ' + 'NUMBER OF ITERATIVE IMPROVEMENT STEPS.'], 0), ([8], 0), ([1], 0))
            return
        break
