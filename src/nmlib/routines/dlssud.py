from .._rt import _pow
from .d1mach import d1mach
from .ddot import ddot
from .dohtrl import dohtrl
from .dorthr import dorthr
from .j4save import j4save
from .xermax import xermax
from .xermsg import xermsg
from .xgetf import xgetf
from .xsetf import xsetf

def dlssud(_A, _X, _B, _N, _M, _NRDA, _U, _NRDU, _IFLAG, _MLSO, _IRANK, _ISCALE, _Q, _DIAG, _KPIVOT, _S, _DIV, _TD, _ISFLG, _SCALES):
    """Subsidiary to DBVSUP and DSUDS"""
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    NRDA = _NRDA[0][_NRDA[1]]
    NRDU = _NRDU[0][_NRDU[1]]
    IFLAG_, oIFLAG = _IFLAG
    MLSO = _MLSO[0][_MLSO[1]]
    IRANK_, oIRANK = _IRANK
    ISCALE = _ISCALE[0][_ISCALE[1]]
    ISFLG_, oISFLG = _ISFLG
    NFATAL_ = [0]
    I = IRP = J = JR = K = KP = L = MAXMES = MJ = NFAT = NMIR = NU = 0
    GAM = GAMMA = RES = SS = URO = 0.0
    A_, oA_ = _A
    s1A = NRDA
    oA = oA_ - s1A - 1
    X_, oX_ = _X
    oX = oX_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    U_, oU_ = _U
    s1U = NRDU
    oU = oU_ - s1U - 1
    Q_, oQ_ = _Q
    s1Q = NRDA
    oQ = oQ_ - s1Q - 1
    DIAG_, oDIAG_ = _DIAG
    oDIAG = oDIAG_ - 1
    KPIVOT_, oKPIVOT_ = _KPIVOT
    oKPIVOT = oKPIVOT_ - 1
    S_, oS_ = _S
    oS = oS_ - 1
    DIV_, oDIV_ = _DIV
    oDIV = oDIV_ - 1
    TD_, oTD_ = _TD
    oTD = oTD_ - 1
    SCALES_, oSCALES_ = _SCALES
    oSCALES = oSCALES_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            URO = d1mach(([4], 0))
            if not (N < 1 or M < N or NRDA < N):
                if NRDU != 0 and NRDU < M:
                    _p1 = 70
                    continue
                if not IFLAG_[oIFLAG] > 0:
                    xgetf((NFATAL_, 0))
                    MAXMES = j4save(([4], 0), ([0], 0), ([False], 0))
                    ISFLG_[oISFLG] = -15
                    if IFLAG_[oIFLAG] != 0:
                        ISFLG_[oISFLG] = IFLAG_[oIFLAG]
                        NFAT = -1
                        if NFATAL_[0] == 0:
                            NFAT = 0
                        xsetf(([NFAT], 0))
                        xermax(([1], 0))
                    _r2 = range(1, M + 1)
                    for K in _r2:
                        _r3 = range(1, N + 1)
                        for J in _r3:
                            Q_[oQ+J+K*s1Q] = A_[oA+J+K*s1A]
                        else: J = _r3.start + len(_r3)*_r3.step
                    else: K = _r2.start + len(_r2)*_r2.step
                    dorthr(_Q, _N, _M, _NRDA, _IFLAG, _IRANK, _ISCALE, _DIAG, _KPIVOT, _SCALES, _DIV, _TD)
                    xsetf((NFATAL_, 0))
                    xermax(([MAXMES], 0))
                    if IRANK_[oIRANK] != N:
                        if IRANK_[oIRANK] != 0:
                            dohtrl(_Q, _N, _NRDA, _DIAG, _IRANK, _DIV, _TD)
                        return
                    _r4 = range(1, N + 1)
                    for K in _r4:
                        DIV_[oDIV+K] = DIAG_[oDIAG+K]
                    else: K = _r4.start + len(_r4)*_r4.step
                    _p1 = 80
                    continue
                if IFLAG_[oIFLAG] == 1:
                    _p1 = 80
                    continue
            _p1 = 70
        if _p1 == 70:
            IFLAG_[oIFLAG] = 2
            xermsg((['SLATEC'], 0), (['DLSSUD'], 0), (['INVALID IMPUT PARAMETERS.'], 0), ([2], 0), ([1], 0))
            return
        if _p1 == 80:
            if not IRANK_[oIRANK] > 0:
                _r5 = range(1, M + 1)
                for K in _r5:
                    X_[oX+K] = 0.0
                    if MLSO != 0:
                        U_[oU+K+K*s1U] = 1.0
                        _r6 = range(1, M + 1)
                        for J in _r6:
                            if J != K:
                                U_[oU+J+K*s1U] = 0.0
                        else: J = _r6.start + len(_r6)*_r6.step
                else: K = _r5.start + len(_r5)*_r5.step
                _r7 = range(1, N + 1)
                for K in _r7:
                    if B_[oB+K] > 0.0:
                        IFLAG_[oIFLAG] = 4
                else: K = _r7.start + len(_r7)*_r7.step
                return
            _r8 = range(1, N + 1)
            for K in _r8:
                KP = KPIVOT_[oKPIVOT+K]
                X_[oX+K] = B_[oB+KP]
            else: K = _r8.start + len(_r8)*_r8.step
            _r9 = range(1, N + 1)
            for K in _r9:
                S_[oS+K] = X_[oX+K]
            else: K = _r9.start + len(_r9)*_r9.step
            IRP = IRANK_[oIRANK] + 1
            NU = 1
            if MLSO == 0:
                NU = 0
            if IRANK_[oIRANK] != N:
                NMIR = N - IRANK_[oIRANK]
                SS = ddot(_N, (S_, oS+1), ([1], 0), (S_, oS+1), ([1], 0))
                _r10 = range(1, IRANK_[oIRANK] + 1)
                for L in _r10:
                    K = IRP - L
                    GAM = (TD_[oTD+K]*S_[oS+K] + ddot(([NMIR], 0), (Q_, oQ+IRP+K*s1Q), ([1], 0), (S_, oS+IRP), ([1], 0)))/(TD_[oTD+K]*DIV_[oDIV+K])
                    S_[oS+K] = S_[oS+K] + GAM*TD_[oTD+K]
                    _r11 = range(IRP, N + 1)
                    for J in _r11:
                        S_[oS+J] = S_[oS+J] + GAM*Q_[oQ+J+K*s1Q]
                    else: J = _r11.start + len(_r11)*_r11.step
                else: L = _r10.start + len(_r10)*_r10.step
                RES = ddot(([NMIR], 0), (S_, oS+IRP), ([1], 0), (S_, oS+IRP), ([1], 0))
                if RES <= SS*(10.0*max(_pow(10.0, ISFLG_[oISFLG]), 10.0*URO))**2:
                    _p1 = 180
                    continue
                IFLAG_[oIFLAG] = 4
                NU = 0
            _p1 = 180
        if _p1 == 180:
            S_[oS+1] = S_[oS+1]/DIV_[oDIV+1]
            if not IRANK_[oIRANK] < 2:
                _r12 = range(2, IRANK_[oIRANK] + 1)
                for K in _r12:
                    S_[oS+K] = (S_[oS+K] - ddot(([K - 1], 0), (Q_, oQ+K+s1Q), _NRDA, (S_, oS+1), ([1], 0)))/DIV_[oDIV+K]
                else: K = _r12.start + len(_r12)*_r12.step
            _r13 = range(1, M + 1)
            for K in _r13:
                X_[oX+K] = 0.0
                if K <= IRANK_[oIRANK]:
                    X_[oX+K] = S_[oS+K]
            else: K = _r13.start + len(_r13)*_r13.step
            for JR in range(1, IRANK_[oIRANK] + 1):
                J = IRP - JR
                MJ = M - J + 1
                GAMMA = ddot(([MJ], 0), (Q_, oQ+J+J*s1Q), _NRDA, (X_, oX+J), ([1], 0))/(DIAG_[oDIAG+J]*Q_[oQ+J+J*s1Q])
                _r14 = range(J, M + 1)
                for K in _r14:
                    X_[oX+K] = X_[oX+K] + GAMMA*Q_[oQ+J+K*s1Q]
                else: K = _r14.start + len(_r14)*_r14.step
            _r15 = range(1, M + 1)
            for K in _r15:
                X_[oX+K] = X_[oX+K]*SCALES_[oSCALES+K]
            else: K = _r15.start + len(_r15)*_r15.step
            if not (NU == 0 or M == IRANK_[oIRANK]):
                L = M - IRANK_[oIRANK]
                _r16 = range(1, L + 1)
                for K in _r16:
                    for I in range(1, M + 1):
                        U_[oU+I+K*s1U] = 0.0
                        if I == IRANK_[oIRANK] + K:
                            U_[oU+I+K*s1U] = 1.0
                    for JR in range(1, IRANK_[oIRANK] + 1):
                        J = IRP - JR
                        MJ = M - J + 1
                        GAMMA = ddot(([MJ], 0), (Q_, oQ+J+J*s1Q), _NRDA, (U_, oU+J+K*s1U), ([1], 0))/(DIAG_[oDIAG+J]*Q_[oQ+J+J*s1Q])
                        for I in range(J, M + 1):
                            U_[oU+I+K*s1U] = U_[oU+I+K*s1U] + GAMMA*Q_[oQ+J+I*s1Q]
                else: K = _r16.start + len(_r16)*_r16.step
            return
        break
