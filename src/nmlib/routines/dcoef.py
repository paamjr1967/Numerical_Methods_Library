from .._rt import _common, _idiv, log10
from .ddot import ddot
from .dsuds import dsuds
from .xgetf import xgetf
from .xsetf import xsetf

C_DML5MC = _common('DML5MC', 7)

def dcoef(_YH, _YP, _NCOMP, _NROWB, _NFC, _NIC, _B, _BETA, _COEF, _INHOMO, _RE, _AE, _BY, _CVEC, _WORK, _IWORK, _IFLAG, _NFCC):
    """Subsidiary to DBVSUP"""
    NCOMP = _NCOMP[0][_NCOMP[1]]
    NROWB = _NROWB[0][_NROWB[1]]
    NFC = _NFC[0][_NFC[1]]
    NIC = _NIC[0][_NIC[1]]
    INHOMO = _INHOMO[0][_INHOMO[1]]
    RE = _RE[0][_RE[1]]
    AE = _AE[0][_AE[1]]
    IFLAG_, oIFLAG = _IFLAG
    NFCC = _NFCC[0][_NFCC[1]]
    KFLAG_ = [0]
    NF_ = [0]
    I = J = K = KI = L = MLSO = NCOMP2 = NFCCM1 = 0
    BBN = BN = BRN = BYKL = BYS = CONS = GAM = UN = YPN = 0.0
    YH_, oYH_ = _YH
    s1YH = NCOMP
    oYH = oYH_ - s1YH - 1
    YP_, oYP_ = _YP
    oYP = oYP_ - 1
    B_, oB_ = _B
    s1B = NROWB
    oB = oB_ - s1B - 1
    BETA_, oBETA_ = _BETA
    oBETA = oBETA_ - 1
    COEF_, oCOEF_ = _COEF
    oCOEF = oCOEF_ - 1
    BY_, oBY_ = _BY
    s1BY = NFCC
    oBY = oBY_ - s1BY - 1
    CVEC_, oCVEC_ = _CVEC
    oCVEC = oCVEC_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    _j = 0
    NCOMP2 = _idiv(NCOMP, 2)
    for K in range(1, NFCC + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                _r2 = range(1, NFC + 1)
                for J in _r2:
                    L = J
                    if NFC != NFCC:
                        L = 2*J - 1
                    BY_[oBY+K+L*s1BY] = ddot(_NCOMP, (B_, oB+K+s1B), _NROWB, (YH_, oYH+J*s1YH+1), ([1], 0))
                else: J = _r2.start + len(_r2)*_r2.step
                if NFC != NFCC:
                    _r3 = range(1, NFC + 1)
                    for J in _r3:
                        L = 2*J
                        BYKL = ddot(([NCOMP2], 0), (B_, oB+K+s1B), _NROWB, (YH_, oYH+NCOMP2+J*s1YH+1), ([1], 0))
                        BY_[oBY+K+L*s1BY] = ddot(([NCOMP2], 0), (B_, oB+K+(NCOMP2 + 1)*s1B), _NROWB, (YH_, oYH+J*s1YH+1), ([1], 0)) - BYKL
                    else: J = _r3.start + len(_r3)*_r3.step
                _t4 = INHOMO
                if _t4 == 1:
                    _p1 = 40
                    continue
                if _t4 == 2:
                    _p1 = 50
                    continue
                if _t4 == 3:
                    _p1 = 60
                    continue
                _p1 = 40
            if _p1 == 40:
                CVEC_[oCVEC+K] = BETA_[oBETA+K] - ddot(_NCOMP, (B_, oB+K+s1B), _NROWB, _YP, ([1], 0))
                _j = 70
                break
            if _p1 == 50:
                CVEC_[oCVEC+K] = BETA_[oBETA+K]
                _j = 70
                break
            if _p1 == 60:
                CVEC_[oCVEC+K] = 0.0
            break
        if _j:
            _j = 0; continue
    CONS = abs(CVEC_[oCVEC+1])
    BYS = abs(BY_[oBY+s1BY+1])
    IFLAG_[oIFLAG] = 0
    MLSO = 0
    if INHOMO == 3:
        MLSO = 1
    KFLAG_[0] = int(0.5*log10(C_DML5MC[2]))
    xgetf((NF_, 0))
    xsetf(([0], 0))
    while True:
        dsuds(_BY, _COEF, _CVEC, _NFCC, _NFCC, _NFCC, (KFLAG_, 0), ([MLSO], 0), _WORK, _IWORK)
        if KFLAG_[0] != 3:
            if KFLAG_[0] == 4:
                IFLAG_[oIFLAG] = 2
            xsetf((NF_, 0))
            if NFCC == 1:
                BN = 0.0
                UN = 0.0
                YPN = 0.0
                for K in range(1, NCOMP + 1):
                    UN = max(UN, abs(YH_[oYH+K+s1YH]))
                    YPN = max(YPN, abs(YP_[oYP+K]))
                    BN = max(BN, abs(B_[oB+K*s1B+1]))
                BBN = max(BN, abs(BETA_[oBETA+1]))
                if BYS > 10.0*(RE*UN + AE)*BN:
                    if INHOMO != 3:
                        return
                    IFLAG_[oIFLAG] = 3
                    COEF_[oCOEF+1] = 1.0
                    return
                BRN = BBN/BN*BYS
                if CONS >= 0.1*BRN and CONS <= 10.0*BRN:
                    IFLAG_[oIFLAG] = 1
                if CONS > 10.0*BRN:
                    IFLAG_[oIFLAG] = 2
                if CONS <= RE*abs(BETA_[oBETA+1]) + AE + (RE*YPN + AE)*BN:
                    IFLAG_[oIFLAG] = 1
                if INHOMO == 3:
                    COEF_[oCOEF+1] = 1.0
                return
            if INHOMO != 3:
                return
            if IWORK_[oIWORK+1] < NFCC:
                for K in range(1, NFCC + 1):
                    KI = 4*NFCC + K
                    COEF_[oCOEF+K] = WORK_[oWORK+KI]
                return
            IFLAG_[oIFLAG] = 3
            for K in range(1, NFCC + 1):
                COEF_[oCOEF+K] = 0.0
            COEF_[oCOEF+NFCC] = 1.0
            NFCCM1 = NFCC - 1
            for K in range(1, NFCCM1 + 1):
                J = NFCC - K
                L = NFCC - J + 1
                GAM = ddot(([L], 0), (BY_, oBY+J+J*s1BY), _NFCC, (COEF_, oCOEF+J), ([1], 0))/(WORK_[oWORK+J]*BY_[oBY+J+J*s1BY])
                for I in range(J, NFCC + 1):
                    COEF_[oCOEF+I] = COEF_[oCOEF+I] + GAM*BY_[oBY+J+I*s1BY]
            return
        KFLAG_[0] = 1
        IFLAG_[oIFLAG] = 1
        continue
