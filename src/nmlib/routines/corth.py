from .._rt import sqrt
from .pythag import pythag

def corth(_NM, _N, _LOW, _IGH, _AR, _AI, _ORTR, _ORTI):
    """Reduce a complex general matrix to complex upper Hessenberg form using unitary similarity transformations."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    I = J = M = II = JJ = LA = MP = KP1 = 0
    F = G = H = FI = FR = SCALE = 0.0
    AR_, oAR_ = _AR
    s1AR = NM
    oAR = oAR_ - s1AR - 1
    AI_, oAI_ = _AI
    s1AI = NM
    oAI = oAI_ - s1AI - 1
    ORTR_, oORTR_ = _ORTR
    oORTR = oORTR_ - 1
    ORTI_, oORTI_ = _ORTI
    oORTI = oORTI_ - 1
    LA = IGH - 1
    KP1 = LOW + 1
    if LA < KP1:
        return
    for M in range(KP1, LA + 1):
        H = 0.0
        ORTR_[oORTR+M] = 0.0
        ORTI_[oORTI+M] = 0.0
        SCALE = 0.0
        _r1 = range(M, IGH + 1)
        for I in _r1:
            SCALE = SCALE + abs(AR_[oAR+I+(M - 1)*s1AR]) + abs(AI_[oAI+I+(M - 1)*s1AI])
        else: I = _r1.start + len(_r1)*_r1.step
        if SCALE != 0.0:
            MP = M + IGH
            for II in range(M, IGH + 1):
                I = MP - II
                ORTR_[oORTR+I] = AR_[oAR+I+(M - 1)*s1AR]/SCALE
                ORTI_[oORTI+I] = AI_[oAI+I+(M - 1)*s1AI]/SCALE
                H = H + ORTR_[oORTR+I]*ORTR_[oORTR+I] + ORTI_[oORTI+I]*ORTI_[oORTI+I]
            G = sqrt(H)
            F = pythag((ORTR_, oORTR+M), (ORTI_, oORTI+M))
            if F != 0.0:
                H = H + F*G
                G = G/F
                ORTR_[oORTR+M] = (1.0 + G)*ORTR_[oORTR+M]
                ORTI_[oORTI+M] = (1.0 + G)*ORTI_[oORTI+M]
            else:
                ORTR_[oORTR+M] = G
                AR_[oAR+M+(M - 1)*s1AR] = SCALE
            _r2 = range(M, N + 1)
            for J in _r2:
                FR = 0.0
                FI = 0.0
                for II in range(M, IGH + 1):
                    I = MP - II
                    FR = FR + ORTR_[oORTR+I]*AR_[oAR+I+J*s1AR] + ORTI_[oORTI+I]*AI_[oAI+I+J*s1AI]
                    FI = FI + ORTR_[oORTR+I]*AI_[oAI+I+J*s1AI] - ORTI_[oORTI+I]*AR_[oAR+I+J*s1AR]
                FR = FR/H
                FI = FI/H
                _r3 = range(M, IGH + 1)
                for I in _r3:
                    AR_[oAR+I+J*s1AR] = AR_[oAR+I+J*s1AR] - FR*ORTR_[oORTR+I] + FI*ORTI_[oORTI+I]
                    AI_[oAI+I+J*s1AI] = AI_[oAI+I+J*s1AI] - FR*ORTI_[oORTI+I] - FI*ORTR_[oORTR+I]
                else: I = _r3.start + len(_r3)*_r3.step
            else: J = _r2.start + len(_r2)*_r2.step
            _r4 = range(1, IGH + 1)
            for I in _r4:
                FR = 0.0
                FI = 0.0
                for JJ in range(M, IGH + 1):
                    J = MP - JJ
                    FR = FR + ORTR_[oORTR+J]*AR_[oAR+I+J*s1AR] - ORTI_[oORTI+J]*AI_[oAI+I+J*s1AI]
                    FI = FI + ORTR_[oORTR+J]*AI_[oAI+I+J*s1AI] + ORTI_[oORTI+J]*AR_[oAR+I+J*s1AR]
                FR = FR/H
                FI = FI/H
                _r5 = range(M, IGH + 1)
                for J in _r5:
                    AR_[oAR+I+J*s1AR] = AR_[oAR+I+J*s1AR] - FR*ORTR_[oORTR+J] - FI*ORTI_[oORTI+J]
                    AI_[oAI+I+J*s1AI] = AI_[oAI+I+J*s1AI] + FR*ORTI_[oORTI+J] - FI*ORTR_[oORTR+J]
                else: J = _r5.start + len(_r5)*_r5.step
            else: I = _r4.start + len(_r4)*_r4.step
            ORTR_[oORTR+M] = SCALE*ORTR_[oORTR+M]
            ORTI_[oORTI+M] = SCALE*ORTI_[oORTI+M]
            AR_[oAR+M+(M - 1)*s1AR] = -(G*AR_[oAR+M+(M - 1)*s1AR])
            AI_[oAI+M+(M - 1)*s1AI] = -(G*AI_[oAI+M+(M - 1)*s1AI])
    return
