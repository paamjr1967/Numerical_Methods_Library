def cortb(_NM, _LOW, _IGH, _AR, _AI, _ORTR, _ORTI, _M, _ZR, _ZI):
    """Form the eigenvectors of a complex general matrix from eigenvectors of upper Hessenberg matrix output from CORTH."""
    NM = _NM[0][_NM[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    M = _M[0][_M[1]]
    I = J = LA = MM = MP = KP1 = MP1 = 0
    H = GI = GR = 0.0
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
    ZR_, oZR_ = _ZR
    s1ZR = NM
    oZR = oZR_ - s1ZR - 1
    ZI_, oZI_ = _ZI
    s1ZI = NM
    oZI = oZI_ - s1ZI - 1
    if M == 0:
        return
    LA = IGH - 1
    KP1 = LOW + 1
    if LA < KP1:
        return
    for MM in range(KP1, LA + 1):
        MP = LOW + IGH - MM
        if not (AR_[oAR+MP+(MP - 1)*s1AR] == 0.0 and AI_[oAI+MP+(MP - 1)*s1AI] == 0.0):
            H = AR_[oAR+MP+(MP - 1)*s1AR]*ORTR_[oORTR+MP] + AI_[oAI+MP+(MP - 1)*s1AI]*ORTI_[oORTI+MP]
            MP1 = MP + 1
            for I in range(MP1, IGH + 1):
                ORTR_[oORTR+I] = AR_[oAR+I+(MP - 1)*s1AR]
                ORTI_[oORTI+I] = AI_[oAI+I+(MP - 1)*s1AI]
            for J in range(1, M + 1):
                GR = 0.0
                GI = 0.0
                for I in range(MP, IGH + 1):
                    GR = GR + ORTR_[oORTR+I]*ZR_[oZR+I+J*s1ZR] + ORTI_[oORTI+I]*ZI_[oZI+I+J*s1ZI]
                    GI = GI + ORTR_[oORTR+I]*ZI_[oZI+I+J*s1ZI] - ORTI_[oORTI+I]*ZR_[oZR+I+J*s1ZR]
                GR = GR/H
                GI = GI/H
                for I in range(MP, IGH + 1):
                    ZR_[oZR+I+J*s1ZR] = ZR_[oZR+I+J*s1ZR] + GR*ORTR_[oORTR+I] - GI*ORTI_[oORTI+I]
                    ZI_[oZI+I+J*s1ZI] = ZI_[oZI+I+J*s1ZI] + GR*ORTI_[oORTI+I] + GI*ORTR_[oORTR+I]
    return
