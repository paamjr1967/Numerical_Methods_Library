from .cdiv import cdiv

def comhes(_NM, _N, _LOW, _IGH, _AR, _AI, _INT):
    """Reduce a complex general matrix to complex upper Hessenberg form using stabilized elementary similarity transformations."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    YR_ = [0.0]
    YI_ = [0.0]
    I = J = M = LA = KP1 = MM1 = MP1 = 0
    XR = XI = 0.0
    AR_, oAR_ = _AR
    s1AR = NM
    oAR = oAR_ - s1AR - 1
    AI_, oAI_ = _AI
    s1AI = NM
    oAI = oAI_ - s1AI - 1
    INT_, oINT_ = _INT
    oINT = oINT_ - 1
    LA = IGH - 1
    KP1 = LOW + 1
    if LA < KP1:
        return
    for M in range(KP1, LA + 1):
        MM1 = M - 1
        XR = 0.0
        XI = 0.0
        I = M
        for J in range(M, IGH + 1):
            if not abs(AR_[oAR+J+MM1*s1AR]) + abs(AI_[oAI+J+MM1*s1AI]) <= abs(XR) + abs(XI):
                XR = AR_[oAR+J+MM1*s1AR]
                XI = AI_[oAI+J+MM1*s1AI]
                I = J
        INT_[oINT+M] = I
        if I != M:
            for J in range(MM1, N + 1):
                YR_[0] = AR_[oAR+I+J*s1AR]
                AR_[oAR+I+J*s1AR] = AR_[oAR+M+J*s1AR]
                AR_[oAR+M+J*s1AR] = YR_[0]
                YI_[0] = AI_[oAI+I+J*s1AI]
                AI_[oAI+I+J*s1AI] = AI_[oAI+M+J*s1AI]
                AI_[oAI+M+J*s1AI] = YI_[0]
            for J in range(1, IGH + 1):
                YR_[0] = AR_[oAR+J+I*s1AR]
                AR_[oAR+J+I*s1AR] = AR_[oAR+J+M*s1AR]
                AR_[oAR+J+M*s1AR] = YR_[0]
                YI_[0] = AI_[oAI+J+I*s1AI]
                AI_[oAI+J+I*s1AI] = AI_[oAI+J+M*s1AI]
                AI_[oAI+J+M*s1AI] = YI_[0]
        if not (XR == 0.0 and XI == 0.0):
            MP1 = M + 1
            _r1 = range(MP1, IGH + 1)
            for I in _r1:
                YR_[0] = AR_[oAR+I+MM1*s1AR]
                YI_[0] = AI_[oAI+I+MM1*s1AI]
                if not (YR_[0] == 0.0 and YI_[0] == 0.0):
                    cdiv((YR_, 0), (YI_, 0), ([XR], 0), ([XI], 0), (YR_, 0), (YI_, 0))
                    AR_[oAR+I+MM1*s1AR] = YR_[0]
                    AI_[oAI+I+MM1*s1AI] = YI_[0]
                    for J in range(M, N + 1):
                        AR_[oAR+I+J*s1AR] = AR_[oAR+I+J*s1AR] - YR_[0]*AR_[oAR+M+J*s1AR] + YI_[0]*AI_[oAI+M+J*s1AI]
                        AI_[oAI+I+J*s1AI] = AI_[oAI+I+J*s1AI] - YR_[0]*AI_[oAI+M+J*s1AI] - YI_[0]*AR_[oAR+M+J*s1AR]
                    for J in range(1, IGH + 1):
                        AR_[oAR+J+M*s1AR] = AR_[oAR+J+M*s1AR] + YR_[0]*AR_[oAR+J+I*s1AR] - YI_[0]*AI_[oAI+J+I*s1AI]
                        AI_[oAI+J+M*s1AI] = AI_[oAI+J+M*s1AI] + YR_[0]*AI_[oAI+J+I*s1AI] + YI_[0]*AR_[oAR+J+I*s1AR]
            else: I = _r1.start + len(_r1)*_r1.step
    return
