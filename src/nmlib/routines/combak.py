def combak(_NM, _LOW, _IGH, _AR, _AI, _INT, _M, _ZR, _ZI):
    """Form the eigenvectors of a complex general matrix from the eigenvectors of a upper Hessenberg matrix output from COMHES."""
    NM = _NM[0][_NM[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    M = _M[0][_M[1]]
    I = J = LA = MM = MP = KP1 = MP1 = 0
    XR = XI = 0.0
    AR_, oAR_ = _AR
    s1AR = NM
    oAR = oAR_ - s1AR - 1
    AI_, oAI_ = _AI
    s1AI = NM
    oAI = oAI_ - s1AI - 1
    INT_, oINT_ = _INT
    oINT = oINT_ - 1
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
        MP1 = MP + 1
        _r1 = range(MP1, IGH + 1)
        for I in _r1:
            XR = AR_[oAR+I+(MP - 1)*s1AR]
            XI = AI_[oAI+I+(MP - 1)*s1AI]
            if not (XR == 0.0 and XI == 0.0):
                for J in range(1, M + 1):
                    ZR_[oZR+I+J*s1ZR] = ZR_[oZR+I+J*s1ZR] + XR*ZR_[oZR+MP+J*s1ZR] - XI*ZI_[oZI+MP+J*s1ZI]
                    ZI_[oZI+I+J*s1ZI] = ZI_[oZI+I+J*s1ZI] + XR*ZI_[oZI+MP+J*s1ZI] + XI*ZR_[oZR+MP+J*s1ZR]
        else: I = _r1.start + len(_r1)*_r1.step
        I = INT_[oINT+MP]
        if I != MP:
            for J in range(1, M + 1):
                XR = ZR_[oZR+I+J*s1ZR]
                ZR_[oZR+I+J*s1ZR] = ZR_[oZR+MP+J*s1ZR]
                ZR_[oZR+MP+J*s1ZR] = XR
                XI = ZI_[oZI+I+J*s1ZI]
                ZI_[oZI+I+J*s1ZI] = ZI_[oZI+MP+J*s1ZI]
                ZI_[oZI+MP+J*s1ZI] = XI
    return
