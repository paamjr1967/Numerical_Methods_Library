def htribk(_NM, _N, _AR, _AI, _TAU, _M, _ZR, _ZI):
    """Form the eigenvectors of a complex Hermitian matrix from the eigenvectors of a real symmetric tridiagonal matrix output from HTRIDI."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    I = J = K = L = 0
    H = S = SI = 0.0
    AR_, oAR_ = _AR
    s1AR = NM
    oAR = oAR_ - s1AR - 1
    AI_, oAI_ = _AI
    s1AI = NM
    oAI = oAI_ - s1AI - 1
    TAU_, oTAU_ = _TAU
    oTAU = oTAU_ - 3
    ZR_, oZR_ = _ZR
    s1ZR = NM
    oZR = oZR_ - s1ZR - 1
    ZI_, oZI_ = _ZI
    s1ZI = NM
    oZI = oZI_ - s1ZI - 1
    if M == 0:
        return
    for K in range(1, N + 1):
        for J in range(1, M + 1):
            ZI_[oZI+K+J*s1ZI] = -(ZR_[oZR+K+J*s1ZR]*TAU_[oTAU+K*2+2])
            ZR_[oZR+K+J*s1ZR] = ZR_[oZR+K+J*s1ZR]*TAU_[oTAU+K*2+1]
    if N == 1:
        return
    for I in range(2, N + 1):
        L = I - 1
        H = AI_[oAI+I+I*s1AI]
        if H != 0.0:
            for J in range(1, M + 1):
                S = 0.0
                SI = 0.0
                for K in range(1, L + 1):
                    S = S + AR_[oAR+I+K*s1AR]*ZR_[oZR+K+J*s1ZR] - AI_[oAI+I+K*s1AI]*ZI_[oZI+K+J*s1ZI]
                    SI = SI + AR_[oAR+I+K*s1AR]*ZI_[oZI+K+J*s1ZI] + AI_[oAI+I+K*s1AI]*ZR_[oZR+K+J*s1ZR]
                S = S/H/H
                SI = SI/H/H
                for K in range(1, L + 1):
                    ZR_[oZR+K+J*s1ZR] = ZR_[oZR+K+J*s1ZR] - S*AR_[oAR+I+K*s1AR] - SI*AI_[oAI+I+K*s1AI]
                    ZI_[oZI+K+J*s1ZI] = ZI_[oZI+K+J*s1ZI] - SI*AR_[oAR+I+K*s1AR] + S*AI_[oAI+I+K*s1AI]
    return
