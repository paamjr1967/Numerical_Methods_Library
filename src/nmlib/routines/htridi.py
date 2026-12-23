from .._rt import sqrt
from .pythag import pythag

def htridi(_NM, _N, _AR, _AI, _D, _E, _E2, _TAU):
    """Reduce a complex Hermitian matrix to a real symmetric tridiagonal matrix using unitary similarity transformations."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    I = J = K = L = II = JP1 = 0
    F = G = H = FI = GI = HH = SI = SCALE = 0.0
    AR_, oAR_ = _AR
    s1AR = NM
    oAR = oAR_ - s1AR - 1
    AI_, oAI_ = _AI
    s1AI = NM
    oAI = oAI_ - s1AI - 1
    D_, oD_ = _D
    oD = oD_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    E2_, oE2_ = _E2
    oE2 = oE2_ - 1
    TAU_, oTAU_ = _TAU
    oTAU = oTAU_ - 3
    TAU_[oTAU+N*2+1] = 1.0
    TAU_[oTAU+N*2+2] = 0.0
    _r1 = range(1, N + 1)
    for I in _r1:
        D_[oD+I] = AR_[oAR+I+I*s1AR]
    else: I = _r1.start + len(_r1)*_r1.step
    for II in range(1, N + 1):
        _p2 = 0
        while True:
            if _p2 == 0:
                I = N + 1 - II
                L = I - 1
                H = 0.0
                SCALE = 0.0
                if not L < 1:
                    for K in range(1, L + 1):
                        SCALE = SCALE + abs(AR_[oAR+I+K*s1AR]) + abs(AI_[oAI+I+K*s1AI])
                    if SCALE != 0.0:
                        _p2 = 140
                        continue
                    TAU_[oTAU+L*2+1] = 1.0
                    TAU_[oTAU+L*2+2] = 0.0
                E_[oE+I] = 0.0
                E2_[oE2+I] = 0.0
                _p2 = 290
                continue
            if _p2 == 140:
                for K in range(1, L + 1):
                    AR_[oAR+I+K*s1AR] = AR_[oAR+I+K*s1AR]/SCALE
                    AI_[oAI+I+K*s1AI] = AI_[oAI+I+K*s1AI]/SCALE
                    H = H + AR_[oAR+I+K*s1AR]*AR_[oAR+I+K*s1AR] + AI_[oAI+I+K*s1AI]*AI_[oAI+I+K*s1AI]
                E2_[oE2+I] = SCALE*SCALE*H
                G = sqrt(H)
                E_[oE+I] = SCALE*G
                F = pythag((AR_, oAR+I+L*s1AR), (AI_, oAI+I+L*s1AI))
                if F != 0.0:
                    TAU_[oTAU+L*2+1] = (AI_[oAI+I+L*s1AI]*TAU_[oTAU+I*2+2] - AR_[oAR+I+L*s1AR]*TAU_[oTAU+I*2+1])/F
                    SI = (AR_[oAR+I+L*s1AR]*TAU_[oTAU+I*2+2] + AI_[oAI+I+L*s1AI]*TAU_[oTAU+I*2+1])/F
                    H = H + F*G
                    G = 1.0 + G/F
                    AR_[oAR+I+L*s1AR] = G*AR_[oAR+I+L*s1AR]
                    AI_[oAI+I+L*s1AI] = G*AI_[oAI+I+L*s1AI]
                    if L == 1:
                        _p2 = 270
                        continue
                else:
                    TAU_[oTAU+L*2+1] = -TAU_[oTAU+I*2+1]
                    SI = TAU_[oTAU+I*2+2]
                    AR_[oAR+I+L*s1AR] = G
                F = 0.0
                for J in range(1, L + 1):
                    G = 0.0
                    GI = 0.0
                    for K in range(1, J + 1):
                        G = G + AR_[oAR+J+K*s1AR]*AR_[oAR+I+K*s1AR] + AI_[oAI+J+K*s1AI]*AI_[oAI+I+K*s1AI]
                        GI = GI - AR_[oAR+J+K*s1AR]*AI_[oAI+I+K*s1AI] + AI_[oAI+J+K*s1AI]*AR_[oAR+I+K*s1AR]
                    JP1 = J + 1
                    if not L < JP1:
                        for K in range(JP1, L + 1):
                            G = G + AR_[oAR+K+J*s1AR]*AR_[oAR+I+K*s1AR] - AI_[oAI+K+J*s1AI]*AI_[oAI+I+K*s1AI]
                            GI = GI - AR_[oAR+K+J*s1AR]*AI_[oAI+I+K*s1AI] - AI_[oAI+K+J*s1AI]*AR_[oAR+I+K*s1AR]
                    E_[oE+J] = G/H
                    TAU_[oTAU+J*2+2] = GI/H
                    F = F + E_[oE+J]*AR_[oAR+I+J*s1AR] - TAU_[oTAU+J*2+2]*AI_[oAI+I+J*s1AI]
                HH = F/(H + H)
                for J in range(1, L + 1):
                    F = AR_[oAR+I+J*s1AR]
                    G = E_[oE+J] - HH*F
                    E_[oE+J] = G
                    FI = -AI_[oAI+I+J*s1AI]
                    GI = TAU_[oTAU+J*2+2] - HH*FI
                    TAU_[oTAU+J*2+2] = -GI
                    for K in range(1, J + 1):
                        AR_[oAR+J+K*s1AR] = AR_[oAR+J+K*s1AR] - F*E_[oE+K] - G*AR_[oAR+I+K*s1AR] + FI*TAU_[oTAU+K*2+2] + GI*AI_[oAI+I+K*s1AI]
                        AI_[oAI+J+K*s1AI] = AI_[oAI+J+K*s1AI] - F*TAU_[oTAU+K*2+2] - G*AI_[oAI+I+K*s1AI] - FI*E_[oE+K] - GI*AR_[oAR+I+K*s1AR]
                _p2 = 270
            if _p2 == 270:
                for K in range(1, L + 1):
                    AR_[oAR+I+K*s1AR] = SCALE*AR_[oAR+I+K*s1AR]
                    AI_[oAI+I+K*s1AI] = SCALE*AI_[oAI+I+K*s1AI]
                TAU_[oTAU+L*2+2] = -SI
                _p2 = 290
            if _p2 == 290:
                HH = D_[oD+I]
                D_[oD+I] = AR_[oAR+I+I*s1AR]
                AR_[oAR+I+I*s1AR] = HH
                AI_[oAI+I+I*s1AI] = SCALE*sqrt(H)
            break
    return
