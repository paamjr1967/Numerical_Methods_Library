from .._rt import _common
from .xermsg import xermsg
from .xsetun import xsetun

C_LA05DD = _common('LA05DD', 7)

def la05bd(_A, _IND, _IA, _N, _IP, _IW, _W, _G, _B, _TRANS):
    """Subsidiary to DSPLP"""
    IA = _IA[0][_IA[1]]
    N = _N[0][_N[1]]
    G = _G[0][_G[1]]
    TRANS = _TRANS[0][_TRANS[1]]
    AM = 0.0
    KLL = L1 = KK = K = I = J = N1 = II = KP = NZ = KL = K2 = 0
    KPC = 0
    A_, oA_ = _A
    oA = oA_ - 1
    IND_, oIND_ = _IND
    s1IND = IA
    oIND = oIND_ - s1IND - 1
    IP_, oIP_ = _IP
    s1IP = N
    oIP = oIP_ - s1IP - 1
    IW_, oIW_ = _IW
    s1IW = N
    oIW = oIW_ - s1IW - 1
    W_, oW_ = _W
    oW = oW_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    if G < 0.0:
        xsetun((C_LA05DD, 1))
        if C_LA05DD[1] > 0:
            xermsg((['SLATEC'], 0), (['LA05BD'], 0), (['EARLIER ENTRY GAVE ERROR RETURN.'], 0), ([-8], 0), ([2], 0))
        return
    KLL = IA - C_LA05DD[2] + 1
    if not TRANS:
        if not C_LA05DD[2] <= 0:
            L1 = IA + 1
            for KK in range(1, C_LA05DD[2] + 1):
                K = L1 - KK
                I = IND_[oIND+K+s1IND]
                if B_[oB+I] != 0.0:
                    J = IND_[oIND+K+2*s1IND]
                    B_[oB+J] = B_[oB+J] + A_[oA+K]*B_[oB+I]
        _r1 = range(1, N + 1)
        for I in _r1:
            W_[oW+I] = B_[oB+I]
            B_[oB+I] = 0.0
        else: I = _r1.start + len(_r1)*_r1.step
        N1 = N + 1
        for II in range(1, N + 1):
            I = N1 - II
            I = IW_[oIW+I+3*s1IW]
            AM = W_[oW+I]
            KP = IP_[oIP+I+s1IP]
            if not KP > 0:
                KP = -KP
                IP_[oIP+I+s1IP] = KP
                NZ = IW_[oIW+I+s1IW]
                KL = KP - 1 + NZ
                K2 = KP + 1
                _r2 = range(K2, KL + 1)
                for K in _r2:
                    J = IND_[oIND+K+2*s1IND]
                    AM = AM - A_[oA+K]*B_[oB+J]
                else: K = _r2.start + len(_r2)*_r2.step
            if AM != 0.0:
                J = IND_[oIND+KP+2*s1IND]
                B_[oB+J] = AM/A_[oA+KP]
                KPC = IP_[oIP+J+2*s1IP]
                KL = IW_[oIW+J+2*s1IW] + KPC - 1
                if KL == KPC:
                    continue
                K2 = KPC + 1
                _r3 = range(K2, KL + 1)
                for K in _r3:
                    I = IND_[oIND+K+s1IND]
                    IP_[oIP+I+s1IP] = -abs(IP_[oIP+I+s1IP])
                else: K = _r3.start + len(_r3)*_r3.step
        return
    _r4 = range(1, N + 1)
    for I in _r4:
        W_[oW+I] = B_[oB+I]
        B_[oB+I] = 0.0
    else: I = _r4.start + len(_r4)*_r4.step
    for II in range(1, N + 1):
        I = IW_[oIW+II+4*s1IW]
        AM = W_[oW+I]
        if AM != 0.0:
            J = IW_[oIW+II+3*s1IW]
            KP = IP_[oIP+J+s1IP]
            AM = AM/A_[oA+KP]
            B_[oB+J] = AM
            KL = IW_[oIW+J+s1IW] + KP - 1
            if KP == KL:
                continue
            K2 = KP + 1
            _r5 = range(K2, KL + 1)
            for K in _r5:
                I = IND_[oIND+K+2*s1IND]
                W_[oW+I] = W_[oW+I] - AM*A_[oA+K]
            else: K = _r5.start + len(_r5)*_r5.step
    if KLL > IA:
        return
    _r6 = range(KLL, IA + 1)
    for K in _r6:
        J = IND_[oIND+K+2*s1IND]
        if B_[oB+J] != 0.0:
            I = IND_[oIND+K+s1IND]
            B_[oB+I] = B_[oB+I] + A_[oA+K]*B_[oB+J]
    else: K = _r6.start + len(_r6)*_r6.step
    return
