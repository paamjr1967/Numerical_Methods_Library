from .dh12 import dh12
from .xermsg import xermsg

def dbndac(_G, _MDG, _NB, _IP, _IR, _MT, _JT):
    """Compute the LU factorization of a  banded matrices using sequential accumulation of rows of the data matrix. Exactly one right-hand side vector is permitted."""
    MDG = _MDG[0][_MDG[1]]
    NB = _NB[0][_NB[1]]
    IP_, oIP = _IP
    IR_, oIR = _IR
    MT = _MT[0][_MT[1]]
    JT = _JT[0][_JT[1]]
    RHO_ = [0.0]
    ZERO = 0.0
    NBP1 = NERR = IOPT = I = IG1 = IG2 = J = IE = IG = MU = L = K = 0
    LP1 = JG = MH = KH = 0
    G_, oG_ = _G
    s1G = MDG
    oG = oG_ - s1G - 1
    ZERO = 0.0
    NBP1 = NB + 1
    if MT <= 0 or NB <= 0:
        return
    if MDG < IR_[oIR]:
        NERR = 1
        IOPT = 2
        xermsg((['SLATEC'], 0), (['DBNDAC'], 0), (['MDG.LT.IR, PROBABLE ERROR.'], 0), ([NERR], 0), ([IOPT], 0))
        return
    if JT != IP_[oIP]:
        if not JT <= IR_[oIR]:
            for I in range(1, MT + 1):
                IG1 = JT + MT - I
                IG2 = IR_[oIR] + MT - I
                for J in range(1, NBP1 + 1):
                    G_[oG+IG1+J*s1G] = G_[oG+IG2+J*s1G]
            IE = JT - IR_[oIR]
            for I in range(1, IE + 1):
                IG = IR_[oIR] + I - 1
                for J in range(1, NBP1 + 1):
                    G_[oG+IG+J*s1G] = ZERO
            IR_[oIR] = JT
        MU = min(NB - 1, IR_[oIR] - IP_[oIP] - 1)
        if MU != 0:
            for L in range(1, MU + 1):
                K = min(L, JT - IP_[oIP])
                LP1 = L + 1
                IG = IP_[oIP] + L
                for I in range(LP1, NB + 1):
                    JG = I - K
                    G_[oG+IG+JG*s1G] = G_[oG+IG+I*s1G]
                for I in range(1, K + 1):
                    JG = NBP1 - I
                    G_[oG+IG+JG*s1G] = ZERO
        IP_[oIP] = JT
    MH = IR_[oIR] + MT - IP_[oIP]
    KH = min(NBP1, MH)
    for I in range(1, KH + 1):
        dh12(([1], 0), ([I], 0), ([max(I + 1, IR_[oIR] - IP_[oIP] + 1)], 0), ([MH], 0), (G_, oG+IP_[oIP]+I*s1G), ([1], 0), (RHO_, 0), (G_, oG+IP_[oIP]+(I + 1)*s1G), ([1], 0), _MDG, ([NBP1 - I], 0))
    IR_[oIR] = IP_[oIP] + KH
    if KH < NBP1:
        return
    for I in range(1, NB + 1):
        G_[oG+IR_[oIR]+I*s1G-1] = ZERO
    return
