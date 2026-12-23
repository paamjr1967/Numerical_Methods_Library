from .._rt import _idiv

def passf(_NAC, _IDO, _IP, _L1, _IDL1, _CC, _C1, _C2, _CH, _CH2, _WA):
    """Calculate the fast Fourier transform of subvectors of arbitrary length."""
    NAC_, oNAC = _NAC
    IDO = _IDO[0][_IDO[1]]
    IP = _IP[0][_IP[1]]
    L1 = _L1[0][_L1[1]]
    IDL1 = _IDL1[0][_IDL1[1]]
    IDOT = IPP2 = IPPH = IDP = J = JC = K = I = IDL = INC = L = LC = 0
    IK = IDLJ = IDJ = IDIJ = 0
    WAR = WAI = 0.0
    CC_, oCC_ = _CC
    s1CC = IDO
    s2CC = s1CC*IP
    oCC = oCC_ - s1CC - s2CC - 1
    C1_, oC1_ = _C1
    s1C1 = IDO
    s2C1 = s1C1*L1
    oC1 = oC1_ - s1C1 - s2C1 - 1
    C2_, oC2_ = _C2
    s1C2 = IDL1
    oC2 = oC2_ - s1C2 - 1
    CH_, oCH_ = _CH
    s1CH = IDO
    s2CH = s1CH*L1
    oCH = oCH_ - s1CH - s2CH - 1
    CH2_, oCH2_ = _CH2
    s1CH2 = IDL1
    oCH2 = oCH2_ - s1CH2 - 1
    WA_, oWA_ = _WA
    oWA = oWA_ - 1
    IDOT = _idiv(IDO, 2)
    IPP2 = IP + 2
    IPPH = _idiv(IP + 1, 2)
    IDP = IP*IDO
    if not IDO < L1:
        for J in range(2, IPPH + 1):
            JC = IPP2 - J
            for K in range(1, L1 + 1):
                for I in range(1, IDO + 1):
                    CH_[oCH+I+K*s1CH+J*s2CH] = CC_[oCC+I+J*s1CC+K*s2CC] + CC_[oCC+I+JC*s1CC+K*s2CC]
                    CH_[oCH+I+K*s1CH+JC*s2CH] = CC_[oCC+I+J*s1CC+K*s2CC] - CC_[oCC+I+JC*s1CC+K*s2CC]
        for K in range(1, L1 + 1):
            for I in range(1, IDO + 1):
                CH_[oCH+I+K*s1CH+s2CH] = CC_[oCC+I+s1CC+K*s2CC]
    else:
        for J in range(2, IPPH + 1):
            JC = IPP2 - J
            for I in range(1, IDO + 1):
                for K in range(1, L1 + 1):
                    CH_[oCH+I+K*s1CH+J*s2CH] = CC_[oCC+I+J*s1CC+K*s2CC] + CC_[oCC+I+JC*s1CC+K*s2CC]
                    CH_[oCH+I+K*s1CH+JC*s2CH] = CC_[oCC+I+J*s1CC+K*s2CC] - CC_[oCC+I+JC*s1CC+K*s2CC]
        for I in range(1, IDO + 1):
            for K in range(1, L1 + 1):
                CH_[oCH+I+K*s1CH+s2CH] = CC_[oCC+I+s1CC+K*s2CC]
    IDL = 2 - IDO
    INC = 0
    for L in range(2, IPPH + 1):
        LC = IPP2 - L
        IDL = IDL + IDO
        for IK in range(1, IDL1 + 1):
            C2_[oC2+IK+L*s1C2] = CH2_[oCH2+IK+s1CH2] + WA_[oWA+IDL-1]*CH2_[oCH2+IK+2*s1CH2]
            C2_[oC2+IK+LC*s1C2] = -(WA_[oWA+IDL]*CH2_[oCH2+IK+IP*s1CH2])
        IDLJ = IDL
        INC = INC + IDO
        for J in range(3, IPPH + 1):
            JC = IPP2 - J
            IDLJ = IDLJ + INC
            if IDLJ > IDP:
                IDLJ = IDLJ - IDP
            WAR = WA_[oWA+IDLJ-1]
            WAI = WA_[oWA+IDLJ]
            for IK in range(1, IDL1 + 1):
                C2_[oC2+IK+L*s1C2] = C2_[oC2+IK+L*s1C2] + WAR*CH2_[oCH2+IK+J*s1CH2]
                C2_[oC2+IK+LC*s1C2] = C2_[oC2+IK+LC*s1C2] - WAI*CH2_[oCH2+IK+JC*s1CH2]
    for J in range(2, IPPH + 1):
        for IK in range(1, IDL1 + 1):
            CH2_[oCH2+IK+s1CH2] = CH2_[oCH2+IK+s1CH2] + CH2_[oCH2+IK+J*s1CH2]
    for J in range(2, IPPH + 1):
        JC = IPP2 - J
        for IK in range(2, IDL1 + 1, 2):
            CH2_[oCH2+IK+J*s1CH2-1] = C2_[oC2+IK+J*s1C2-1] - C2_[oC2+IK+JC*s1C2]
            CH2_[oCH2+IK+JC*s1CH2-1] = C2_[oC2+IK+J*s1C2-1] + C2_[oC2+IK+JC*s1C2]
            CH2_[oCH2+IK+J*s1CH2] = C2_[oC2+IK+J*s1C2] + C2_[oC2+IK+JC*s1C2-1]
            CH2_[oCH2+IK+JC*s1CH2] = C2_[oC2+IK+J*s1C2] - C2_[oC2+IK+JC*s1C2-1]
    NAC_[oNAC] = 1
    if IDO == 2:
        return
    NAC_[oNAC] = 0
    for IK in range(1, IDL1 + 1):
        C2_[oC2+IK+s1C2] = CH2_[oCH2+IK+s1CH2]
    for J in range(2, IP + 1):
        for K in range(1, L1 + 1):
            C1_[oC1+K*s1C1+J*s2C1+1] = CH_[oCH+K*s1CH+J*s2CH+1]
            C1_[oC1+K*s1C1+J*s2C1+2] = CH_[oCH+K*s1CH+J*s2CH+2]
    if IDOT > L1:
        IDJ = 2 - IDO
        for J in range(2, IP + 1):
            IDJ = IDJ + IDO
            for K in range(1, L1 + 1):
                IDIJ = IDJ
                for I in range(4, IDO + 1, 2):
                    IDIJ = IDIJ + 2
                    C1_[oC1+I+K*s1C1+J*s2C1-1] = WA_[oWA+IDIJ-1]*CH_[oCH+I+K*s1CH+J*s2CH-1] + WA_[oWA+IDIJ]*CH_[oCH+I+K*s1CH+J*s2CH]
                    C1_[oC1+I+K*s1C1+J*s2C1] = WA_[oWA+IDIJ-1]*CH_[oCH+I+K*s1CH+J*s2CH] - WA_[oWA+IDIJ]*CH_[oCH+I+K*s1CH+J*s2CH-1]
        return
    IDIJ = 0
    for J in range(2, IP + 1):
        IDIJ = IDIJ + 2
        for I in range(4, IDO + 1, 2):
            IDIJ = IDIJ + 2
            for K in range(1, L1 + 1):
                C1_[oC1+I+K*s1C1+J*s2C1-1] = WA_[oWA+IDIJ-1]*CH_[oCH+I+K*s1CH+J*s2CH-1] + WA_[oWA+IDIJ]*CH_[oCH+I+K*s1CH+J*s2CH]
                C1_[oC1+I+K*s1C1+J*s2C1] = WA_[oWA+IDIJ-1]*CH_[oCH+I+K*s1CH+J*s2CH] - WA_[oWA+IDIJ]*CH_[oCH+I+K*s1CH+J*s2CH-1]
    return
