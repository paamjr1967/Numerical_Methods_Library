from .._rt import _idiv

def passf2(_IDO, _L1, _CC, _CH, _WA1):
    """Calculate the fast Fourier transform of subvectors of length two."""
    IDO = _IDO[0][_IDO[1]]
    L1 = _L1[0][_L1[1]]
    I = K = 0
    TR2 = TI2 = 0.0
    CC_, oCC_ = _CC
    s1CC = IDO
    s2CC = s1CC*2
    oCC = oCC_ - s1CC - s2CC - 1
    CH_, oCH_ = _CH
    s1CH = IDO
    s2CH = s1CH*L1
    oCH = oCH_ - s1CH - s2CH - 1
    WA1_, oWA1_ = _WA1
    oWA1 = oWA1_ - 1
    if IDO > 2:
        if _idiv(IDO, 2) < L1:
            for I in range(2, IDO + 1, 2):
                for K in range(1, L1 + 1):
                    CH_[oCH+I+K*s1CH+s2CH-1] = CC_[oCC+I+s1CC+K*s2CC-1] + CC_[oCC+I+2*s1CC+K*s2CC-1]
                    TR2 = CC_[oCC+I+s1CC+K*s2CC-1] - CC_[oCC+I+2*s1CC+K*s2CC-1]
                    CH_[oCH+I+K*s1CH+s2CH] = CC_[oCC+I+s1CC+K*s2CC] + CC_[oCC+I+2*s1CC+K*s2CC]
                    TI2 = CC_[oCC+I+s1CC+K*s2CC] - CC_[oCC+I+2*s1CC+K*s2CC]
                    CH_[oCH+I+K*s1CH+2*s2CH] = WA1_[oWA1+I-1]*TI2 - WA1_[oWA1+I]*TR2
                    CH_[oCH+I+K*s1CH+2*s2CH-1] = WA1_[oWA1+I-1]*TR2 + WA1_[oWA1+I]*TI2
            return
        for K in range(1, L1 + 1):
            for I in range(2, IDO + 1, 2):
                CH_[oCH+I+K*s1CH+s2CH-1] = CC_[oCC+I+s1CC+K*s2CC-1] + CC_[oCC+I+2*s1CC+K*s2CC-1]
                TR2 = CC_[oCC+I+s1CC+K*s2CC-1] - CC_[oCC+I+2*s1CC+K*s2CC-1]
                CH_[oCH+I+K*s1CH+s2CH] = CC_[oCC+I+s1CC+K*s2CC] + CC_[oCC+I+2*s1CC+K*s2CC]
                TI2 = CC_[oCC+I+s1CC+K*s2CC] - CC_[oCC+I+2*s1CC+K*s2CC]
                CH_[oCH+I+K*s1CH+2*s2CH] = WA1_[oWA1+I-1]*TI2 - WA1_[oWA1+I]*TR2
                CH_[oCH+I+K*s1CH+2*s2CH-1] = WA1_[oWA1+I-1]*TR2 + WA1_[oWA1+I]*TI2
        return
    for K in range(1, L1 + 1):
        CH_[oCH+K*s1CH+s2CH+1] = CC_[oCC+s1CC+K*s2CC+1] + CC_[oCC+2*s1CC+K*s2CC+1]
        CH_[oCH+K*s1CH+2*s2CH+1] = CC_[oCC+s1CC+K*s2CC+1] - CC_[oCC+2*s1CC+K*s2CC+1]
        CH_[oCH+K*s1CH+s2CH+2] = CC_[oCC+s1CC+K*s2CC+2] + CC_[oCC+2*s1CC+K*s2CC+2]
        CH_[oCH+K*s1CH+2*s2CH+2] = CC_[oCC+s1CC+K*s2CC+2] - CC_[oCC+2*s1CC+K*s2CC+2]
    return
