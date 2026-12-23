from .._rt import _idiv, _imod

def radf2(_IDO, _L1, _CC, _CH, _WA1):
    """Calculate the fast Fourier transform of subvectors of length two."""
    IDO = _IDO[0][_IDO[1]]
    L1 = _L1[0][_L1[1]]
    K = IDP2 = I = IC = 0
    TR2 = TI2 = 0.0
    CC_, oCC_ = _CC
    s1CC = IDO
    s2CC = s1CC*L1
    oCC = oCC_ - s1CC - s2CC - 1
    CH_, oCH_ = _CH
    s1CH = IDO
    s2CH = s1CH*2
    oCH = oCH_ - s1CH - s2CH - 1
    WA1_, oWA1_ = _WA1
    oWA1 = oWA1_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            for K in range(1, L1 + 1):
                CH_[oCH+s1CH+K*s2CH+1] = CC_[oCC+K*s1CC+s2CC+1] + CC_[oCC+K*s1CC+2*s2CC+1]
                CH_[oCH+IDO+2*s1CH+K*s2CH] = CC_[oCC+K*s1CC+s2CC+1] - CC_[oCC+K*s1CC+2*s2CC+1]
            _t2 = IDO - 2
            if _t2 < 0:
                _p1 = 107
                continue
            if _t2 == 0:
                _p1 = 105
                continue
            _p1 = 102
            continue
        if _p1 == 102:
            IDP2 = IDO + 2
            if not _idiv(IDO - 1, 2) < L1:
                for K in range(1, L1 + 1):
                    for I in range(3, IDO + 1, 2):
                        IC = IDP2 - I
                        TR2 = WA1_[oWA1+I-2]*CC_[oCC+I+K*s1CC+2*s2CC-1] + WA1_[oWA1+I-1]*CC_[oCC+I+K*s1CC+2*s2CC]
                        TI2 = WA1_[oWA1+I-2]*CC_[oCC+I+K*s1CC+2*s2CC] - WA1_[oWA1+I-1]*CC_[oCC+I+K*s1CC+2*s2CC-1]
                        CH_[oCH+I+s1CH+K*s2CH] = CC_[oCC+I+K*s1CC+s2CC] + TI2
                        CH_[oCH+IC+2*s1CH+K*s2CH] = TI2 - CC_[oCC+I+K*s1CC+s2CC]
                        CH_[oCH+I+s1CH+K*s2CH-1] = CC_[oCC+I+K*s1CC+s2CC-1] + TR2
                        CH_[oCH+IC+2*s1CH+K*s2CH-1] = CC_[oCC+I+K*s1CC+s2CC-1] - TR2
            else:
                for I in range(3, IDO + 1, 2):
                    IC = IDP2 - I
                    for K in range(1, L1 + 1):
                        TR2 = WA1_[oWA1+I-2]*CC_[oCC+I+K*s1CC+2*s2CC-1] + WA1_[oWA1+I-1]*CC_[oCC+I+K*s1CC+2*s2CC]
                        TI2 = WA1_[oWA1+I-2]*CC_[oCC+I+K*s1CC+2*s2CC] - WA1_[oWA1+I-1]*CC_[oCC+I+K*s1CC+2*s2CC-1]
                        CH_[oCH+I+s1CH+K*s2CH] = CC_[oCC+I+K*s1CC+s2CC] + TI2
                        CH_[oCH+IC+2*s1CH+K*s2CH] = TI2 - CC_[oCC+I+K*s1CC+s2CC]
                        CH_[oCH+I+s1CH+K*s2CH-1] = CC_[oCC+I+K*s1CC+s2CC-1] + TR2
                        CH_[oCH+IC+2*s1CH+K*s2CH-1] = CC_[oCC+I+K*s1CC+s2CC-1] - TR2
            if _imod(IDO, 2) == 1:
                return
            _p1 = 105
        if _p1 == 105:
            for K in range(1, L1 + 1):
                CH_[oCH+2*s1CH+K*s2CH+1] = -CC_[oCC+IDO+K*s1CC+2*s2CC]
                CH_[oCH+IDO+s1CH+K*s2CH] = CC_[oCC+IDO+K*s1CC+s2CC]
            _p1 = 107
        if _p1 == 107:
            return
        break
