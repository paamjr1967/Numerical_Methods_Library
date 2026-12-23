from .._rt import _idiv
from .radb2 import radb2
from .radb3 import radb3
from .radb4 import radb4
from .radb5 import radb5
from .radbg import radbg

def rfftb1(_N, _C, _CH, _WA, _IFAC):
    """Compute the backward fast Fourier transform of a real coefficient array."""
    N = _N[0][_N[1]]
    NF = NA = L1 = IW = K1 = IP = L2 = IDO = IDL1 = IX2 = IX3 = IX4 = 0
    I = 0
    C_, oC_ = _C
    oC = oC_ - 1
    CH_, oCH_ = _CH
    oCH = oCH_ - 1
    WA_, oWA_ = _WA
    oWA = oWA_ - 1
    IFAC_, oIFAC_ = _IFAC
    oIFAC = oIFAC_ - 1
    NF = IFAC_[oIFAC+2]
    NA = 0
    L1 = 1
    IW = 1
    for K1 in range(1, NF + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                IP = IFAC_[oIFAC+K1+2]
                L2 = IP*L1
                IDO = _idiv(N, L2)
                IDL1 = IDO*L1
                if IP == 4:
                    IX2 = IW + IDO
                    IX3 = IX2 + IDO
                    if NA == 0:
                        radb4(([IDO], 0), ([L1], 0), _C, _CH, (WA_, oWA+IW), (WA_, oWA+IX2), (WA_, oWA+IX3))
                    else:
                        radb4(([IDO], 0), ([L1], 0), _CH, _C, (WA_, oWA+IW), (WA_, oWA+IX2), (WA_, oWA+IX3))
                    NA = 1 - NA
                else:
                    if IP == 2:
                        if NA == 0:
                            radb2(([IDO], 0), ([L1], 0), _C, _CH, (WA_, oWA+IW))
                        else:
                            radb2(([IDO], 0), ([L1], 0), _CH, _C, (WA_, oWA+IW))
                        NA = 1 - NA
                        _p1 = 115
                        continue
                    if IP == 3:
                        IX2 = IW + IDO
                        if NA == 0:
                            radb3(([IDO], 0), ([L1], 0), _C, _CH, (WA_, oWA+IW), (WA_, oWA+IX2))
                        else:
                            radb3(([IDO], 0), ([L1], 0), _CH, _C, (WA_, oWA+IW), (WA_, oWA+IX2))
                        NA = 1 - NA
                        _p1 = 115
                        continue
                    if IP == 5:
                        IX2 = IW + IDO
                        IX3 = IX2 + IDO
                        IX4 = IX3 + IDO
                        if NA == 0:
                            radb5(([IDO], 0), ([L1], 0), _C, _CH, (WA_, oWA+IW), (WA_, oWA+IX2), (WA_, oWA+IX3), (WA_, oWA+IX4))
                        else:
                            radb5(([IDO], 0), ([L1], 0), _CH, _C, (WA_, oWA+IW), (WA_, oWA+IX2), (WA_, oWA+IX3), (WA_, oWA+IX4))
                        NA = 1 - NA
                        _p1 = 115
                        continue
                    if NA == 0:
                        radbg(([IDO], 0), ([IP], 0), ([L1], 0), ([IDL1], 0), _C, _C, _C, _CH, _CH, (WA_, oWA+IW))
                    else:
                        radbg(([IDO], 0), ([IP], 0), ([L1], 0), ([IDL1], 0), _CH, _CH, _CH, _C, _C, (WA_, oWA+IW))
                    if IDO == 1:
                        NA = 1 - NA
                _p1 = 115
            if _p1 == 115:
                L1 = L2
                IW = IW + (IP - 1)*IDO
            break
    if NA == 0:
        return
    for I in range(1, N + 1):
        C_[oC+I] = CH_[oCH+I]
    return
