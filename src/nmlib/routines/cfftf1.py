from .._rt import _idiv
from .passf import passf
from .passf2 import passf2
from .passf3 import passf3
from .passf4 import passf4
from .passf5 import passf5

def cfftf1(_N, _C, _CH, _WA, _IFAC):
    """Compute the forward transform of a complex, periodic sequence."""
    N = _N[0][_N[1]]
    NAC_ = [0]
    NF = NA = L1 = IW = K1 = IP = L2 = IDO = IDOT = IDL1 = IX2 = IX3 = 0
    IX4 = N2 = I = 0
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
                IDOT = IDO + IDO
                IDL1 = IDOT*L1
                if IP == 4:
                    IX2 = IW + IDOT
                    IX3 = IX2 + IDOT
                    if NA == 0:
                        passf4(([IDOT], 0), ([L1], 0), _C, _CH, (WA_, oWA+IW), (WA_, oWA+IX2), (WA_, oWA+IX3))
                    else:
                        passf4(([IDOT], 0), ([L1], 0), _CH, _C, (WA_, oWA+IW), (WA_, oWA+IX2), (WA_, oWA+IX3))
                    NA = 1 - NA
                else:
                    if IP == 2:
                        if NA == 0:
                            passf2(([IDOT], 0), ([L1], 0), _C, _CH, (WA_, oWA+IW))
                        else:
                            passf2(([IDOT], 0), ([L1], 0), _CH, _C, (WA_, oWA+IW))
                        NA = 1 - NA
                        _p1 = 115
                        continue
                    if IP == 3:
                        IX2 = IW + IDOT
                        if NA == 0:
                            passf3(([IDOT], 0), ([L1], 0), _C, _CH, (WA_, oWA+IW), (WA_, oWA+IX2))
                        else:
                            passf3(([IDOT], 0), ([L1], 0), _CH, _C, (WA_, oWA+IW), (WA_, oWA+IX2))
                        NA = 1 - NA
                        _p1 = 115
                        continue
                    if IP == 5:
                        IX2 = IW + IDOT
                        IX3 = IX2 + IDOT
                        IX4 = IX3 + IDOT
                        if NA == 0:
                            passf5(([IDOT], 0), ([L1], 0), _C, _CH, (WA_, oWA+IW), (WA_, oWA+IX2), (WA_, oWA+IX3), (WA_, oWA+IX4))
                        else:
                            passf5(([IDOT], 0), ([L1], 0), _CH, _C, (WA_, oWA+IW), (WA_, oWA+IX2), (WA_, oWA+IX3), (WA_, oWA+IX4))
                        NA = 1 - NA
                        _p1 = 115
                        continue
                    if NA == 0:
                        passf((NAC_, 0), ([IDOT], 0), ([IP], 0), ([L1], 0), ([IDL1], 0), _C, _C, _C, _CH, _CH, (WA_, oWA+IW))
                    else:
                        passf((NAC_, 0), ([IDOT], 0), ([IP], 0), ([L1], 0), ([IDL1], 0), _CH, _CH, _CH, _C, _C, (WA_, oWA+IW))
                    if NAC_[0] != 0:
                        NA = 1 - NA
                _p1 = 115
            if _p1 == 115:
                L1 = L2
                IW = IW + (IP - 1)*IDOT
            break
    if NA == 0:
        return
    N2 = N + N
    for I in range(1, N2 + 1):
        C_[oC+I] = CH_[oCH+I]
    return
