from .._rt import _idiv
from .radf2 import radf2
from .radf3 import radf3
from .radf4 import radf4
from .radf5 import radf5
from .radfg import radfg

def rfftf1(_N, _C, _CH, _WA, _IFAC):
    """Compute the forward transform of a real, periodic sequence."""
    N = _N[0][_N[1]]
    NF = NA = L2 = IW = K1 = KH = IP = L1 = IDO = IDL1 = IX2 = IX3 = 0
    IX4 = I = 0
    C_, oC_ = _C
    oC = oC_ - 1
    CH_, oCH_ = _CH
    oCH = oCH_ - 1
    WA_, oWA_ = _WA
    oWA = oWA_ - 1
    IFAC_, oIFAC_ = _IFAC
    oIFAC = oIFAC_ - 1
    NF = IFAC_[oIFAC+2]
    NA = 1
    L2 = N
    IW = N
    for K1 in range(1, NF + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                KH = NF - K1
                IP = IFAC_[oIFAC+KH+3]
                L1 = _idiv(L2, IP)
                IDO = _idiv(N, L2)
                IDL1 = IDO*L1
                IW = IW - (IP - 1)*IDO
                NA = 1 - NA
                if IP == 4:
                    IX2 = IW + IDO
                    IX3 = IX2 + IDO
                    if NA == 0:
                        radf4(([IDO], 0), ([L1], 0), _C, _CH, (WA_, oWA+IW), (WA_, oWA+IX2), (WA_, oWA+IX3))
                        _p1 = 110
                        continue
                    radf4(([IDO], 0), ([L1], 0), _CH, _C, (WA_, oWA+IW), (WA_, oWA+IX2), (WA_, oWA+IX3))
                else:
                    if IP == 2:
                        if NA == 0:
                            radf2(([IDO], 0), ([L1], 0), _C, _CH, (WA_, oWA+IW))
                            _p1 = 110
                            continue
                        radf2(([IDO], 0), ([L1], 0), _CH, _C, (WA_, oWA+IW))
                        _p1 = 110
                        continue
                    if IP == 3:
                        IX2 = IW + IDO
                        if NA == 0:
                            radf3(([IDO], 0), ([L1], 0), _C, _CH, (WA_, oWA+IW), (WA_, oWA+IX2))
                            _p1 = 110
                            continue
                        radf3(([IDO], 0), ([L1], 0), _CH, _C, (WA_, oWA+IW), (WA_, oWA+IX2))
                        _p1 = 110
                        continue
                    if IP == 5:
                        IX2 = IW + IDO
                        IX3 = IX2 + IDO
                        IX4 = IX3 + IDO
                        if NA == 0:
                            radf5(([IDO], 0), ([L1], 0), _C, _CH, (WA_, oWA+IW), (WA_, oWA+IX2), (WA_, oWA+IX3), (WA_, oWA+IX4))
                            _p1 = 110
                            continue
                        radf5(([IDO], 0), ([L1], 0), _CH, _C, (WA_, oWA+IW), (WA_, oWA+IX2), (WA_, oWA+IX3), (WA_, oWA+IX4))
                        _p1 = 110
                        continue
                    if IDO == 1:
                        NA = 1 - NA
                    if NA == 0:
                        radfg(([IDO], 0), ([IP], 0), ([L1], 0), ([IDL1], 0), _C, _C, _C, _CH, _CH, (WA_, oWA+IW))
                        NA = 1
                        _p1 = 110
                        continue
                    radfg(([IDO], 0), ([IP], 0), ([L1], 0), ([IDL1], 0), _CH, _CH, _CH, _C, _C, (WA_, oWA+IW))
                    NA = 0
                _p1 = 110
            if _p1 == 110:
                L2 = L1
            break
    if NA == 1:
        return
    for I in range(1, N + 1):
        C_[oC+I] = CH_[oCH+I]
    return
