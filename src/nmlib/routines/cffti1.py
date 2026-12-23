from .._rt import _idiv, atan, cos, sin

NTRYH = [3, 4, 2, 5]

def cffti1(_N, _WA, _IFAC):
    """Initialize a real and an integer work array for CFFTF1 and CFFTB1."""
    N = _N[0][_N[1]]
    NL = NF = J = NTRY = NQ = NR = I = IB = L1 = K1 = IP = LD = 0
    L2 = IDO = IDOT = IPM = I1 = 0
    TPI = ARGH = FI = ARGLD = ARG = 0.0
    WA_, oWA_ = _WA
    oWA = oWA_ - 1
    IFAC_, oIFAC_ = _IFAC
    oIFAC = oIFAC_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            NL = N
            NF = 0
            J = 0
            _p1 = 101
        if _p1 == 101:
            J = J + 1
            _t2 = J - 4
            if _t2 <= 0:
                _p1 = 102
                continue
            _p1 = 103
            continue
        if _p1 == 102:
            NTRY = NTRYH[J-1]
            _p1 = 104
            continue
        if _p1 == 103:
            NTRY = NTRY + 2
            _p1 = 104
        if _p1 == 104:
            NQ = _idiv(NL, NTRY)
            NR = NL - NTRY*NQ
            _t3 = NR
            if _t3 < 0:
                _p1 = 101
                continue
            if _t3 == 0:
                _p1 = 105
                continue
            _p1 = 101
            continue
        if _p1 == 105:
            NF = NF + 1
            IFAC_[oIFAC+NF+2] = NTRY
            NL = NQ
            if NTRY == 2:
                if NF == 1:
                    _p1 = 107
                    continue
                _r4 = range(2, NF + 1)
                for I in _r4:
                    IB = NF - I + 2
                    IFAC_[oIFAC+IB+2] = IFAC_[oIFAC+IB+1]
                else: I = _r4.start + len(_r4)*_r4.step
                IFAC_[oIFAC+3] = 2
            _p1 = 107
        if _p1 == 107:
            if NL != 1:
                _p1 = 104
                continue
            IFAC_[oIFAC+1] = N
            IFAC_[oIFAC+2] = NF
            TPI = 8.0*atan(1.0)
            ARGH = TPI/N
            I = 2
            L1 = 1
            for K1 in range(1, NF + 1):
                IP = IFAC_[oIFAC+K1+2]
                LD = 0
                L2 = L1*IP
                IDO = _idiv(N, L2)
                IDOT = IDO + IDO + 2
                IPM = IP - 1
                _r5 = range(1, IPM + 1)
                for J in _r5:
                    I1 = I
                    WA_[oWA+I-1] = 1.0
                    WA_[oWA+I] = 0.0
                    LD = LD + L1
                    FI = 0.0
                    ARGLD = LD*ARGH
                    for II in range(4, IDOT + 1, 2):
                        I = I + 2
                        FI = FI + 1.0
                        ARG = FI*ARGLD
                        WA_[oWA+I-1] = cos(ARG)
                        WA_[oWA+I] = sin(ARG)
                    if not IP <= 5:
                        WA_[oWA+I1-1] = WA_[oWA+I-1]
                        WA_[oWA+I1] = WA_[oWA+I]
                else: J = _r5.start + len(_r5)*_r5.step
                L1 = L2
            return
        break
