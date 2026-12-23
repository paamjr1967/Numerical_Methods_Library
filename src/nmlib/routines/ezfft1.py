from .._rt import _idiv, atan, cos, sin

NTRYH = [4, 2, 3, 5]

def ezfft1(_N, _WA, _IFAC):
    """EZFFTI calls EZFFT1 with appropriate work array partitioning."""
    N = _N[0][_N[1]]
    TPI = ARGH = ARG1 = CH1 = SH1 = DCH1 = DSH1 = CH1H = 0.0
    NL = NF = J = NTRY = NQ = NR = I = IB = IS = NFM1 = L1 = K1 = 0
    IP = L2 = IDO = IPM = 0
    WA_, oWA_ = _WA
    oWA = oWA_ - 1
    IFAC_, oIFAC_ = _IFAC
    oIFAC = oIFAC_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            TPI = 8.0*atan(1.0)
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
            ARGH = TPI/N
            IS = 0
            NFM1 = NF - 1
            L1 = 1
            if NFM1 == 0:
                return
            for K1 in range(1, NFM1 + 1):
                IP = IFAC_[oIFAC+K1+2]
                L2 = L1*IP
                IDO = _idiv(N, L2)
                IPM = IP - 1
                ARG1 = L1*ARGH
                CH1 = 1.0
                SH1 = 0.0
                DCH1 = cos(ARG1)
                DSH1 = sin(ARG1)
                _r5 = range(1, IPM + 1)
                for J in _r5:
                    CH1H = DCH1*CH1 - DSH1*SH1
                    SH1 = DCH1*SH1 + DSH1*CH1
                    CH1 = CH1H
                    I = IS + 2
                    WA_[oWA+I-1] = CH1
                    WA_[oWA+I] = SH1
                    if not IDO < 5:
                        for II in range(5, IDO + 1, 2):
                            I = I + 2
                            WA_[oWA+I-1] = CH1*WA_[oWA+I-3] - SH1*WA_[oWA+I-2]
                            WA_[oWA+I] = CH1*WA_[oWA+I-2] + SH1*WA_[oWA+I-3]
                    IS = IS + IDO
                else: J = _r5.start + len(_r5)*_r5.step
                L1 = L2
            return
        break
