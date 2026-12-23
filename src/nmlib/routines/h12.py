from .._rt import sqrt
from .saxpy import saxpy
from .sdot import sdot
from .sswap import sswap

def h12(_MODE, _LPIVOT, _L1, _M, _U, _IUE, _UP, _C, _ICE, _ICV, _NCV):
    """Subsidiary to HFTI, LSEI and WNNLS"""
    MODE = _MODE[0][_MODE[1]]
    LPIVOT = _LPIVOT[0][_LPIVOT[1]]
    L1 = _L1[0][_L1[1]]
    M = _M[0][_M[1]]
    IUE = _IUE[0][_IUE[1]]
    UP_, oUP = _UP
    ICE = _ICE[0][_ICE[1]]
    ICV = _ICV[0][_ICV[1]]
    NCV = _NCV[0][_NCV[1]]
    ONE = CL = CLINV = SM = B = UL1M1 = 0.0
    J = MML1P2 = I2 = INCR = I3 = I4 = I = L1M1 = KL1 = KL2 = KLP = 0
    U_, oU_ = _U
    s1U = IUE
    oU = oU_ - s1U - 1
    C_, oC_ = _C
    oC = oC_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            ONE = 1.0
            if 0 >= LPIVOT or LPIVOT >= L1 or L1 > M:
                return
            CL = abs(U_[oU+LPIVOT*s1U+1])
            if MODE != 2:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        for J in range(L1, M + 1):
                            CL = max(abs(U_[oU+J*s1U+1]), CL)
                        _t3 = CL
                        if _t3 <= 0:
                            _p1 = 130
                            _j = 130
                            break
                        _p2 = 20
                        continue
                    if _p2 == 20:
                        CLINV = ONE/CL
                        SM = (U_[oU+LPIVOT*s1U+1]*CLINV)**2
                        for J in range(L1, M + 1):
                            SM = SM + (U_[oU+J*s1U+1]*CLINV)**2
                        CL = CL*sqrt(SM)
                        _t4 = U_[oU+LPIVOT*s1U+1]
                        if _t4 <= 0:
                            _p2 = 50
                            continue
                        _p2 = 40
                        continue
                    if _p2 == 40:
                        CL = -CL
                        _p2 = 50
                    if _p2 == 50:
                        UP_[oUP] = U_[oU+LPIVOT*s1U+1] - CL
                        U_[oU+LPIVOT*s1U+1] = CL
                    break
                if _j:
                    _j = 0; continue
            else:
                _t5 = CL
                if _t5 <= 0:
                    _p1 = 130
                    continue
                _p1 = 70
                continue
            _p1 = 70
        if _p1 == 70:
            if NCV <= 0:
                return
            B = UP_[oUP]*U_[oU+LPIVOT*s1U+1]
            _t6 = B
            if _t6 < 0:
                _p1 = 80
                continue
            _p1 = 130
            continue
        if _p1 == 80:
            B = ONE/B
            MML1P2 = M - L1 + 2
            if MML1P2 > 20:
                _p1 = 140
                continue
            I2 = 1 - ICV + ICE*(LPIVOT - 1)
            INCR = ICE*(L1 - LPIVOT)
            for J in range(1, NCV + 1):
                _p7 = 0
                while True:
                    if _p7 == 0:
                        I2 = I2 + ICV
                        I3 = I2 + INCR
                        I4 = I3
                        SM = C_[oC+I2]*UP_[oUP]
                        for I in range(L1, M + 1):
                            SM = SM + C_[oC+I3]*U_[oU+I*s1U+1]
                            I3 = I3 + ICE
                        _t8 = SM
                        if _t8 < 0:
                            _p7 = 100
                            continue
                        if _t8 == 0:
                            _j = 120
                            break
                        _p7 = 100
                        continue
                    if _p7 == 100:
                        SM = SM*B
                        C_[oC+I2] = C_[oC+I2] + SM*UP_[oUP]
                        for I in range(L1, M + 1):
                            C_[oC+I4] = C_[oC+I4] + SM*U_[oU+I*s1U+1]
                            I4 = I4 + ICE
                    break
                if _j:
                    _j = 0; continue
            _p1 = 130
        if _p1 == 130:
            return
        if _p1 == 140:
            L1M1 = L1 - 1
            KL1 = 1 + (L1M1 - 1)*ICE
            KL2 = KL1
            KLP = 1 + (LPIVOT - 1)*ICE
            UL1M1 = U_[oU+L1M1*s1U+1]
            U_[oU+L1M1*s1U+1] = UP_[oUP]
            if LPIVOT != L1M1:
                sswap(_NCV, (C_, oC+KL1), _ICV, (C_, oC+KLP), _ICV)
            for J in range(1, NCV + 1):
                SM = sdot(([MML1P2], 0), (U_, oU+L1M1*s1U+1), _IUE, (C_, oC+KL1), _ICE)
                SM = SM*B
                saxpy(([MML1P2], 0), ([SM], 0), (U_, oU+L1M1*s1U+1), _IUE, (C_, oC+KL1), _ICE)
                KL1 = KL1 + ICV
            U_[oU+L1M1*s1U+1] = UL1M1
            if LPIVOT == L1M1:
                return
            KL1 = KL2
            sswap(_NCV, (C_, oC+KL1), _ICV, (C_, oC+KLP), _ICV)
            return
        break
