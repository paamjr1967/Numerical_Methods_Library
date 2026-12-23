from .._rt import sqrt
from .daxpy import daxpy
from .ddot import ddot
from .dswap import dswap

def dh12(_MODE, _LPIVOT, _L1, _M, _U, _IUE, _UP, _C, _ICE, _ICV, _NCV):
    """Subsidiary to DHFTI, DLSEI and DWNNLS"""
    MODE = _MODE[0][_MODE[1]]
    LPIVOT = _LPIVOT[0][_LPIVOT[1]]
    L1 = _L1[0][_L1[1]]
    M = _M[0][_M[1]]
    IUE = _IUE[0][_IUE[1]]
    UP_, oUP = _UP
    ICE = _ICE[0][_ICE[1]]
    ICV = _ICV[0][_ICV[1]]
    NCV = _NCV[0][_NCV[1]]
    I = I2 = I3 = I4 = INCR = J = KL1 = KL2 = KLP = L1M1 = MML1P2 = 0
    B = CL = CLINV = ONE = UL1M1 = SM = 0.0
    U_, oU_ = _U
    s1U = IUE
    oU = oU_ - s1U - 1
    C_, oC_ = _C
    oC = oC_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            ONE = 1.0
            if 0 >= LPIVOT or LPIVOT >= L1 or L1 > M:
                return
            CL = abs(U_[oU+LPIVOT*s1U+1])
            if MODE != 2:
                for J in range(L1, M + 1):
                    CL = max(abs(U_[oU+J*s1U+1]), CL)
                if not CL > 0.0:
                    return
                CLINV = ONE/CL
                SM = (U_[oU+LPIVOT*s1U+1]*CLINV)**2
                for J in range(L1, M + 1):
                    SM = SM + (U_[oU+J*s1U+1]*CLINV)**2
                CL = CL*sqrt(SM)
                if U_[oU+LPIVOT*s1U+1] > 0.0:
                    CL = -CL
                UP_[oUP] = U_[oU+LPIVOT*s1U+1] - CL
                U_[oU+LPIVOT*s1U+1] = CL
            else:
                if CL > 0.0:
                    _p1 = 50
                    continue
                return
            _p1 = 50
        if _p1 == 50:
            if NCV <= 0:
                return
            B = UP_[oUP]*U_[oU+LPIVOT*s1U+1]
            if not B < 0.0:
                return
            B = ONE/B
            MML1P2 = M - L1 + 2
            if not MML1P2 <= 20:
                L1M1 = L1 - 1
                KL1 = 1 + (L1M1 - 1)*ICE
                KL2 = KL1
                KLP = 1 + (LPIVOT - 1)*ICE
                UL1M1 = U_[oU+L1M1*s1U+1]
                U_[oU+L1M1*s1U+1] = UP_[oUP]
                if LPIVOT != L1M1:
                    dswap(_NCV, (C_, oC+KL1), _ICV, (C_, oC+KLP), _ICV)
                for J in range(1, NCV + 1):
                    SM = ddot(([MML1P2], 0), (U_, oU+L1M1*s1U+1), _IUE, (C_, oC+KL1), _ICE)
                    SM = SM*B
                    daxpy(([MML1P2], 0), ([SM], 0), (U_, oU+L1M1*s1U+1), _IUE, (C_, oC+KL1), _ICE)
                    KL1 = KL1 + ICV
                U_[oU+L1M1*s1U+1] = UL1M1
                if LPIVOT == L1M1:
                    return
                KL1 = KL2
                dswap(_NCV, (C_, oC+KL1), _ICV, (C_, oC+KLP), _ICV)
                return
            I2 = 1 - ICV + ICE*(LPIVOT - 1)
            INCR = ICE*(L1 - LPIVOT)
            for J in range(1, NCV + 1):
                I2 = I2 + ICV
                I3 = I2 + INCR
                I4 = I3
                SM = C_[oC+I2]*UP_[oUP]
                for I in range(L1, M + 1):
                    SM = SM + C_[oC+I3]*U_[oU+I*s1U+1]
                    I3 = I3 + ICE
                if SM != 0.0:
                    SM = SM*B
                    C_[oC+I2] = C_[oC+I2] + SM*UP_[oUP]
                    for I in range(L1, M + 1):
                        C_[oC+I4] = C_[oC+I4] + SM*U_[oU+I*s1U+1]
                        I4 = I4 + ICE
            return
        break
