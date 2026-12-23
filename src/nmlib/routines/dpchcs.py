from .dpchst import dpchst
from .dpchsw import dpchsw

FUDGE = 4.0
ONE = 1.0
ZERO = 0.0

def dpchcs(_SWITCH, _N, _H, _SLOPE, _D, _INCFD, _IERR):
    """Adjusts derivative values for DPCHIC"""
    SWITCH = _SWITCH[0][_SWITCH[1]]
    N = _N[0][_N[1]]
    INCFD = _INCFD[0][_INCFD[1]]
    IERR_, oIERR = _IERR
    I = INDX = K = NLESS1 = 0
    DEXT = DFLOC = DFMX = FACT = SLMAX = S1 = S2 = H1 = H2 = 0.0
    H_, oH_ = _H
    oH = oH_ - 1
    SLOPE_, oSLOPE_ = _SLOPE
    oSLOPE = oSLOPE_ - 1
    D_, oD_ = _D
    s1D = INCFD
    oD = oD_ - s1D - 1
    DEL = [0.0, 0.0, 0.0]
    WTAVE = [0.0, 0.0]
    def DPCHSD(S1_f, S2_f, H1_f, H2_f): return H2_f/(H1_f + H2_f)*S1_f + H1_f/(H1_f + H2_f)*S2_f
    _j = 0
    IERR_[oIERR] = 0
    NLESS1 = N - 1
    for I in range(2, NLESS1 + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                _t2 = dpchst((SLOPE_, oSLOPE+I-1), (SLOPE_, oSLOPE+I))
                if _t2 < 0:
                    _p1 = 100
                    continue
                if _t2 == 0:
                    _p1 = 300
                    continue
                _j = 900
                break
            if _p1 == 100:
                if I > 2:
                    if dpchst((SLOPE_, oSLOPE+I-2), (SLOPE_, oSLOPE+I)) > ZERO:
                        _j = 900
                        break
                if I < NLESS1:
                    if dpchst((SLOPE_, oSLOPE+I+1), (SLOPE_, oSLOPE+I-1)) > ZERO:
                        _j = 900
                        break
                DEXT = DPCHSD(SLOPE_[oSLOPE+I-1], SLOPE_[oSLOPE+I], H_[oH+I-1], H_[oH+I])
                _t3 = dpchst(([DEXT], 0), (SLOPE_, oSLOPE+I-1))
                if _t3 < 0:
                    _p1 = 200
                    continue
                if _t3 == 0:
                    _j = 900
                    break
                _p1 = 250
                continue
            if _p1 == 200:
                K = I - 1
                WTAVE[1] = DEXT
                if K > 1:
                    WTAVE[0] = DPCHSD(SLOPE_[oSLOPE+K-1], SLOPE_[oSLOPE+K], H_[oH+K-1], H_[oH+K])
                _p1 = 400
                continue
            if _p1 == 250:
                K = I
                WTAVE[0] = DEXT
                if K < NLESS1:
                    WTAVE[1] = DPCHSD(SLOPE_[oSLOPE+K], SLOPE_[oSLOPE+K+1], H_[oH+K], H_[oH+K+1])
                _p1 = 400
                continue
            if _p1 == 300:
                if I == NLESS1:
                    _j = 900
                    break
                if dpchst((SLOPE_, oSLOPE+I-1), (SLOPE_, oSLOPE+I+1)) >= ZERO:
                    _j = 900
                    break
                K = I
                WTAVE[0] = DPCHSD(SLOPE_[oSLOPE+K-1], SLOPE_[oSLOPE+K], H_[oH+K-1], H_[oH+K])
                WTAVE[1] = DPCHSD(SLOPE_[oSLOPE+K], SLOPE_[oSLOPE+K+1], H_[oH+K], H_[oH+K+1])
                _p1 = 400
            if _p1 == 400:
                SLMAX = abs(SLOPE_[oSLOPE+K])
                if K > 1:
                    SLMAX = max(SLMAX, abs(SLOPE_[oSLOPE+K-1]))
                if K < NLESS1:
                    SLMAX = max(SLMAX, abs(SLOPE_[oSLOPE+K+1]))
                if K > 1:
                    DEL[0] = SLOPE_[oSLOPE+K-1]/SLMAX
                DEL[1] = SLOPE_[oSLOPE+K]/SLMAX
                if K < NLESS1:
                    DEL[2] = SLOPE_[oSLOPE+K+1]/SLMAX
                if K > 1 and K < NLESS1:
                    FACT = FUDGE*abs(DEL[2]*(DEL[0] - DEL[1])*(WTAVE[1]/SLMAX))
                    D_[oD+K*s1D+1] = D_[oD+K*s1D+1] + min(FACT, ONE)*(WTAVE[0] - D_[oD+K*s1D+1])
                    FACT = FUDGE*abs(DEL[0]*(DEL[2] - DEL[1])*(WTAVE[0]/SLMAX))
                    D_[oD+(K + 1)*s1D+1] = D_[oD+(K + 1)*s1D+1] + min(FACT, ONE)*(WTAVE[1] - D_[oD+(K + 1)*s1D+1])
                else:
                    FACT = FUDGE*abs(DEL[1])
                    D_[oD+I*s1D+1] = min(FACT, ONE)*WTAVE[I - K]
                if not SWITCH <= ZERO:
                    DFLOC = H_[oH+K]*abs(SLOPE_[oSLOPE+K])
                    if K > 1:
                        DFLOC = max(DFLOC, H_[oH+K-1]*abs(SLOPE_[oSLOPE+K-1]))
                    if K < NLESS1:
                        DFLOC = max(DFLOC, H_[oH+K+1]*abs(SLOPE_[oSLOPE+K+1]))
                    DFMX = SWITCH*DFLOC
                    INDX = I - K + 1
                    dpchsw(([DFMX], 0), ([INDX], 0), (D_, oD+K*s1D+1), (D_, oD+(K + 1)*s1D+1), (H_, oH+K), (SLOPE_, oSLOPE+K), _IERR)
                    if IERR_[oIERR] != 0:
                        return
            break
        if _j:
            _j = 0; continue
    return
