from .._rt import _sign
from .cdntp import cdntp

def cdzro(_AE, _F, _H, _N, _NQ, _IROOT, _RE, _T, _YH, _UROUND, _B, _C, _FB, _FC, _Y):
    """CDZRO searches for a zero of a function F(N, T, Y, IROOT) between the given values B and C until the width of the interval (B, C) has collapsed to within a tolerance specified by the stopping criterion, ABS(B - C) .LE. 2.*(RW*ABS(B) + AE)."""
    AE = _AE[0][_AE[1]]
    H = _H[0][_H[1]]
    N_, oN = _N
    NQ = _NQ[0][_NQ[1]]
    IROOT_, oIROOT = _IROOT
    RE = _RE[0][_RE[1]]
    T = _T[0][_T[1]]
    UROUND = _UROUND[0][_UROUND[1]]
    B_, oB = _B
    C_, oC = _C
    FB_, oFB = _FB
    FC_, oFC = _FC
    IC = KOUNT = 0
    A = ACBS = ACMB = CMB = ER = FA = P = Q = RW = TOL = 0.0
    YH_, oYH_ = _YH
    s1YH = N_[oN]
    oYH = oYH_ - s1YH - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    _j = 0
    ER = 4.0*UROUND
    RW = max(RE, ER)
    IC = 0
    ACBS = abs(B_[oB] - C_[oC])
    A = C_[oC]
    FA = FC_[oFC]
    KOUNT = 0
    while True:
        _p1 = 0
        while True:
            if _p1 == 0:
                if abs(FC_[oFC]) < abs(FB_[oFB]):
                    A = B_[oB]
                    FA = FB_[oFB]
                    B_[oB] = C_[oC]
                    FB_[oFB] = FC_[oFC]
                    C_[oC] = A
                    FC_[oFC] = FA
                CMB = 0.5*(C_[oC] - B_[oB])
                ACMB = abs(CMB)
                TOL = RW*abs(B_[oB]) + AE
                if ACMB <= TOL:
                    return
                if KOUNT > 50:
                    return
                P = (B_[oB] - A)*FB_[oFB]
                Q = FA - FB_[oFB]
                if P < 0.0:
                    P = -P
                    Q = -Q
                A = B_[oB]
                FA = FB_[oFB]
                IC = IC + 1
                if IC >= 4:
                    if 8.0*ACMB >= ACBS:
                        B_[oB] = 0.5*(C_[oC] + B_[oB])
                        _p1 = 20
                        continue
                    IC = 0
                ACBS = ACMB
                if P <= abs(Q)*TOL:
                    B_[oB] = B_[oB] + _sign(TOL, CMB)
                elif P < CMB*Q:
                    B_[oB] = B_[oB] + P/Q
                else:
                    B_[oB] = 0.5*(C_[oC] + B_[oB])
                _p1 = 20
            if _p1 == 20:
                cdntp(_H, ([0], 0), _N, _NQ, _T, _B, _YH, _Y)
                FB_[oFB] = _F(_N, _B, _Y, _IROOT)
                if N_[oN] == 0:
                    return
                if FB_[oFB] == 0.0:
                    return
                KOUNT = KOUNT + 1
                if _sign(1.0, FB_[oFB]) == _sign(1.0, FC_[oFC]):
                    C_[oC] = A
                    FC_[oFC] = FA
                _j = 10
                break
            break
        if _j:
            _j = 0; continue
        break
