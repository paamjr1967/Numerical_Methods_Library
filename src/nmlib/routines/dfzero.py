from .._rt import _sign
from .d1mach import d1mach

def dfzero(_F, _B, _C, _R, _RE, _AE, _IFLAG):
    """Search for a zero of a function F(X) in a given interval (B,C).  It is designed primarily for problems where F(B) and F(C) have opposite signs."""
    B_, oB = _B
    C_, oC = _C
    R = _R[0][_R[1]]
    RE = _RE[0][_RE[1]]
    AE = _AE[0][_AE[1]]
    IFLAG_, oIFLAG = _IFLAG
    T_ = [0.0]
    A = ACBS = ACMB = AW = CMB = ER = FA = FB = FC = FX = FZ = P = 0.0
    Q = RW = TOL = Z = 0.0
    IC = KOUNT = 0
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            ER = 2.0*d1mach(([4], 0))
            Z = R
            if R <= min(B_[oB], C_[oC]) or R >= max(B_[oB], C_[oC]):
                Z = C_[oC]
            RW = max(RE, ER)
            AW = max(AE, 0.0)
            IC = 0
            T_[0] = Z
            FZ = _F((T_, 0))
            FC = FZ
            T_[0] = B_[oB]
            FB = _F((T_, 0))
            KOUNT = 2
            if _sign(1.0, FZ) != _sign(1.0, FB):
                C_[oC] = Z
            else:
                if Z == C_[oC]:
                    _p1 = 2
                    continue
                T_[0] = C_[oC]
                FC = _F((T_, 0))
                KOUNT = 3
                if _sign(1.0, FZ) == _sign(1.0, FC):
                    _p1 = 2
                    continue
                B_[oB] = Z
                FB = FZ
            _p1 = 2
        if _p1 == 2:
            A = C_[oC]
            FA = FC
            ACBS = abs(B_[oB] - C_[oC])
            FX = max(abs(FB), abs(FC))
            while True:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if not abs(FC) >= abs(FB):
                            A = B_[oB]
                            FA = FB
                            B_[oB] = C_[oC]
                            FB = FC
                            C_[oC] = A
                            FC = FA
                        CMB = 0.5*(C_[oC] - B_[oB])
                        ACMB = abs(CMB)
                        TOL = RW*abs(B_[oB]) + AW
                        if ACMB <= TOL:
                            if _sign(1.0, FB) == _sign(1.0, FC):
                                IFLAG_[oIFLAG] = 4
                                return
                            if abs(FB) > FX:
                                IFLAG_[oIFLAG] = 3
                                return
                            IFLAG_[oIFLAG] = 1
                            return
                        if FB == 0.0:
                            IFLAG_[oIFLAG] = 2
                            return
                        if KOUNT >= 500:
                            IFLAG_[oIFLAG] = 5
                            return
                        P = (B_[oB] - A)*FB
                        Q = FA - FB
                        if not P >= 0.0:
                            P = -P
                            Q = -Q
                        A = B_[oB]
                        FA = FB
                        IC = IC + 1
                        if not IC < 4:
                            if 8.0*ACMB >= ACBS:
                                _p2 = 8
                                continue
                            IC = 0
                            ACBS = ACMB
                        if not P > abs(Q)*TOL:
                            B_[oB] = B_[oB] + _sign(TOL, CMB)
                            _p2 = 9
                            continue
                        if not P >= CMB*Q:
                            B_[oB] = B_[oB] + P/Q
                            _p2 = 9
                            continue
                        _p2 = 8
                    if _p2 == 8:
                        B_[oB] = B_[oB] + CMB
                        _p2 = 9
                    if _p2 == 9:
                        T_[0] = B_[oB]
                        FB = _F((T_, 0))
                        KOUNT = KOUNT + 1
                        if _sign(1.0, FB) != _sign(1.0, FC):
                            _j = 3
                            break
                        C_[oC] = A
                        FC = FA
                        _j = 3
                        break
                    break
                if _j:
                    _j = 0; continue
                break
        break
