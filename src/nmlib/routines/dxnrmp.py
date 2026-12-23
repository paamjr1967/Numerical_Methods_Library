from .._rt import _imod, atan, cos, log10, sin, sqrt
from .dxadd import dxadd
from .dxadj import dxadj
from .dxred import dxred
from .dxset import dxset
from .xermsg import xermsg

def dxnrmp(_NU, _MU1, _MU2, _DARG, _MODE, _DPN, _IPN, _ISIG, _IERROR):
    """Compute normalized Legendre polynomials."""
    NU = _NU[0][_NU[1]]
    MU1 = _MU1[0][_MU1[1]]
    MU2 = _MU2[0][_MU2[1]]
    DARG = _DARG[0][_DARG[1]]
    MODE = _MODE[0][_MODE[1]]
    ISIG_, oISIG = _ISIG
    IERROR_, oIERROR = _IERROR
    P_ = [0.0]
    P2_ = [0.0]
    IP2_ = [0]
    IP_ = [0]
    C1 = C2 = P1 = P3 = S = SX = T = TX = X = DK = 0.0
    MU = I = IP1 = K = 0
    DPN_, oDPN_ = _DPN
    oDPN = oDPN_ - 1
    IPN_, oIPN_ = _IPN
    oIPN = oIPN_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERROR_[oIERROR] = 0
            dxset(([0], 0), ([0], 0), ([0.0], 0), ([0], 0), _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            if NU < 0:
                xermsg((['SLATEC'], 0), (['DXNRMP'], 0), (['NU, MU1, MU2 or MODE not valid'], 0), ([212], 0), ([1], 0))
                IERROR_[oIERROR] = 212
                return
            if MU1 < 0:
                xermsg((['SLATEC'], 0), (['DXNRMP'], 0), (['NU, MU1, MU2 or MODE not valid'], 0), ([212], 0), ([1], 0))
                IERROR_[oIERROR] = 212
                return
            if MU1 > MU2:
                xermsg((['SLATEC'], 0), (['DXNRMP'], 0), (['NU, MU1, MU2 or MODE not valid'], 0), ([212], 0), ([1], 0))
                IERROR_[oIERROR] = 212
                return
            if NU != 0:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if MODE < 1 or MODE > 2:
                            xermsg((['SLATEC'], 0), (['DXNRMP'], 0), (['NU, MU1, MU2 or MODE not valid'], 0), ([212], 0), ([1], 0))
                            IERROR_[oIERROR] = 212
                            return
                        _t3 = MODE
                        if _t3 == 1:
                            _p2 = 10
                            continue
                        if _t3 == 2:
                            _p2 = 20
                            continue
                        _p2 = 10
                    if _p2 == 10:
                        if abs(DARG) > 1.0:
                            xermsg((['SLATEC'], 0), (['DXNRMP'], 0), (['DARG out of range'], 0), ([213], 0), ([1], 0))
                            IERROR_[oIERROR] = 213
                            return
                        if abs(DARG) == 1.0:
                            _p1 = 90
                            _j = 90
                            break
                        X = DARG
                        SX = sqrt((1.0 + abs(X))*(0.5 - abs(X) + 0.5))
                        TX = X/SX
                        ISIG_[oISIG] = int(log10(2.0*NU*(5.0 + TX*TX)))
                        _p2 = 30
                        continue
                    if _p2 == 20:
                        if abs(DARG) > 4.0*atan(1.0):
                            xermsg((['SLATEC'], 0), (['DXNRMP'], 0), (['DARG out of range'], 0), ([213], 0), ([1], 0))
                            IERROR_[oIERROR] = 213
                            return
                        if DARG == 0.0:
                            _p1 = 90
                            _j = 90
                            break
                        X = cos(DARG)
                        SX = abs(sin(DARG))
                        TX = X/SX
                        ISIG_[oISIG] = int(log10(2.0*NU*(5.0 + abs(DARG*TX))))
                        _p2 = 30
                    if _p2 == 30:
                        MU = MU2
                        I = MU2 - MU1 + 1
                        while True:
                            if not MU <= NU:
                                DPN_[oDPN+I] = 0.0
                                IPN_[oIPN+I] = 0
                                I = I - 1
                                MU = MU - 1
                                if I > 0:
                                    continue
                                ISIG_[oISIG] = 0
                                return
                            break
                        MU = NU
                        P1 = 0.0
                        IP1 = 0
                        P2_[0] = 1.0
                        IP2_[0] = 0
                        P3 = 0.5
                        DK = 2.0
                        for J in range(1, NU + 1):
                            P3 = (DK + 1.0)/DK*P3
                            P2_[0] = P2_[0]*SX
                            dxadj((P2_, 0), (IP2_, 0), _IERROR)
                            if IERROR_[oIERROR] != 0:
                                return
                            DK = DK + 2.0
                        P2_[0] = P2_[0]*sqrt(P3)
                        dxadj((P2_, 0), (IP2_, 0), _IERROR)
                        if IERROR_[oIERROR] != 0:
                            return
                        S = 2.0*TX
                        T = 1.0/NU
                        if not MU2 < NU:
                            DPN_[oDPN+I] = P2_[0]
                            IPN_[oIPN+I] = IP2_[0]
                            I = I - 1
                            if I == 0:
                                _p1 = 140
                                _j = 140
                                break
                        while True:
                            P_[0] = MU*T
                            C1 = 1.0/sqrt((1.0 - P_[0] + T)*(1.0 + P_[0]))
                            C2 = S*P_[0]*C1*P2_[0]
                            C1 = -(sqrt((1.0 + P_[0] + T)*(1.0 - P_[0]))*C1*P1)
                            dxadd(([C2], 0), (IP2_, 0), ([C1], 0), ([IP1], 0), (P_, 0), (IP_, 0), _IERROR)
                            if IERROR_[oIERROR] != 0:
                                return
                            MU = MU - 1
                            if not MU > MU2:
                                DPN_[oDPN+I] = P_[0]
                                IPN_[oIPN+I] = IP_[0]
                                I = I - 1
                                if I == 0:
                                    _p1 = 140
                                    _j = 140
                                    break
                            P1 = P2_[0]
                            IP1 = IP2_[0]
                            P2_[0] = P_[0]
                            IP2_[0] = IP_[0]
                            if MU <= MU1:
                                _p1 = 140
                                _j = 140
                                break
                            continue
                        if _j: break
                    break
                if _j:
                    _j = 0; continue
            _p1 = 90
        if _p1 == 90:
            K = MU2 - MU1 + 1
            _r4 = range(1, K + 1)
            for I in _r4:
                DPN_[oDPN+I] = 0.0
                IPN_[oIPN+I] = 0
            else: I = _r4.start + len(_r4)*_r4.step
            ISIG_[oISIG] = 0
            if MU1 > 0:
                return
            ISIG_[oISIG] = 1
            DPN_[oDPN+1] = sqrt(NU + 0.5)
            IPN_[oIPN+1] = 0
            if _imod(NU, 2) == 0:
                return
            if MODE == 1 and DARG == 1.0:
                return
            if MODE == 2:
                return
            DPN_[oDPN+1] = -DPN_[oDPN+1]
            return
        if _p1 == 140:
            K = MU2 - MU1 + 1
            _r5 = range(1, K + 1)
            for I in _r5:
                dxred((DPN_, oDPN+I), (IPN_, oIPN+I), _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
            else: I = _r5.start + len(_r5)*_r5.step
            return
        break
