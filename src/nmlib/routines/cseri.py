from .._rt import clog, cos, exp, sin, sqrt
from .cuchk import cuchk
from .gamln import gamln
from .r1mach import r1mach

CONE = complex(1.0, 0.0)
CZERO = complex(0.0, 0.0)

def cseri(_Z, _FNU, _KODE, _N, _Y, _NZ, _TOL, _ELIM, _ALIM):
    """Subsidiary to CBESI and CBESK"""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    IDUM_ = [0]
    NW_ = [0]
    AK1 = CK = COEF = CRSC = CZ = HZ = RZ = S1 = S2 = complex(0.0, 0.0)
    AA = ACZ = AK = ARM = ASCLE = ATOL = AZ = DFNU = FNUP = RAK1 = RS = RTR1 = 0.0
    S = SS = X = 0.0
    I = IB = IFLAG = IL = K = L = M = NN = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    W = [complex(0.0, 0.0), complex(0.0, 0.0)]
    _j = 0
    NZ_[oNZ] = 0
    AZ = abs(Z)
    if AZ != 0.0:
        X = Z.real
        ARM = 1000.0*r1mach(([1], 0))
        RTR1 = sqrt(ARM)
        CRSC = complex(1.0, 0.0)
        IFLAG = 0
        if not AZ < ARM:
            _p1 = 0
            while True:
                if _p1 == 0:
                    HZ = Z*complex(0.5, 0.0)
                    CZ = CZERO
                    if AZ > RTR1:
                        CZ = HZ*HZ
                    ACZ = abs(CZ)
                    NN = N
                    CK = clog(HZ)
                    _p1 = 10
                if _p1 == 10:
                    DFNU = FNU + (NN - 1)
                    FNUP = DFNU + 1.0
                    AK1 = CK*complex(DFNU, 0.0)
                    AK = gamln(([FNUP], 0), (IDUM_, 0))
                    AK1 = AK1 - complex(AK, 0.0)
                    if KODE == 2:
                        AK1 = AK1 - complex(X, 0.0)
                    RAK1 = AK1.real
                    if RAK1 > -ELIM:
                        _p1 = 30
                        continue
                    _p1 = 20
                if _p1 == 20:
                    NZ_[oNZ] = NZ_[oNZ] + 1
                    Y_[oY+NN] = CZERO
                    if ACZ > DFNU:
                        NZ_[oNZ] = -NZ_[oNZ]
                        return
                    NN = NN - 1
                    if NN == 0:
                        return
                    _p1 = 10
                    continue
                if _p1 == 30:
                    if not RAK1 > -ALIM:
                        IFLAG = 1
                        SS = 1.0/TOL
                        CRSC = complex(TOL, 0.0)
                        ASCLE = ARM*SS
                    AK = AK1.imag
                    AA = exp(RAK1)
                    if IFLAG == 1:
                        AA = AA*SS
                    COEF = complex(AA, 0.0)*complex(cos(AK), sin(AK))
                    ATOL = TOL*ACZ/FNUP
                    IL = min(2, NN)
                    for I in range(1, IL + 1):
                        DFNU = FNU + (NN - I)
                        FNUP = DFNU + 1.0
                        S1 = CONE
                        if not ACZ < TOL*FNUP:
                            AK1 = CONE
                            AK = FNUP + 2.0
                            S = FNUP
                            AA = 2.0
                            while True:
                                RS = 1.0/S
                                AK1 = AK1*CZ*complex(RS, 0.0)
                                S1 = S1 + AK1
                                S = S + AK
                                AK = AK + 2.0
                                AA = AA*ACZ*RS
                                if AA > ATOL:
                                    continue
                                break
                        M = NN - I + 1
                        S2 = S1*COEF
                        W[I-1] = S2
                        if IFLAG != 0:
                            cuchk(([S2], 0), (NW_, 0), ([ASCLE], 0), _TOL)
                            if NW_[0] != 0:
                                _p1 = 20
                                _j = 20
                                break
                        Y_[oY+M] = S2*CRSC
                        if I != IL:
                            COEF = COEF*complex(DFNU, 0.0)/HZ
                    if _j:
                        _j = 0; continue
                    if NN <= 2:
                        return
                    K = NN - 2
                    AK = float(K)
                    RZ = (CONE + CONE)/Z
                    if IFLAG == 1:
                        _p1 = 110
                        continue
                    IB = 3
                    _p1 = 90
                if _p1 == 90:
                    for I in range(IB, NN + 1):
                        Y_[oY+K] = complex(AK + FNU, 0.0)*RZ*Y_[oY+K+1] + Y_[oY+K+2]
                        AK = AK - 1.0
                        K = K - 1
                    return
                if _p1 == 110:
                    S1 = W[0]
                    S2 = W[1]
                    _r2 = range(3, NN + 1)
                    for L in _r2:
                        CK = S2
                        S2 = S1 + complex(AK + FNU, 0.0)*RZ*S2
                        S1 = CK
                        CK = S2*CRSC
                        Y_[oY+K] = CK
                        AK = AK - 1.0
                        K = K - 1
                        if abs(CK) > ASCLE:
                            _p1 = 130
                            _j = 130
                            break
                    else: L = _r2.start + len(_r2)*_r2.step
                    if _j:
                        _j = 0; continue
                    return
                if _p1 == 130:
                    IB = L + 1
                    if IB > NN:
                        return
                    _p1 = 90
                    continue
                break
        NZ_[oNZ] = N
        if FNU == 0.0:
            NZ_[oNZ] = NZ_[oNZ] - 1
    Y_[oY+1] = CZERO
    if FNU == 0.0:
        Y_[oY+1] = CONE
    if N == 1:
        return
    for I in range(2, N + 1):
        Y_[oY+I] = CZERO
    return
