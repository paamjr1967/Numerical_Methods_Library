from .._rt import _imod, cos, sin, sqrt
from .cbinu import cbinu
from .i1mach import i1mach
from .r1mach import r1mach

CONE = complex(1.0, 0.0)
PI = 3.141592653589793

def cbesi(_Z, _FNU, _KODE, _N, _CY, _NZ, _IERR):
    """Compute a sequence of the Bessel functions I(a,z) for complex argument z and real nonnegative orders a=b,b+1, b+2,... where b>0.  A scaling option is available to help avoid overflow."""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    IERR_, oIERR = _IERR
    CSGN = ZN = complex(0.0, 0.0)
    AA = ALIM = ARG = DIG = ELIM = FNUL = RL = R1M5 = S1 = S2 = TOL = XX = 0.0
    YY = AZ = FN = BB = ASCLE = RTOL = ATOL = 0.0
    I = INU = K = K1 = K2 = NN = 0
    CY_, oCY_ = _CY
    oCY = oCY_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 0
            NZ_[oNZ] = 0
            if FNU < 0.0:
                IERR_[oIERR] = 1
            if KODE < 1 or KODE > 2:
                IERR_[oIERR] = 1
            if N < 1:
                IERR_[oIERR] = 1
            if IERR_[oIERR] != 0:
                return
            XX = Z.real
            YY = Z.imag
            TOL = max(r1mach(([4], 0)), 1e-18)
            K1 = i1mach(([12], 0))
            K2 = i1mach(([13], 0))
            R1M5 = r1mach(([5], 0))
            K = min(abs(K1), abs(K2))
            ELIM = 2.303*(K*R1M5 - 3.0)
            K1 = i1mach(([11], 0)) - 1
            AA = R1M5*K1
            DIG = min(AA, 18.0)
            AA = AA*2.303
            ALIM = ELIM + max(-AA, -41.45)
            RL = 1.2*DIG + 3.0
            FNUL = 10.0 + 6.0*(DIG - 3.0)
            AZ = abs(Z)
            AA = 0.5/TOL
            BB = i1mach(([9], 0))*0.5
            AA = min(AA, BB)
            if not AZ > AA:
                FN = FNU + (N - 1)
                if FN > AA:
                    _p1 = 140
                    continue
                AA = sqrt(AA)
                if AZ > AA:
                    IERR_[oIERR] = 3
                if FN > AA:
                    IERR_[oIERR] = 3
                ZN = Z
                CSGN = CONE
                if not XX >= 0.0:
                    ZN = -Z
                    INU = int(FNU)
                    ARG = (FNU - INU)*PI
                    if YY < 0.0:
                        ARG = -ARG
                    S1 = cos(ARG)
                    S2 = sin(ARG)
                    CSGN = complex(S1, S2)
                    if _imod(INU, 2) == 1:
                        CSGN = -CSGN
                cbinu(([ZN], 0), _FNU, _KODE, _N, _CY, _NZ, ([RL], 0), ([FNUL], 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                if NZ_[oNZ] < 0:
                    if NZ_[oNZ] == -2:
                        NZ_[oNZ] = 0
                        IERR_[oIERR] = 5
                        return
                    NZ_[oNZ] = 0
                    IERR_[oIERR] = 2
                    return
                if XX >= 0.0:
                    return
                NN = N - NZ_[oNZ]
                if NN == 0:
                    return
                RTOL = 1.0/TOL
                ASCLE = r1mach(([1], 0))*RTOL*1000.0
                for I in range(1, NN + 1):
                    ZN = CY_[oCY+I]
                    AA = ZN.real
                    BB = ZN.imag
                    ATOL = 1.0
                    if not max(abs(AA), abs(BB)) > ASCLE:
                        ZN = ZN*complex(RTOL, 0.0)
                        ATOL = TOL
                    ZN = ZN*CSGN
                    CY_[oCY+I] = ZN*complex(ATOL, 0.0)
                    CSGN = -CSGN
                return
            _p1 = 140
        if _p1 == 140:
            NZ_[oNZ] = 0
            IERR_[oIERR] = 4
            return
        break
