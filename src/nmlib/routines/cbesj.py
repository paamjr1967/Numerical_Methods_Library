from .._rt import _idiv, _imod, cos, sin, sqrt
from .cbinu import cbinu
from .i1mach import i1mach
from .r1mach import r1mach

HPI = 1.5707963267948966

def cbesj(_Z, _FNU, _KODE, _N, _CY, _NZ, _IERR):
    """Compute a sequence of the Bessel functions J(a,z) for complex argument z and real nonnegative orders a=b,b+1, b+2,... where b>0.  A scaling option is available to help avoid overflow."""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    IERR_, oIERR = _IERR
    CI = CSGN = ZN = complex(0.0, 0.0)
    AA = ALIM = ARG = DIG = ELIM = FNUL = RL = R1 = R1M5 = R2 = TOL = YY = 0.0
    AZ = FN = BB = ASCLE = RTOL = ATOL = 0.0
    I = INU = INUH = IR = K1 = K2 = NL = K = 0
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
            CI = complex(0.0, 1.0)
            YY = Z.imag
            AZ = abs(Z)
            AA = 0.5/TOL
            BB = i1mach(([9], 0))*0.5
            AA = min(AA, BB)
            FN = FNU + (N - 1)
            if not AZ > AA:
                if FN > AA:
                    _p1 = 140
                    continue
                AA = sqrt(AA)
                if AZ > AA:
                    IERR_[oIERR] = 3
                if FN > AA:
                    IERR_[oIERR] = 3
                INU = int(FNU)
                INUH = _idiv(INU, 2)
                IR = INU - 2*INUH
                ARG = (FNU - (INU - IR))*HPI
                R1 = cos(ARG)
                R2 = sin(ARG)
                CSGN = complex(R1, R2)
                if _imod(INUH, 2) == 1:
                    CSGN = -CSGN
                ZN = -(Z*CI)
                if not YY >= 0.0:
                    ZN = -ZN
                    CSGN = CSGN.conjugate()
                    CI = CI.conjugate()
                cbinu(([ZN], 0), _FNU, _KODE, _N, _CY, _NZ, ([RL], 0), ([FNUL], 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                if NZ_[oNZ] < 0:
                    if NZ_[oNZ] == -2:
                        NZ_[oNZ] = 0
                        IERR_[oIERR] = 5
                        return
                    NZ_[oNZ] = 0
                    IERR_[oIERR] = 2
                    return
                NL = N - NZ_[oNZ]
                if NL == 0:
                    return
                RTOL = 1.0/TOL
                ASCLE = r1mach(([1], 0))*RTOL*1000.0
                for I in range(1, NL + 1):
                    ZN = CY_[oCY+I]
                    AA = ZN.real
                    BB = ZN.imag
                    ATOL = 1.0
                    if not max(abs(AA), abs(BB)) > ASCLE:
                        ZN = ZN*complex(RTOL, 0.0)
                        ATOL = TOL
                    ZN = ZN*CSGN
                    CY_[oCY+I] = ZN*complex(ATOL, 0.0)
                    CSGN = CSGN*CI
                return
            _p1 = 140
        if _p1 == 140:
            NZ_[oNZ] = 0
            IERR_[oIERR] = 4
            return
        break
