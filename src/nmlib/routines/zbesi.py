from .._rt import _imod, cos, sin, sqrt
from .d1mach import d1mach
from .i1mach import i1mach
from .zabs import zabs
from .zbinu import zbinu

CONEI = 0.0
CONER = 1.0
PI = 3.141592653589793

def zbesi(_ZR, _ZI, _FNU, _KODE, _N, _CYR, _CYI, _NZ, _IERR):
    """Compute a sequence of the Bessel functions I(a,z) for complex argument z and real nonnegative orders a=b,b+1, b+2,... where b>0.  A scaling option is available to help avoid overflow."""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    IERR_, oIERR = _IERR
    AA = ALIM = ARG = CSGNI = CSGNR = DIG = ELIM = FNUL = RL = R1M5 = STR = TOL = 0.0
    ZNI = ZNR = AZ = BB = FN = ASCLE = RTOL = ATOL = STI = 0.0
    I = INU = K = K1 = K2 = NN = 0
    CYR_, oCYR_ = _CYR
    oCYR = oCYR_ - 1
    CYI_, oCYI_ = _CYI
    oCYI = oCYI_ - 1
    _j = 0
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
            TOL = max(d1mach(([4], 0)), 1e-18)
            K1 = i1mach(([15], 0))
            K2 = i1mach(([16], 0))
            R1M5 = d1mach(([5], 0))
            K = min(abs(K1), abs(K2))
            ELIM = 2.303*(K*R1M5 - 3.0)
            K1 = i1mach(([14], 0)) - 1
            AA = R1M5*K1
            DIG = min(AA, 18.0)
            AA = AA*2.303
            ALIM = ELIM + max(-AA, -41.45)
            RL = 1.2*DIG + 3.0
            FNUL = 10.0 + 6.0*(DIG - 3.0)
            AZ = zabs(_ZR, _ZI)
            FN = FNU + (N - 1)
            AA = 0.5/TOL
            BB = i1mach(([9], 0))*0.5
            AA = min(AA, BB)
            if not AZ > AA:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if FN > AA:
                            _p1 = 260
                            _j = 260
                            break
                        AA = sqrt(AA)
                        if AZ > AA:
                            IERR_[oIERR] = 3
                        if FN > AA:
                            IERR_[oIERR] = 3
                        ZNR = ZR
                        ZNI = ZI
                        CSGNR = CONER
                        CSGNI = CONEI
                        if not ZR >= 0.0:
                            ZNR = -ZR
                            ZNI = -ZI
                            INU = int(FNU)
                            ARG = (FNU - INU)*PI
                            if ZI < 0.0:
                                ARG = -ARG
                            CSGNR = cos(ARG)
                            CSGNI = sin(ARG)
                            if _imod(INU, 2) == 0:
                                _p2 = 40
                                continue
                            CSGNR = -CSGNR
                            CSGNI = -CSGNI
                        _p2 = 40
                    if _p2 == 40:
                        zbinu(([ZNR], 0), ([ZNI], 0), _FNU, _KODE, _N, _CYR, _CYI, _NZ, ([RL], 0), ([FNUL], 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                        if NZ_[oNZ] < 0:
                            if NZ_[oNZ] == -2:
                                NZ_[oNZ] = 0
                                IERR_[oIERR] = 5
                                return
                            NZ_[oNZ] = 0
                            IERR_[oIERR] = 2
                            return
                        if ZR >= 0.0:
                            return
                        NN = N - NZ_[oNZ]
                        if NN == 0:
                            return
                        RTOL = 1.0/TOL
                        ASCLE = d1mach(([1], 0))*RTOL*1000.0
                        for I in range(1, NN + 1):
                            AA = CYR_[oCYR+I]
                            BB = CYI_[oCYI+I]
                            ATOL = 1.0
                            if not max(abs(AA), abs(BB)) > ASCLE:
                                AA = AA*RTOL
                                BB = BB*RTOL
                                ATOL = TOL
                            STR = AA*CSGNR - BB*CSGNI
                            STI = AA*CSGNI + BB*CSGNR
                            CYR_[oCYR+I] = STR*ATOL
                            CYI_[oCYI+I] = STI*ATOL
                            CSGNR = -CSGNR
                            CSGNI = -CSGNI
                        return
                    break
                if _j:
                    _j = 0; continue
            _p1 = 260
        if _p1 == 260:
            NZ_[oNZ] = 0
            IERR_[oIERR] = 4
            return
        break
