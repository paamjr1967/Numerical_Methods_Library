from .._rt import _idiv, _imod, _io, atan, cos, sin, sqrt
from ..routines.cfftb import cfftb
from ..routines.cfftf import cfftf
from ..routines.cffti import cffti
from ..routines.cosqb import cosqb
from ..routines.cosqf import cosqf
from ..routines.cosqi import cosqi
from ..routines.cost import cost
from ..routines.costi import costi
from ..routines.ezfftb import ezfftb
from ..routines.ezfftf import ezfftf
from ..routines.ezffti import ezffti
from ..routines.r1mach import r1mach
from ..routines.rfftb import rfftb
from ..routines.rfftf import rfftf
from ..routines.rffti import rffti
from ..routines.sinqb import sinqb
from ..routines.sinqf import sinqf
from ..routines.sinqi import sinqi
from ..routines.sint import sint
from ..routines.sinti import sinti

ND = [120, 54, 49, 32, 4, 3, 2, 0, 0, 0]

def fftqx(_LUN, _KPRINT, _IPASS):
    """Quick check for the NCAR FFT routines."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    AZERO_ = [0.0]
    AZEROH_ = [0.0]
    ARG = ARG1 = ARG2 = DT = PI = SUM = SUM1 = SUM2 = CF = COSQBT = COSQFB = COSQFT = 0.0
    COSTFB = COSTT = DCFB = DCFFTB = DCFFTF = DEZB1 = DEZF1 = DEZFB = ERRMAX = RFTB = RFTF = RFTFB = 0.0
    SIGN = SINQBT = SINQFB = SINQFT = SINTFB = SINTT = SQRT2 = TPI = 0.0
    I = J = K = MODN = N = NM1 = NNS = NP1 = NS2 = NS2M = NZ = 0
    CX = [complex(0.0, 0.0)]*500
    CY = [complex(0.0, 0.0)]*500
    A = [0.0]*400
    AH = [0.0]*400
    B = [0.0]*400
    BH = [0.0]*400
    W = [0.0]*2300
    X = [0.0]*500
    XH = [0.0]*500
    Y = [0.0]*500
    SQRT2 = 1.4142135623730951
    ERRMAX = 2.0*sqrt(r1mach(([4], 0)))
    NNS = 7
    PI = 4.0*atan(1.0)
    if KPRINT >= 2:
        _io.write(LUN, "'1' / ' FFT QUICK CHECK'", [])
    IPASS_[oIPASS] = 1
    for NZ in range(1, NNS + 1):
        N = ND[NZ-1]
        if KPRINT >= 2:
            _io.write(LUN, "/ ' Test FFT routines with a sequence of length ', I3", [N])
        MODN = _imod(N, 2)
        NP1 = N + 1
        NM1 = N - 1
        for J in range(1, NP1 + 1):
            X[J-1] = sin(J*SQRT2)
            Y[J-1] = X[J-1]
            XH[J-1] = X[J-1]
        rffti(([N], 0), (W, 0))
        DT = (PI + PI)/N
        NS2 = _idiv(N + 1, 2)
        if not NS2 < 2:
            for K in range(2, NS2 + 1):
                SUM1 = 0.0
                SUM2 = 0.0
                ARG = (K - 1)*DT
                for I in range(1, N + 1):
                    ARG1 = (I - 1)*ARG
                    SUM1 = SUM1 + X[I-1]*cos(ARG1)
                    SUM2 = SUM2 + X[I-1]*sin(ARG1)
                Y[2*K-3] = SUM1
                Y[2*K-2] = -SUM2
        SUM1 = 0.0
        SUM2 = 0.0
        for I in range(1, NM1 + 1, 2):
            SUM1 = SUM1 + X[I-1]
            SUM2 = SUM2 + X[I]
        if MODN == 1:
            SUM1 = SUM1 + X[N-1]
        Y[0] = SUM1 + SUM2
        if MODN == 0:
            Y[N-1] = SUM1 - SUM2
        rfftf(([N], 0), (X, 0), (W, 0))
        RFTF = 0.0
        for I in range(1, N + 1):
            RFTF = max(RFTF, abs(X[I-1] - Y[I-1]))
            X[I-1] = XH[I-1]
        RFTF = RFTF/N
        if RFTF <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Test of RFFTF PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Test of RFFTF FAILED'", [])
        SIGN = 1.0
        for I in range(1, N + 1):
            SUM = 0.5*X[0]
            ARG = (I - 1)*DT
            if not NS2 < 2:
                for K in range(2, NS2 + 1):
                    ARG1 = (K - 1)*ARG
                    SUM = SUM + X[2*K-3]*cos(ARG1) - X[2*K-2]*sin(ARG1)
            if MODN == 0:
                SUM = SUM + 0.5*SIGN*X[N-1]
            Y[I-1] = SUM + SUM
            SIGN = -SIGN
        rfftb(([N], 0), (X, 0), (W, 0))
        RFTB = 0.0
        for I in range(1, N + 1):
            RFTB = max(RFTB, abs(X[I-1] - Y[I-1]))
            X[I-1] = XH[I-1]
            Y[I-1] = XH[I-1]
        RFTB = RFTB/N
        if RFTB <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Test of RFFTB PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Test of RFFTB FAILED'", [])
        rfftb(([N], 0), (Y, 0), (W, 0))
        rfftf(([N], 0), (Y, 0), (W, 0))
        CF = 1.0/N
        RFTFB = 0.0
        for I in range(1, N + 1):
            RFTFB = max(RFTFB, abs(CF*Y[I-1] - X[I-1]))
        if RFTFB <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Test of RFFTF and RFFTB PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Test of RFFTF and RFFTB FAILED'", [])
        DT = PI/N
        for I in range(1, NM1 + 1):
            X[I-1] = XH[I-1]
        for I in range(1, NM1 + 1):
            Y[I-1] = 0.0
            ARG1 = I*DT
            for K in range(1, NM1 + 1):
                Y[I-1] = Y[I-1] + X[K-1]*sin(K*ARG1)
            Y[I-1] = Y[I-1] + Y[I-1]
        sinti(([NM1], 0), (W, 0))
        sint(([NM1], 0), (X, 0), (W, 0))
        CF = 0.5/N
        SINTT = 0.0
        for I in range(1, NM1 + 1):
            SINTT = max(SINTT, abs(X[I-1] - Y[I-1]))
            X[I-1] = XH[I-1]
            Y[I-1] = X[I-1]
        SINTT = CF*SINTT
        if SINTT <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' First test of SINT PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' First test of SINT FAILED'", [])
        sint(([NM1], 0), (X, 0), (W, 0))
        sint(([NM1], 0), (X, 0), (W, 0))
        SINTFB = 0.0
        for I in range(1, NM1 + 1):
            SINTFB = max(SINTFB, abs(CF*X[I-1] - Y[I-1]))
        if SINTFB <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Second test of SINT PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Second test of SINT FAILED'", [])
        for I in range(1, NP1 + 1):
            X[I-1] = XH[I-1]
        SIGN = 1.0
        for I in range(1, NP1 + 1):
            Y[I-1] = 0.5*(X[0] + SIGN*X[N])
            ARG = (I - 1)*DT
            for K in range(2, N + 1):
                Y[I-1] = Y[I-1] + X[K-1]*cos((K - 1)*ARG)
            Y[I-1] = Y[I-1] + Y[I-1]
            SIGN = -SIGN
        costi(([NP1], 0), (W, 0))
        cost(([NP1], 0), (X, 0), (W, 0))
        COSTT = 0.0
        for I in range(1, NP1 + 1):
            COSTT = max(COSTT, abs(X[I-1] - Y[I-1]))
            X[I-1] = XH[I-1]
            Y[I-1] = XH[I-1]
        COSTT = CF*COSTT
        if COSTT <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' First test of COST PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' First test of COST FAILED'", [])
        cost(([NP1], 0), (X, 0), (W, 0))
        cost(([NP1], 0), (X, 0), (W, 0))
        COSTFB = 0.0
        for I in range(1, NP1 + 1):
            COSTFB = max(COSTFB, abs(CF*X[I-1] - Y[I-1]))
        if COSTFB <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Second test of COST PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Second test of COST FAILED'", [])
        CF = 0.25/N
        for I in range(1, N + 1):
            Y[I-1] = XH[I-1]
        DT = PI/(N + N)
        for I in range(1, N + 1):
            X[I-1] = 0.0
            ARG = I*DT
            for K in range(1, N + 1):
                X[I-1] = X[I-1] + Y[K-1]*sin((K + K - 1)*ARG)
            X[I-1] = 4.0*X[I-1]
        sinqi(([N], 0), (W, 0))
        sinqb(([N], 0), (Y, 0), (W, 0))
        SINQBT = 0.0
        for I in range(1, N + 1):
            SINQBT = max(SINQBT, abs(Y[I-1] - X[I-1]))
            X[I-1] = XH[I-1]
        SINQBT = CF*SINQBT
        if SINQBT <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Test of SINQB PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Test of SINQB FAILED'", [])
        SIGN = 1.0
        for I in range(1, N + 1):
            ARG = (I + I - 1)*DT
            Y[I-1] = 0.5*SIGN*X[N-1]
            for K in range(1, NM1 + 1):
                Y[I-1] = Y[I-1] + X[K-1]*sin(K*ARG)
            Y[I-1] = Y[I-1] + Y[I-1]
            SIGN = -SIGN
        sinqf(([N], 0), (X, 0), (W, 0))
        SINQFT = 0.0
        for I in range(1, N + 1):
            SINQFT = max(SINQFT, abs(X[I-1] - Y[I-1]))
            Y[I-1] = XH[I-1]
            X[I-1] = XH[I-1]
        if SINQFT <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Test of SINQF PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Test of SINQF FAILED'", [])
        sinqf(([N], 0), (Y, 0), (W, 0))
        sinqb(([N], 0), (Y, 0), (W, 0))
        SINQFB = 0.0
        for I in range(1, N + 1):
            SINQFB = max(SINQFB, abs(CF*Y[I-1] - X[I-1]))
        if SINQFB <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Test of SINQF and SINQB PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Test of SINQF and SINQB FAILED'", [])
        for I in range(1, N + 1):
            Y[I-1] = XH[I-1]
        for I in range(1, N + 1):
            X[I-1] = 0.0
            ARG = (I - 1)*DT
            for K in range(1, N + 1):
                X[I-1] = X[I-1] + Y[K-1]*cos((K + K - 1)*ARG)
            X[I-1] = 4.0*X[I-1]
        cosqi(([N], 0), (W, 0))
        cosqb(([N], 0), (Y, 0), (W, 0))
        COSQBT = 0.0
        for I in range(1, N + 1):
            COSQBT = max(COSQBT, abs(X[I-1] - Y[I-1]))
            X[I-1] = XH[I-1]
        COSQBT = CF*COSQBT
        if COSQBT <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Test of COSQB PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Test of COSQB FAILED'", [])
        for I in range(1, N + 1):
            Y[I-1] = 0.5*X[0]
            ARG = (I + I - 1)*DT
            for K in range(2, N + 1):
                Y[I-1] = Y[I-1] + X[K-1]*cos((K - 1)*ARG)
            Y[I-1] = Y[I-1] + Y[I-1]
        cosqf(([N], 0), (X, 0), (W, 0))
        COSQFT = 0.0
        for I in range(1, N + 1):
            COSQFT = max(COSQFT, abs(Y[I-1] - X[I-1]))
            X[I-1] = XH[I-1]
            Y[I-1] = XH[I-1]
        COSQFT = CF*COSQFT
        if COSQFT <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Test of COSQF PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Test of COSQF FAILED'", [])
        cosqb(([N], 0), (X, 0), (W, 0))
        cosqf(([N], 0), (X, 0), (W, 0))
        COSQFB = 0.0
        for I in range(1, N + 1):
            COSQFB = max(COSQFB, abs(CF*X[I-1] - Y[I-1]))
        if COSQFB <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Test of COSQF and COSQB PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Test of COSQF and COSQB FAILED'", [])
        ezffti(([N], 0), (W, 0))
        for I in range(1, N + 1):
            X[I-1] = XH[I-1]
        TPI = 2.0*PI
        DT = TPI/N
        NS2 = _idiv(N + 1, 2)
        CF = 2.0/N
        NS2M = NS2 - 1
        if not NS2M <= 0:
            for K in range(1, NS2M + 1):
                SUM1 = 0.0
                SUM2 = 0.0
                ARG = K*DT
                for I in range(1, N + 1):
                    ARG1 = (I - 1)*ARG
                    SUM1 = SUM1 + X[I-1]*cos(ARG1)
                    SUM2 = SUM2 + X[I-1]*sin(ARG1)
                A[K-1] = CF*SUM1
                B[K-1] = CF*SUM2
        NM1 = N - 1
        SUM1 = 0.0
        SUM2 = 0.0
        for I in range(1, NM1 + 1, 2):
            SUM1 = SUM1 + X[I-1]
            SUM2 = SUM2 + X[I]
        if MODN == 1:
            SUM1 = SUM1 + X[N-1]
        AZERO_[0] = 0.5*CF*(SUM1 + SUM2)
        if MODN == 0:
            A[NS2-1] = 0.5*CF*(SUM1 - SUM2)
        ezfftf(([N], 0), (X, 0), (AZEROH_, 0), (AH, 0), (BH, 0), (W, 0))
        DEZF1 = abs(AZEROH_[0] - AZERO_[0])
        if MODN == 0:
            DEZF1 = max(DEZF1, abs(A[NS2-1] - AH[NS2-1]))
        if not NS2M <= 0:
            for I in range(1, NS2M + 1):
                DEZF1 = max(DEZF1, abs(AH[I-1] - A[I-1]), abs(BH[I-1] - B[I-1]))
            if DEZF1 <= ERRMAX:
                if KPRINT >= 3:
                    _io.write(LUN, "' Test of EZFFTF PASSED'", [])
            else:
                IPASS_[oIPASS] = 0
                if KPRINT >= 2:
                    _io.write(LUN, "' Test of EZFFTF FAILED'", [])
        NS2 = _idiv(N, 2)
        if MODN == 0:
            B[NS2-1] = 0.0
        for I in range(1, N + 1):
            SUM = AZERO_[0]
            ARG1 = (I - 1)*DT
            for K in range(1, NS2 + 1):
                ARG2 = K*ARG1
                SUM = SUM + A[K-1]*cos(ARG2) + B[K-1]*sin(ARG2)
            X[I-1] = SUM
        ezfftb(([N], 0), (Y, 0), (AZERO_, 0), (A, 0), (B, 0), (W, 0))
        DEZB1 = 0.0
        for I in range(1, N + 1):
            DEZB1 = max(DEZB1, abs(X[I-1] - Y[I-1]))
            X[I-1] = XH[I-1]
        if DEZB1 <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Test of EZFFTB PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Test of EZFFTB FAILED'", [])
        ezfftf(([N], 0), (X, 0), (AZERO_, 0), (A, 0), (B, 0), (W, 0))
        ezfftb(([N], 0), (Y, 0), (AZERO_, 0), (A, 0), (B, 0), (W, 0))
        DEZFB = 0.0
        for I in range(1, N + 1):
            DEZFB = max(DEZFB, abs(X[I-1] - Y[I-1]))
        if DEZFB <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Test of EZFFTF and EZFFTB PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Test of EZFFTF and EZFFTB FAILED'", [])
        for I in range(1, N + 1):
            CX[I-1] = complex(cos(SQRT2*I), sin(SQRT2*(I*I)))
        DT = (PI + PI)/N
        for I in range(1, N + 1):
            ARG1 = -((I - 1)*DT)
            CY[I-1] = complex(0.0, 0.0)
            for K in range(1, N + 1):
                ARG2 = (K - 1)*ARG1
                CY[I-1] = CY[I-1] + complex(cos(ARG2), sin(ARG2))*CX[K-1]
        cffti(([N], 0), (W, 0))
        cfftf(([N], 0), (CX, 0), (W, 0))
        DCFFTF = 0.0
        for I in range(1, N + 1):
            DCFFTF = max(DCFFTF, abs(CX[I-1] - CY[I-1]))
            CX[I-1] = CX[I-1]/N
        DCFFTF = DCFFTF/N
        if DCFFTF <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Test of CFFTF PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Test of CFFTF FAILED'", [])
        for I in range(1, N + 1):
            ARG1 = (I - 1)*DT
            CY[I-1] = complex(0.0, 0.0)
            for K in range(1, N + 1):
                ARG2 = (K - 1)*ARG1
                CY[I-1] = CY[I-1] + complex(cos(ARG2), sin(ARG2))*CX[K-1]
        cfftb(([N], 0), (CX, 0), (W, 0))
        DCFFTB = 0.0
        for I in range(1, N + 1):
            DCFFTB = max(DCFFTB, abs(CX[I-1] - CY[I-1]))
            CX[I-1] = CY[I-1]
        if DCFFTB <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Test of CFFTB PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Test of CFFTB FAILED'", [])
        CF = 1.0/N
        cfftf(([N], 0), (CX, 0), (W, 0))
        cfftb(([N], 0), (CX, 0), (W, 0))
        DCFB = 0.0
        for I in range(1, N + 1):
            DCFB = max(DCFB, abs(CF*CX[I-1] - CY[I-1]))
        if DCFB <= ERRMAX:
            if KPRINT >= 3:
                _io.write(LUN, "' Test of CFFTF and CFFTB PASSED'", [])
        else:
            IPASS_[oIPASS] = 0
            if KPRINT >= 2:
                _io.write(LUN, "' Test of CFFTF and CFFTB FAILED'", [])
        if KPRINT >= 3:
            _io.write(LUN, "'0N', I5, '  RFFTF  ', E9.3, '  RFFTB  ', E9.3,                   '  RFFTFB ',E9.3 /                                                7X, '  SINT   ', E9.3, '  SINTFB ', E9.3 /                        7X, '  COST   ', E9.3 , '  COSTFB '  , E9.3 /                     7X, '  SINQF  ', E9.3, '  SINQB  ', E9.3, '  SINQFB ',            E9.3 /                                                            7X, '  COSQF  ', E9.3, '  COSQB  ', E9.3, '  COSQFB ',            E9.3 /                                                            7X, '  DEZF1  ', E9.3, '  DEZB1  ', E9.3, '  DEZFB  ',            E9.3 /                                                            7X, '  CFFTF  ', E9.3, '  CFFTB  ', E9.3, '  CFFTFB ',            E9.3", [N, RFTF, RFTB, RFTFB, SINTT, SINTFB, COSTT, COSTFB, SINQFT, SINQBT, SINQFB, COSQFT, COSQBT, COSQFB, DEZF1, DEZB1, DEZFB, DCFFTF, DCFFTB, DCFB])
    if KPRINT >= 2 and IPASS_[oIPASS] == 1:
        _io.write(LUN, "/ ' ***********FFT ROUTINES PASSED ALL TESTS************'", [])
    if KPRINT >= 1 and IPASS_[oIPASS] == 0:
        _io.write(LUN, "/ ' ***********FFT ROUTINES FAILED SOME TESTS***********'", [])
    return
