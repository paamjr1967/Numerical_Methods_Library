from .._rt import exp, log, sqrt
from .d1mach import d1mach
from .dasyik import dasyik
from .dlngam import dlngam
from .i1mach import i1mach
from .xermsg import xermsg

INLIM = 80
RTTPI = 0.398942280401433

def dbesi(_X, _ALPHA, _KODE, _N, _Y, _NZ):
    """Compute an N member sequence of I Bessel functions I/SUB(ALPHA+K-1)/(X), K=1,...,N or scaled Bessel functions EXP(-X)*I/SUB(ALPHA+K-1)/(X), K=1,...,N for nonnegative ALPHA and X."""
    X = _X[0][_X[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    ARG_ = [0.0]
    RA_ = [0.0]
    I = IALP = IN = IS = I1 = K = KK = KM = KT = NN = NS = 0
    AIN = AK = AKM = ANS = AP = ATOL = TOLLN = DFN = DTM = DX = EARG = ELIM = 0.0
    ETX = FLGIK = FN = FNF = FNI = FNP1 = FNU = GLN = S = SX = SXO2 = S1 = 0.0
    S2 = T = TA = TB = TFN = TM = TOL = TRX = T2 = XO2 = XO2L = Z = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    TEMP = [0.0, 0.0, 0.0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            KT = 1
            RA_[0] = d1mach(([3], 0))
            TOL = max(RA_[0], 1e-15)
            I1 = -i1mach(([15], 0))
            GLN = d1mach(([5], 0))
            ELIM = 2.303*(I1*GLN - 3.0)
            I1 = i1mach(([14], 0)) + 1
            TOLLN = 2.303*GLN*I1
            TOLLN = min(TOLLN, 34.5388)
            _t2 = N - 1
            if _t2 < 0:
                _p1 = 590
                continue
            if _t2 == 0:
                _p1 = 10
                continue
            _p1 = 20
            continue
        if _p1 == 10:
            KT = 2
            _p1 = 20
        if _p1 == 20:
            NN = N
            if KODE < 1 or KODE > 2:
                xermsg((['SLATEC'], 0), (['DBESI'], 0), (['SCALING OPTION, KODE, NOT 1 OR 2.'], 0), ([2], 0), ([1], 0))
                return
            _t3 = X
            if _t3 < 0:
                _p1 = 600
                continue
            if _t3 == 0:
                _p1 = 30
                continue
            _p1 = 80
            continue
        if _p1 == 30:
            _t4 = ALPHA
            if _t4 < 0:
                _p1 = 580
                continue
            if _t4 == 0:
                _p1 = 40
                continue
            _p1 = 50
            continue
        if _p1 == 40:
            Y_[oY+1] = 1.0
            if N == 1:
                return
            I1 = 2
            _p1 = 60
            continue
        if _p1 == 50:
            I1 = 1
            _p1 = 60
        if _p1 == 60:
            for I in range(I1, N + 1):
                Y_[oY+I] = 0.0
            return
        if _p1 == 80:
            if not ALPHA < 0.0:
                _p5 = 0
                while True:
                    if _p5 == 0:
                        IALP = int(ALPHA)
                        FNI = float(IALP + N - 1)
                        FNF = ALPHA - IALP
                        DFN = FNI + FNF
                        FNU = DFN
                        IN = 0
                        XO2 = X*0.5
                        SXO2 = XO2*XO2
                        ETX = float(KODE - 1)
                        SX = ETX*X
                        if not SXO2 <= FNU + 1.0:
                            if X <= 12.0:
                                _p5 = 110
                                continue
                            FN = 0.55*FNU*FNU
                            FN = max(17.0, FN)
                            if X >= FN:
                                _p5 = 430
                                continue
                            ANS = max(36.0 - FNU, 0.0)
                            NS = int(ANS)
                            FNI = FNI + NS
                            DFN = FNI + FNF
                            FN = DFN
                            IS = KT
                            KM = N - 1 + NS
                            if KM > 0:
                                IS = 3
                            _p5 = 120
                            continue
                        FN = FNU
                        FNP1 = FN + 1.0
                        XO2L = log(XO2)
                        IS = KT
                        if X <= 0.5:
                            _p5 = 230
                            continue
                        NS = 0
                        _p5 = 100
                    if _p5 == 100:
                        FNI = FNI + NS
                        DFN = FNI + FNF
                        FN = DFN
                        FNP1 = FN + 1.0
                        IS = KT
                        if N - 1 + NS > 0:
                            IS = 3
                        _p5 = 230
                        continue
                    if _p5 == 110:
                        XO2L = log(XO2)
                        NS = int(SXO2 - FNU)
                        _p5 = 100
                        continue
                    if _p5 == 120:
                        if KODE != 2:
                            if ALPHA < 1.0:
                                _p5 = 150
                                continue
                            Z = X/ALPHA
                            RA_[0] = sqrt(1.0 + Z*Z)
                            GLN = log((1.0 + RA_[0])/Z)
                            T = RA_[0]*(1.0 - ETX) + ETX/(Z + RA_[0])
                            ARG_[0] = ALPHA*(T - GLN)
                            if ARG_[0] > ELIM:
                                xermsg((['SLATEC'], 0), (['DBESI'], 0), (['OVERFLOW, X TOO LARGE FOR KODE = 1.'], 0), ([6], 0), ([1], 0))
                                return
                            if KM == 0:
                                _p5 = 140
                                continue
                        _p5 = 130
                    if _p5 == 130:
                        Z = X/FN
                        RA_[0] = sqrt(1.0 + Z*Z)
                        GLN = log((1.0 + RA_[0])/Z)
                        T = RA_[0]*(1.0 - ETX) + ETX/(Z + RA_[0])
                        ARG_[0] = FN*(T - GLN)
                        _p5 = 140
                    if _p5 == 140:
                        if ARG_[0] < -ELIM:
                            _p5 = 280
                            continue
                        _p5 = 190
                        continue
                    if _p5 == 150:
                        if X > ELIM:
                            xermsg((['SLATEC'], 0), (['DBESI'], 0), (['OVERFLOW, X TOO LARGE FOR KODE = 1.'], 0), ([6], 0), ([1], 0))
                            return
                        _p5 = 130
                        continue
                    if _p5 == 160:
                        if KM == 0:
                            Y_[oY+1] = TEMP[2]
                            return
                        TEMP[0] = TEMP[2]
                        IN = NS
                        KT = 1
                        I1 = 0
                        _p5 = 180
                    if _p5 == 180:
                        IS = 2
                        FNI = FNI - 1.0
                        DFN = FNI + FNF
                        FN = DFN
                        if I1 == 2:
                            _p5 = 350
                            continue
                        Z = X/FN
                        RA_[0] = sqrt(1.0 + Z*Z)
                        GLN = log((1.0 + RA_[0])/Z)
                        T = RA_[0]*(1.0 - ETX) + ETX/(Z + RA_[0])
                        ARG_[0] = FN*(T - GLN)
                        _p5 = 190
                    if _p5 == 190:
                        I1 = abs(3 - IS)
                        I1 = max(I1, 1)
                        FLGIK = 1.0
                        dasyik(_X, ([FN], 0), _KODE, ([FLGIK], 0), (RA_, 0), (ARG_, 0), ([I1], 0), (TEMP, IS-1))
                        _t6 = IS
                        if _t6 == 1:
                            _p5 = 180
                            continue
                        if _t6 == 2:
                            _p5 = 350
                            continue
                        if _t6 == 3:
                            _p5 = 510
                            continue
                        _p5 = 230
                    if _p5 == 230:
                        GLN = dlngam(([FNP1], 0))
                        ARG_[0] = FN*XO2L - GLN - SX
                        if ARG_[0] < -ELIM:
                            _p5 = 300
                            continue
                        EARG = exp(ARG_[0])
                        while True:
                            _p7 = 0
                            while True:
                                if _p7 == 0:
                                    S = 1.0
                                    if not X < TOL:
                                        AK = 3.0
                                        T2 = 1.0
                                        T = 1.0
                                        S1 = FN
                                        _r8 = range(1, 18)
                                        for K in _r8:
                                            S2 = T2 + S1
                                            T = T*SXO2/S2
                                            S = S + T
                                            if abs(T) < TOL:
                                                _p7 = 260
                                                _j = 260
                                                break
                                            T2 = T2 + AK
                                            AK = AK + 2.0
                                            S1 = S1 + FN
                                        else: K = _r8.start + len(_r8)*_r8.step
                                        if _j:
                                            _j = 0; continue
                                    _p7 = 260
                                if _p7 == 260:
                                    TEMP[IS-1] = S*EARG
                                    _t9 = IS
                                    if _t9 == 1:
                                        _p7 = 270
                                        continue
                                    if _t9 == 2:
                                        _p5 = 350
                                        _j = 350
                                        break
                                    if _t9 == 3:
                                        _p5 = 500
                                        _j = 500
                                        break
                                    _p7 = 270
                                if _p7 == 270:
                                    EARG = EARG*FN/XO2
                                    FNI = FNI - 1.0
                                    DFN = FNI + FNF
                                    FN = DFN
                                    IS = 2
                                    _j = 240
                                    break
                                break
                            if _j in (240,):
                                _j = 0; continue
                            if _j: break
                            break
                        if _j:
                            _j = 0; continue
                        _p5 = 280
                    if _p5 == 280:
                        Y_[oY+NN] = 0.0
                        NN = NN - 1
                        FNI = FNI - 1.0
                        DFN = FNI + FNF
                        FN = DFN
                        _t10 = NN - 1
                        if _t10 < 0:
                            _p5 = 340
                            continue
                        if _t10 == 0:
                            _p5 = 290
                            continue
                        _p5 = 130
                        continue
                    if _p5 == 290:
                        KT = 2
                        IS = 2
                        _p5 = 130
                        continue
                    if _p5 == 300:
                        Y_[oY+NN] = 0.0
                        NN = NN - 1
                        FNP1 = FN
                        FNI = FNI - 1.0
                        DFN = FNI + FNF
                        FN = DFN
                        _t11 = NN - 1
                        if _t11 < 0:
                            _p5 = 340
                            continue
                        if _t11 == 0:
                            _p5 = 310
                            continue
                        _p5 = 320
                        continue
                    if _p5 == 310:
                        KT = 2
                        IS = 2
                        _p5 = 320
                    if _p5 == 320:
                        if not SXO2 <= FNP1:
                            _p5 = 130
                            continue
                        ARG_[0] = ARG_[0] - XO2L + log(FNP1)
                        if ARG_[0] < -ELIM:
                            _p5 = 300
                            continue
                        _p5 = 230
                        continue
                    if _p5 == 340:
                        NZ_[oNZ] = N - NN
                        return
                    if _p5 == 350:
                        NZ_[oNZ] = N - NN
                        _p5 = 360
                    if _p5 == 360:
                        if KT == 2:
                            Y_[oY+1] = TEMP[1]
                            return
                        S1 = TEMP[0]
                        S2 = TEMP[1]
                        TRX = 2.0/X
                        DTM = FNI
                        TM = (DTM + FNF)*TRX
                        if IN != 0:
                            for I in range(1, IN + 1):
                                S = S2
                                S2 = TM*S2 + S1
                                S1 = S
                                DTM = DTM - 1.0
                                TM = (DTM + FNF)*TRX
                            Y_[oY+NN] = S1
                            if NN == 1:
                                return
                            Y_[oY+NN-1] = S2
                            if NN == 2:
                                return
                        else:
                            Y_[oY+NN] = S1
                            Y_[oY+NN-1] = S2
                            if NN == 2:
                                return
                        K = NN + 1
                        for I in range(3, NN + 1):
                            K = K - 1
                            Y_[oY+K-2] = TM*Y_[oY+K-1] + Y_[oY+K]
                            DTM = DTM - 1.0
                            TM = (DTM + FNF)*TRX
                        return
                    if _p5 == 430:
                        EARG = RTTPI/sqrt(X)
                        if KODE != 2:
                            if X > ELIM:
                                xermsg((['SLATEC'], 0), (['DBESI'], 0), (['OVERFLOW, X TOO LARGE FOR KODE = 1.'], 0), ([6], 0), ([1], 0))
                                return
                            EARG = EARG*exp(X)
                        ETX = 8.0*X
                        IS = KT
                        IN = 0
                        FN = FNU
                        while True:
                            _p12 = 0
                            while True:
                                if _p12 == 0:
                                    DX = FNI + FNI
                                    TM = 0.0
                                    if not (FNI == 0.0 and abs(FNF) < TOL):
                                        TM = 4.0*FNF*(FNI + FNI + FNF)
                                    DTM = DX*DX
                                    S1 = ETX
                                    TRX = DTM - 1.0
                                    DX = -((TRX + TM)/ETX)
                                    T = DX
                                    S = 1.0 + DX
                                    ATOL = TOL*abs(S)
                                    S2 = 1.0
                                    AK = 8.0
                                    _r13 = range(1, 26)
                                    for K in _r13:
                                        S1 = S1 + ETX
                                        S2 = S2 + AK
                                        DX = DTM - S2
                                        AP = DX + TM
                                        T = -(T*AP/S1)
                                        S = S + T
                                        if abs(T) <= ATOL:
                                            _p12 = 480
                                            _j = 480
                                            break
                                        AK = AK + 8.0
                                    else: K = _r13.start + len(_r13)*_r13.step
                                    if _j:
                                        _j = 0; continue
                                    _p12 = 480
                                if _p12 == 480:
                                    TEMP[IS-1] = S*EARG
                                    if IS == 2:
                                        _p5 = 360
                                        _j = 360
                                        break
                                    IS = 2
                                    FNI = FNI - 1.0
                                    DFN = FNI + FNF
                                    FN = DFN
                                    _j = 450
                                    break
                                break
                            if _j in (450,):
                                _j = 0; continue
                            if _j: break
                            break
                        if _j:
                            _j = 0; continue
                        _p5 = 500
                    if _p5 == 500:
                        AKM = max(3.0 - FN, 0.0)
                        KM = int(AKM)
                        TFN = FN + KM
                        TA = (GLN + TFN - 0.9189385332 - 0.0833333333/TFN)/(TFN + 0.5)
                        TA = XO2L - TA
                        TB = -((1.0 - 1.0/TFN)/TFN)
                        AIN = TOLLN/(-TA + sqrt(TA*TA - TOLLN*TB)) + 1.5
                        IN = int(AIN)
                        IN = IN + KM
                        _p5 = 520
                        continue
                    if _p5 == 510:
                        T = 1.0/(FN*RA_[0])
                        AIN = TOLLN/(GLN + sqrt(GLN*GLN + T*TOLLN)) + 1.5
                        IN = int(AIN)
                        if IN > INLIM:
                            _p5 = 160
                            continue
                        _p5 = 520
                    if _p5 == 520:
                        TRX = 2.0/X
                        DTM = FNI + IN
                        TM = (DTM + FNF)*TRX
                        TA = 0.0
                        TB = TOL
                        KK = 1
                        while True:
                            for I in range(1, IN + 1):
                                S = TB
                                TB = TM*TB + TA
                                TA = S
                                DTM = DTM - 1.0
                                TM = (DTM + FNF)*TRX
                            if KK == 1:
                                TA = TA/TB*TEMP[2]
                                TB = TEMP[2]
                                KK = 2
                                IN = NS
                                if NS != 0:
                                    continue
                            break
                        Y_[oY+NN] = TB
                        NZ_[oNZ] = N - NN
                        if NN == 1:
                            return
                        TB = TM*TB + TA
                        K = NN - 1
                        Y_[oY+K] = TB
                        if NN == 2:
                            return
                        DTM = DTM - 1.0
                        TM = (DTM + FNF)*TRX
                        KM = K - 1
                        for I in range(1, KM + 1):
                            Y_[oY+K-1] = TM*Y_[oY+K] + Y_[oY+K+1]
                            DTM = DTM - 1.0
                            TM = (DTM + FNF)*TRX
                            K = K - 1
                        return
                    break
            _p1 = 580
        if _p1 == 580:
            xermsg((['SLATEC'], 0), (['DBESI'], 0), (['ORDER, ALPHA, LESS THAN ZERO.'], 0), ([2], 0), ([1], 0))
            return
        if _p1 == 590:
            xermsg((['SLATEC'], 0), (['DBESI'], 0), (['N LESS THAN ONE.'], 0), ([2], 0), ([1], 0))
            return
        if _p1 == 600:
            xermsg((['SLATEC'], 0), (['DBESI'], 0), (['X LESS THAN ZERO.'], 0), ([2], 0), ([1], 0))
            return
        break
