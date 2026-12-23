from .._rt import cos, exp, log, sin, sqrt
from .d1mach import d1mach
from .dasyjy import dasyjy
from .djairy import djairy
from .dlngam import dlngam
from .i1mach import i1mach
from .xermsg import xermsg

INLIM = 150
PDF = 0.785398163397448
PIDT = 1.5707963267949
RTTP = 0.797884560802865
RTWO = 1.34839972492648
FNULIM = [100.0, 60.0]
PP = [8.72909153935547, 0.26569393226503, 0.124578576865586, 0.000770133747430388]

def dbesj(_X, _ALPHA, _N, _Y, _NZ):
    """Compute an N member sequence of J Bessel functions J/SUB(ALPHA+K-1)/(X), K=1,...,N for non-negative ALPHA and X."""
    X = _X[0][_X[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    IFLW_ = [0]
    I = IALP = IDALP = IN = IS = I1 = I2 = K = KK = KM = KT = NN = 0
    NS = 0
    AK = AKM = ANS = AP = ARG = COEF = DALPHA = DFN = DTM = EARG = ELIM1 = ETX = 0.0
    FIDAL = FLGJY = FN = FNF = FNI = FNP1 = FNU = GLN = RDEN = RELB = RTX = RZDEN = 0.0
    S = SA = SB = SXO2 = S1 = S2 = T = TA = TAU = TB = TFN = TM = 0.0
    TOL = TOLLN = TRX = TX = T1 = T2 = XO2 = XO2L = SLIM = RTOL = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    TEMP = [0.0, 0.0, 0.0]
    WK = [0.0]*7
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            KT = 1
            NS = 0
            TA = d1mach(([3], 0))
            TOL = max(TA, 1e-15)
            I1 = i1mach(([14], 0)) + 1
            I2 = i1mach(([15], 0))
            TB = d1mach(([5], 0))
            ELIM1 = -(2.303*(I2*TB + 3.0))
            RTOL = 1.0/TOL
            SLIM = d1mach(([1], 0))*RTOL*1000.0
            TOLLN = 2.303*TB*I1
            TOLLN = min(TOLLN, 34.5388)
            _t2 = N - 1
            if _t2 < 0:
                _p1 = 720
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
            _t3 = X
            if _t3 < 0:
                _p1 = 730
                continue
            if _t3 == 0:
                _p1 = 30
                continue
            _p1 = 80
            continue
        if _p1 == 30:
            _t4 = ALPHA
            if _t4 < 0:
                _p1 = 710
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
                        XO2 = X*0.5
                        SXO2 = XO2*XO2
                        if not SXO2 <= FNU + 1.0:
                            TA = max(20.0, FNU)
                            if X > TA:
                                _p5 = 120
                                continue
                            if X > 12.0:
                                _p5 = 110
                                continue
                            XO2L = log(XO2)
                            NS = int(SXO2 - FNU) + 1
                        else:
                            FN = FNU
                            FNP1 = FN + 1.0
                            XO2L = log(XO2)
                            IS = KT
                            if X <= 0.5:
                                _p5 = 330
                                continue
                            NS = 0
                        FNI = FNI + NS
                        DFN = FNI + FNF
                        FN = DFN
                        FNP1 = FN + 1.0
                        IS = KT
                        if N - 1 + NS > 0:
                            IS = 3
                        _p5 = 330
                        continue
                    if _p5 == 110:
                        ANS = max(36.0 - FNU, 0.0)
                        NS = int(ANS)
                        FNI = FNI + NS
                        DFN = FNI + FNF
                        FN = DFN
                        IS = KT
                        if N - 1 + NS > 0:
                            IS = 3
                        _p5 = 130
                        continue
                    if _p5 == 120:
                        RTX = sqrt(X)
                        TAU = RTWO*RTX
                        TA = TAU + FNULIM[KT-1]
                        if FNU <= TA:
                            _p5 = 480
                            continue
                        FN = FNU
                        IS = KT
                        _p5 = 130
                    if _p5 == 130:
                        I1 = abs(3 - IS)
                        I1 = max(I1, 1)
                        FLGJY = 1.0
                        dasyjy(djairy, _X, ([FN], 0), ([FLGJY], 0), ([I1], 0), (TEMP, IS-1), (WK, 0), (IFLW_, 0))
                        if IFLW_[0] != 0:
                            _p5 = 380
                            continue
                        _t6 = IS
                        if _t6 == 1:
                            _p5 = 320
                            continue
                        if _t6 == 2:
                            _p5 = 450
                            continue
                        if _t6 == 3:
                            _p5 = 620
                            continue
                        _p5 = 310
                    if _p5 == 310:
                        TEMP[0] = TEMP[2]
                        KT = 1
                        _p5 = 320
                    if _p5 == 320:
                        IS = 2
                        FNI = FNI - 1.0
                        DFN = FNI + FNF
                        FN = DFN
                        if I1 == 2:
                            _p5 = 450
                            continue
                        _p5 = 130
                        continue
                    if _p5 == 330:
                        GLN = dlngam(([FNP1], 0))
                        ARG = FN*XO2L - GLN
                        if ARG < -ELIM1:
                            _p5 = 400
                            continue
                        EARG = exp(ARG)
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
                                            T = -(T*SXO2/S2)
                                            S = S + T
                                            if abs(T) < TOL:
                                                _p7 = 360
                                                _j = 360
                                                break
                                            T2 = T2 + AK
                                            AK = AK + 2.0
                                            S1 = S1 + FN
                                        else: K = _r8.start + len(_r8)*_r8.step
                                        if _j:
                                            _j = 0; continue
                                    _p7 = 360
                                if _p7 == 360:
                                    TEMP[IS-1] = S*EARG
                                    _t9 = IS
                                    if _t9 == 1:
                                        _p7 = 370
                                        continue
                                    if _t9 == 2:
                                        _p5 = 450
                                        _j = 450
                                        break
                                    if _t9 == 3:
                                        _p5 = 610
                                        _j = 610
                                        break
                                    _p7 = 370
                                if _p7 == 370:
                                    EARG = EARG*FN/XO2
                                    FNI = FNI - 1.0
                                    DFN = FNI + FNF
                                    FN = DFN
                                    IS = 2
                                    _j = 340
                                    break
                                break
                            if _j in (340,):
                                _j = 0; continue
                            if _j: break
                            break
                        if _j:
                            _j = 0; continue
                        _p5 = 380
                    if _p5 == 380:
                        Y_[oY+NN] = 0.0
                        NN = NN - 1
                        FNI = FNI - 1.0
                        DFN = FNI + FNF
                        FN = DFN
                        _t10 = NN - 1
                        if _t10 < 0:
                            _p5 = 440
                            continue
                        if _t10 == 0:
                            _p5 = 390
                            continue
                        _p5 = 130
                        continue
                    if _p5 == 390:
                        KT = 2
                        IS = 2
                        _p5 = 130
                        continue
                    if _p5 == 400:
                        Y_[oY+NN] = 0.0
                        NN = NN - 1
                        FNP1 = FN
                        FNI = FNI - 1.0
                        DFN = FNI + FNF
                        FN = DFN
                        _t11 = NN - 1
                        if _t11 < 0:
                            _p5 = 440
                            continue
                        if _t11 == 0:
                            _p5 = 410
                            continue
                        _p5 = 420
                        continue
                    if _p5 == 410:
                        KT = 2
                        IS = 2
                        _p5 = 420
                    if _p5 == 420:
                        if not SXO2 <= FNP1:
                            _p5 = 130
                            continue
                        ARG = ARG - XO2L + log(FNP1)
                        if ARG < -ELIM1:
                            _p5 = 400
                            continue
                        _p5 = 330
                        continue
                    if _p5 == 440:
                        NZ_[oNZ] = N - NN
                        return
                    if _p5 == 450:
                        if NS == 0:
                            NZ_[oNZ] = N - NN
                            if KT == 2:
                                Y_[oY+1] = TEMP[1]
                                return
                            Y_[oY+NN] = TEMP[0]
                            Y_[oY+NN-1] = TEMP[1]
                            if NN == 2:
                                return
                        TRX = 2.0/X
                        DTM = FNI
                        TM = (DTM + FNF)*TRX
                        AK = 1.0
                        TA = TEMP[0]
                        TB = TEMP[1]
                        if not abs(TA) > SLIM:
                            TA = TA*RTOL
                            TB = TB*RTOL
                            AK = TOL
                        KK = 2
                        IN = NS - 1
                        if IN == 0:
                            _p5 = 690
                            continue
                        if NS != 0:
                            _p5 = 670
                            continue
                        K = NN - 2
                        for I in range(3, NN + 1):
                            S = TB
                            TB = TM*TB - TA
                            TA = S
                            Y_[oY+K] = TB*AK
                            DTM = DTM - 1.0
                            TM = (DTM + FNF)*TRX
                            K = K - 1
                        return
                    if _p5 == 480:
                        IN = int(ALPHA - TAU + 2.0)
                        if not IN <= 0:
                            IDALP = IALP - IN - 1
                            KT = 1
                        else:
                            IDALP = IALP
                            IN = 0
                        IS = KT
                        FIDAL = float(IDALP)
                        DALPHA = FIDAL + FNF
                        ARG = X - PIDT*DALPHA - PDF
                        SA = sin(ARG)
                        SB = cos(ARG)
                        COEF = RTTP/RTX
                        ETX = 8.0*X
                        while True:
                            _p12 = 0
                            while True:
                                if _p12 == 0:
                                    DTM = FIDAL + FIDAL
                                    DTM = DTM*DTM
                                    TM = 0.0
                                    if not (FIDAL == 0.0 and abs(FNF) < TOL):
                                        TM = 4.0*FNF*(FIDAL + FIDAL + FNF)
                                    TRX = DTM - 1.0
                                    T2 = (TRX + TM)/ETX
                                    S2 = T2
                                    RELB = TOL*abs(T2)
                                    T1 = ETX
                                    S1 = 1.0
                                    FN = 1.0
                                    AK = 8.0
                                    _r13 = range(1, 14)
                                    for K in _r13:
                                        T1 = T1 + ETX
                                        FN = FN + AK
                                        TRX = DTM - FN
                                        AP = TRX + TM
                                        T2 = -(T2*AP/T1)
                                        S1 = S1 + T2
                                        T1 = T1 + ETX
                                        AK = AK + 8.0
                                        FN = FN + AK
                                        TRX = DTM - FN
                                        AP = TRX + TM
                                        T2 = T2*AP/T1
                                        S2 = S2 + T2
                                        if abs(T2) <= RELB:
                                            _p12 = 540
                                            _j = 540
                                            break
                                        AK = AK + 8.0
                                    else: K = _r13.start + len(_r13)*_r13.step
                                    if _j:
                                        _j = 0; continue
                                    _p12 = 540
                                if _p12 == 540:
                                    TEMP[IS-1] = COEF*(S1*SB - S2*SA)
                                    if IS != 2:
                                        FIDAL = FIDAL + 1.0
                                        DALPHA = FIDAL + FNF
                                        IS = 2
                                        TB = SA
                                        SA = -SB
                                        SB = TB
                                        _j = 510
                                        break
                                break
                            if _j:
                                _j = 0; continue
                            break
                        if KT == 2:
                            Y_[oY+1] = TEMP[1]
                            return
                        S1 = TEMP[0]
                        S2 = TEMP[1]
                        TX = 2.0/X
                        TM = DALPHA*TX
                        if IN != 0:
                            for I in range(1, IN + 1):
                                S = S2
                                S2 = TM*S2 - S1
                                TM = TM + TX
                                S1 = S
                            if NN == 1:
                                Y_[oY+1] = S2
                                return
                            S = S2
                            S2 = TM*S2 - S1
                            TM = TM + TX
                            S1 = S
                        Y_[oY+1] = S1
                        Y_[oY+2] = S2
                        if NN == 2:
                            return
                        for I in range(3, NN + 1):
                            Y_[oY+I] = TM*Y_[oY+I-1] - Y_[oY+I-2]
                            TM = TM + TX
                        return
                    if _p5 == 610:
                        AKM = max(3.0 - FN, 0.0)
                        KM = int(AKM)
                        TFN = FN + KM
                        TA = (GLN + TFN - 0.9189385332 - 0.0833333333/TFN)/(TFN + 0.5)
                        TA = XO2L - TA
                        TB = -((1.0 - 1.5/TFN)/TFN)
                        AKM = TOLLN/(-TA + sqrt(TA*TA - TOLLN*TB)) + 1.5
                        IN = KM + int(AKM)
                        _p5 = 660
                        continue
                    if _p5 == 620:
                        GLN = WK[2] + WK[1]
                        if WK[5] > 30.0:
                            _p5 = 640
                            continue
                        RDEN = (PP[3]*WK[5] + PP[2])*WK[5] + 1.0
                        RZDEN = PP[0] + PP[1]*WK[5]
                        TA = RZDEN/RDEN
                        if not WK[0] < 0.1:
                            TB = GLN/WK[4]
                            _p5 = 650
                            continue
                        _p5 = 630
                    if _p5 == 630:
                        TB = (1.259921049 + (0.167989473 + 0.0887944358*WK[0])*WK[0])/WK[6]
                        _p5 = 650
                        continue
                    if _p5 == 640:
                        TA = 0.5*TOLLN/WK[3]
                        TA = ((0.049382716*TA - 0.1111111111)*TA + 0.6666666667)*TA*WK[5]
                        if WK[0] < 0.1:
                            _p5 = 630
                            continue
                        TB = GLN/WK[4]
                        _p5 = 650
                    if _p5 == 650:
                        IN = int(TA/TB + 1.5)
                        if IN > INLIM:
                            _p5 = 310
                            continue
                        _p5 = 660
                    if _p5 == 660:
                        DTM = FNI + IN
                        TRX = 2.0/X
                        TM = (DTM + FNF)*TRX
                        TA = 0.0
                        TB = TOL
                        KK = 1
                        AK = 1.0
                        _p5 = 670
                    if _p5 == 670:
                        for I in range(1, IN + 1):
                            S = TB
                            TB = TM*TB - TA
                            TA = S
                            DTM = DTM - 1.0
                            TM = (DTM + FNF)*TRX
                        if KK == 1:
                            S = TEMP[2]
                            SA = TA/TB
                            TA = S
                            TB = S
                            if not abs(S) > SLIM:
                                TA = TA*RTOL
                                TB = TB*RTOL
                                AK = TOL
                            TA = TA*SA
                            KK = 2
                            IN = NS
                            if NS != 0:
                                _p5 = 670
                                continue
                        _p5 = 690
                    if _p5 == 690:
                        Y_[oY+NN] = TB*AK
                        NZ_[oNZ] = N - NN
                        if NN == 1:
                            return
                        K = NN - 1
                        S = TB
                        TB = TM*TB - TA
                        TA = S
                        Y_[oY+K] = TB*AK
                        if NN == 2:
                            return
                        DTM = DTM - 1.0
                        TM = (DTM + FNF)*TRX
                        K = NN - 2
                        for I in range(3, NN + 1):
                            S = TB
                            TB = TM*TB - TA
                            TA = S
                            Y_[oY+K] = TB*AK
                            DTM = DTM - 1.0
                            TM = (DTM + FNF)*TRX
                            K = K - 1
                        return
                    break
            _p1 = 710
        if _p1 == 710:
            xermsg((['SLATEC'], 0), (['DBESJ'], 0), (['ORDER, ALPHA, LESS THAN ZERO.'], 0), ([2], 0), ([1], 0))
            return
        if _p1 == 720:
            xermsg((['SLATEC'], 0), (['DBESJ'], 0), (['N LESS THAN ONE.'], 0), ([2], 0), ([1], 0))
            return
        if _p1 == 730:
            xermsg((['SLATEC'], 0), (['DBESJ'], 0), (['X LESS THAN ZERO.'], 0), ([2], 0), ([1], 0))
            return
        break
