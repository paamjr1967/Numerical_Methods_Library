from .._rt import _idiv, _pow, _sign, log, sqrt
from .d1mach import d1mach
from .i1mach import i1mach
from .xermsg import xermsg

SQ2_ = [0.0]
W1_ = [0.0]
W2_ = [0.0]
W3_ = [0.0]
W4_ = [0.0]
KML = 7
KMX = 5000
NBITS_ = [0]
NLMN = 2
NLMX_ = [0]
FIRST_ = [True]

def dqnc79(_FUN, _A, _B, _ERR, _ANS, _IERR, _K):
    """Integrate a function using a 7-point adaptive Newton-Cotes quadrature rule."""
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    ERR = _ERR[0][_ERR[1]]
    ANS_, oANS = _ANS
    IERR_, oIERR = _IERR
    K_, oK = _K
    BLOCAL_ = [0.0]
    AE = AREA = BANK = C = CE = EE = EF = EPS = Q13 = Q7 = Q7L = TEST = 0.0
    TOL = VR = 0.0
    I = L = LMN = LMX = NIB = 0
    AA = [0.0]*99
    F = [0.0]*13
    F1 = [0.0]*99
    F2 = [0.0]*99
    F3 = [0.0]*99
    F4 = [0.0]*99
    F5 = [0.0]*99
    F6 = [0.0]*99
    F7 = [0.0]*99
    HH = [0.0]*99
    Q7R = [0.0]*99
    VL = [0.0]*99
    LR = [0]*99
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                W1_[0] = 0.29285714285714287
                W2_[0] = 1.542857142857143
                W3_[0] = 0.19285714285714287
                W4_[0] = 1.9428571428571428
                NBITS_[0] = int(d1mach(([5], 0))*i1mach(([14], 0))/0.30102)
                NLMX_[0] = min(99, _idiv(NBITS_[0]*4, 5))
                SQ2_[0] = 1.4142135623730951
            FIRST_[0] = False
            ANS_[oANS] = 0.0
            IERR_[oIERR] = 1
            CE = 0.0
            if A == B:
                IERR_[oIERR] = -1
                xermsg((['SLATEC'], 0), (['DQNC79'], 0), (['A and B are too nearly equal to allow normal integration. $$' + 'ANS is set to zero and IERR to -1.'], 0), ([-1], 0), ([-1], 0))
                return
            LMX = NLMX_[0]
            LMN = NLMN
            if B != 0.0:
                if _sign(1.0, B)*A <= 0.0:
                    _p1 = 100
                    continue
                C = abs(1.0 - A/B)
                if C > 0.1:
                    _p1 = 100
                    continue
                if C <= 0.0:
                    IERR_[oIERR] = -1
                    xermsg((['SLATEC'], 0), (['DQNC79'], 0), (['A and B are too nearly equal to allow normal integration. $$' + 'ANS is set to zero and IERR to -1.'], 0), ([-1], 0), ([-1], 0))
                    return
                NIB = int(0.5 - log(C)/log(2.0))
                LMX = min(NLMX_[0], NBITS_[0] - NIB - 4)
                if LMX < 2:
                    IERR_[oIERR] = -1
                    xermsg((['SLATEC'], 0), (['DQNC79'], 0), (['A and B are too nearly equal to allow normal integration. $$' + 'ANS is set to zero and IERR to -1.'], 0), ([-1], 0), ([-1], 0))
                    return
                LMN = min(LMN, LMX)
            _p1 = 100
        if _p1 == 100:
            TOL = max(abs(ERR), _pow(2.0, 5 - NBITS_[0]))
            if ERR == 0.0:
                TOL = sqrt(d1mach(([4], 0)))
            EPS = TOL
            HH[0] = (B - A)/12.0
            AA[0] = A
            LR[0] = 1
            for I in range(1, 12, 2):
                F[I-1] = _FUN(([A + (I - 1)*HH[0]], 0))
            BLOCAL_[0] = B
            F[12] = _FUN((BLOCAL_, 0))
            K_[oK] = 7
            L = 1
            AREA = 0.0
            Q7 = 0.0
            EF = 1.003921568627451
            BANK = 0.0
            _p1 = 120
        if _p1 == 120:
            for I in range(2, 13, 2):
                F[I-1] = _FUN(([AA[L-1] + (I - 1)*HH[L-1]], 0))
            K_[oK] = K_[oK] + 6
            Q7L = HH[L-1]*(W1_[0]*(F[0] + F[6]) + W2_[0]*(F[1] + F[5]) + (W3_[0]*(F[2] + F[4]) + W4_[0]*F[3]))
            Q7R[L-1] = HH[L-1]*(W1_[0]*(F[6] + F[12]) + W2_[0]*(F[7] + F[11]) + (W3_[0]*(F[8] + F[10]) + W4_[0]*F[9]))
            AREA = AREA + (abs(Q7L) + abs(Q7R[L-1]) - abs(Q7))
            if not L < LMN:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        Q13 = Q7L + Q7R[L-1]
                        EE = abs(Q7 - Q13)*EF
                        AE = EPS*AREA
                        TEST = min(AE + 0.8*BANK, 10.0*AE)
                        TEST = max(TEST, TOL*abs(Q13), 3e-05*TOL*AREA)
                        _t3 = EE - TEST
                        if _t3 <= 0:
                            _p2 = 150
                            continue
                        _p2 = 170
                        continue
                    if _p2 == 140:
                        CE = CE + (Q7 - Q13)
                        _p2 = 160
                        continue
                    if _p2 == 150:
                        CE = CE + (Q7 - Q13)/255.0
                        _p2 = 160
                    if _p2 == 160:
                        BANK = BANK + (AE - EE)
                        if BANK < 0.0:
                            BANK = 0.0
                        _t4 = LR[L-1]
                        if _t4 <= 0:
                            _p1 = 190
                            _j = 190
                            break
                        _p1 = 210
                        _j = 210
                        break
                    if _p2 == 170:
                        if K_[oK] > KMX:
                            LMX = min(KML, LMX)
                        if L >= LMX:
                            _p2 = 140
                            continue
                    break
                if _j:
                    _j = 0; continue
            L = L + 1
            EPS = EPS*0.5
            if L <= 17:
                EF = EF/SQ2_[0]
            HH[L-1] = HH[L-2]*0.5
            LR[L-1] = -1
            AA[L-1] = AA[L-2]
            Q7 = Q7L
            F1[L-1] = F[6]
            F2[L-1] = F[7]
            F3[L-1] = F[8]
            F4[L-1] = F[9]
            F5[L-1] = F[10]
            F6[L-1] = F[11]
            F7[L-1] = F[12]
            F[12] = F[6]
            F[10] = F[5]
            F[8] = F[4]
            F[6] = F[3]
            F[4] = F[2]
            F[2] = F[1]
            _p1 = 120
            continue
        if _p1 == 190:
            VL[L-1] = Q13
            _p1 = 200
        if _p1 == 200:
            Q7 = Q7R[L-2]
            LR[L-1] = 1
            AA[L-1] = AA[L-1] + 12.0*HH[L-1]
            F[0] = F1[L-1]
            F[2] = F2[L-1]
            F[4] = F3[L-1]
            F[6] = F4[L-1]
            F[8] = F5[L-1]
            F[10] = F6[L-1]
            F[12] = F7[L-1]
            _p1 = 120
            continue
        if _p1 == 210:
            VR = Q13
            while True:
                _p5 = 0
                while True:
                    if _p5 == 0:
                        if L <= 1:
                            ANS_[oANS] = VR
                            if abs(CE) <= 2.0*TOL*AREA:
                                return
                            IERR_[oIERR] = 2
                            xermsg((['SLATEC'], 0), (['DQNC79'], 0), (['ANS is probably insufficiently accurate.'], 0), ([2], 0), ([1], 0))
                            return
                        if L <= 17:
                            EF = EF*SQ2_[0]
                        EPS = EPS*2.0
                        L = L - 1
                        _t6 = LR[L-1]
                        if _t6 <= 0:
                            _p5 = 230
                            continue
                        _p5 = 240
                        continue
                    if _p5 == 230:
                        VL[L-1] = VL[L] + VR
                        _p1 = 200
                        _j = 200
                        break
                    if _p5 == 240:
                        VR = VL[L] + VR
                        _j = 220
                        break
                    break
                if _j in (220,):
                    _j = 0; continue
                if _j: break
                break
            if _j:
                _j = 0; continue
        break
