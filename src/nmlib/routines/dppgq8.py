from .._rt import _idiv, _pow, _sign, log, sqrt
from .d1mach import d1mach
from .dppval import dppval
from .i1mach import i1mach
from .xermsg import xermsg

KML = 6
KMX = 5000
NLMN = 1
SQ2 = 1.41421356
W1 = 0.362683783378362
W2 = 0.31370664587788727
W3 = 0.22238103445337448
W4 = 0.10122853629037626
X1 = 0.1834346424956498
X2 = 0.525532409916329
X3 = 0.7966664774136267
X4 = 0.9602898564975363

def dppgq8(_FUN, _LDC, _C, _XI, _LXI, _KK, _ID, _A, _B, _INPPV, _ERR, _ANS, _IERR):
    """Subsidiary to DPFQAD"""
    LDC = _LDC[0][_LDC[1]]
    LXI = _LXI[0][_LXI[1]]
    KK = _KK[0][_KK[1]]
    ID = _ID[0][_ID[1]]
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    INPPV_, oINPPV = _INPPV
    ERR_, oERR = _ERR
    ANS_, oANS = _ANS
    IERR_, oIERR = _IERR
    K = L = LMN = LMX = MXL = NBITS = NIB = NLMX = 0
    AE = ANIB = AREA = BE = CC = EE = EF = EPS = EST = GL = GLR = TOL = 0.0
    VR = X = H = 0.0
    C_, oC_ = _C
    s1C = LDC
    oC = oC_ - s1C - 1
    XI_, oXI_ = _XI
    oXI = oXI_ - 1
    LR = [0]*60
    AA = [0.0]*60
    GR = [0.0]*60
    HH = [0.0]*60
    VL = [0.0]*60
    def G8(X_f, H_f): return H_f*(W1*(_FUN(([X_f - X1*H_f], 0))*dppval(_LDC, _C, _XI, _LXI, _KK, _ID, ([X_f - X1*H_f], 0), _INPPV) + _FUN(([X_f + X1*H_f], 0))*dppval(_LDC, _C, _XI, _LXI, _KK, _ID, ([X_f + X1*H_f], 0), _INPPV)) + W2*(_FUN(([X_f - X2*H_f], 0))*dppval(_LDC, _C, _XI, _LXI, _KK, _ID, ([X_f - X2*H_f], 0), _INPPV) + _FUN(([X_f + X2*H_f], 0))*dppval(_LDC, _C, _XI, _LXI, _KK, _ID, ([X_f + X2*H_f], 0), _INPPV)) + (W3*(_FUN(([X_f - X3*H_f], 0))*dppval(_LDC, _C, _XI, _LXI, _KK, _ID, ([X_f - X3*H_f], 0), _INPPV) + _FUN(([X_f + X3*H_f], 0))*dppval(_LDC, _C, _XI, _LXI, _KK, _ID, ([X_f + X3*H_f], 0), _INPPV)) + W4*(_FUN(([X_f - X4*H_f], 0))*dppval(_LDC, _C, _XI, _LXI, _KK, _ID, ([X_f - X4*H_f], 0), _INPPV) + _FUN(([X_f + X4*H_f], 0))*dppval(_LDC, _C, _XI, _LXI, _KK, _ID, ([X_f + X4*H_f], 0), _INPPV))))
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            K = i1mach(([14], 0))
            ANIB = d1mach(([5], 0))*K/0.30102
            NBITS = int(ANIB)
            NLMX = min(_idiv(NBITS*5, 8), 60)
            ANS_[oANS] = 0.0
            IERR_[oIERR] = 1
            BE = 0.0
            if A != B:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        LMX = NLMX
                        LMN = NLMN
                        if B != 0.0:
                            if _sign(1.0, B)*A <= 0.0:
                                _p2 = 10
                                continue
                            CC = abs(1.0 - A/B)
                            if CC > 0.1:
                                _p2 = 10
                                continue
                            if CC <= 0.0:
                                _p1 = 140
                                _j = 140
                                break
                            ANIB = 0.5 - log(CC)/0.69314718
                            NIB = int(ANIB)
                            LMX = min(NLMX, NBITS - NIB - 7)
                            if LMX < 1:
                                _p2 = 130
                                continue
                            LMN = min(LMN, LMX)
                        _p2 = 10
                    if _p2 == 10:
                        TOL = max(abs(ERR_[oERR]), _pow(2.0, 5 - NBITS))/2.0
                        if ERR_[oERR] == 0.0:
                            TOL = sqrt(d1mach(([4], 0)))
                        EPS = TOL
                        HH[0] = (B - A)/4.0
                        AA[0] = A
                        LR[0] = 1
                        L = 1
                        EST = G8(AA[L-1] + 2.0*HH[L-1], 2.0*HH[L-1])
                        K = 8
                        AREA = abs(EST)
                        EF = 0.5
                        MXL = 0
                        _p2 = 20
                    if _p2 == 20:
                        GL = G8(AA[L-1] + HH[L-1], HH[L-1])
                        GR[L-1] = G8(AA[L-1] + 3.0*HH[L-1], HH[L-1])
                        K = K + 16
                        AREA = AREA + (abs(GL) + abs(GR[L-1]) - abs(EST))
                        GLR = GL + GR[L-1]
                        EE = abs(EST - GLR)*EF
                        AE = max(EPS*AREA, TOL*abs(GLR))
                        _t3 = EE - AE
                        if _t3 <= 0:
                            _p2 = 40
                            continue
                        _p2 = 50
                        continue
                    if _p2 == 30:
                        MXL = 1
                        _p2 = 40
                    if _p2 == 40:
                        BE = BE + (EST - GLR)
                        _t4 = LR[L-1]
                        if _t4 <= 0:
                            _p2 = 60
                            continue
                        _p2 = 80
                        continue
                    if _p2 == 50:
                        if K > KMX:
                            LMX = KML
                        if L >= LMX:
                            _p2 = 30
                            continue
                        L = L + 1
                        EPS = EPS*0.5
                        EF = EF/SQ2
                        HH[L-1] = HH[L-2]*0.5
                        LR[L-1] = -1
                        AA[L-1] = AA[L-2]
                        EST = GL
                        _p2 = 20
                        continue
                    if _p2 == 60:
                        VL[L-1] = GLR
                        _p2 = 70
                    if _p2 == 70:
                        EST = GR[L-2]
                        LR[L-1] = 1
                        AA[L-1] = AA[L-1] + 4.0*HH[L-1]
                        _p2 = 20
                        continue
                    if _p2 == 80:
                        VR = GLR
                        while True:
                            if not L <= 1:
                                _p5 = 0
                                while True:
                                    if _p5 == 0:
                                        L = L - 1
                                        EPS = EPS*2.0
                                        EF = EF*SQ2
                                        _t6 = LR[L-1]
                                        if _t6 <= 0:
                                            _p5 = 100
                                            continue
                                        _p5 = 110
                                        continue
                                    if _p5 == 100:
                                        VL[L-1] = VL[L] + VR
                                        _p2 = 70
                                        _j = 70
                                        break
                                    if _p5 == 110:
                                        VR = VL[L] + VR
                                        _j = 90
                                        break
                                    break
                                if _j in (90,):
                                    _j = 0; continue
                                if _j: break
                            break
                        if _j:
                            _j = 0; continue
                        ANS_[oANS] = VR
                        if MXL == 0 or abs(BE) <= 2.0*TOL*AREA:
                            _p1 = 140
                            _j = 140
                            break
                        IERR_[oIERR] = 2
                        xermsg((['SLATEC'], 0), (['DPPGQ8'], 0), (['ANS IS PROBABLY INSUFFICIENTLY ACCURATE.'], 0), ([3], 0), ([1], 0))
                        _p1 = 140
                        _j = 140
                        break
                    if _p2 == 130:
                        IERR_[oIERR] = -1
                        xermsg((['SLATEC'], 0), (['DPPGQ8'], 0), (['A AND B ARE TOO NEARLY EQUAL TO ALLOW NORMAL ' + 'INTEGRATION.  ANSWER IS SET TO ZERO, AND IERR=-1.'], 0), ([1], 0), ([-1], 0))
                    break
                if _j:
                    _j = 0; continue
            _p1 = 140
        if _p1 == 140:
            if ERR_[oERR] < 0.0:
                ERR_[oERR] = BE
            return
        break
