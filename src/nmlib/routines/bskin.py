from .._rt import _idiv, exp, log
from .bkias import bkias
from .bkisr import bkisr
from .exint import exint
from .gamrn import gamrn
from .i1mach import i1mach
from .r1mach import r1mach

HRTPI = 0.886226925452758
A = [1.0, 0.5, 0.375, 0.3125, 0.2734375, 0.24609375, 0.2255859375, 0.20947265625, 0.196380615234375, 
    0.1854705810546875, 0.17619705200195312, 0.16818809509277344, 0.1611802577972412, 0.15498101711273193, 
    0.14944598078727722, 0.14446444809436798, 0.13994993409141898, 0.13583375955931842, 0.13206059957155958, 
    0.1285853206354659, 0.12537068761957926, 0.12238567124768451, 0.11960417871932805, 0.11700408787760352, 
    0.11456650271348678, 0.11227517265921705, 0.11011603472346287, 0.1080768488952506, 0.10614690516497827, 
    0.10431678611040968, 0.10257817300856951, 0.10092368634714097, 0.09934675374796689, 0.09784149990330074, 
    0.09640265431648748, 0.09502547354053767, 0.09370567529691909, 0.09243938238750125, 0.09122307472450782, 
    0.09005354812547567, 0.08892787877390723, 0.08784339244739617, 0.08679763777540335, 0.08578836291754982, 
    0.08481349515712312, 0.08387112298871065, 0.08295948034752901, 0.08207693268425742, 0.08122196463546306, 
    0.08039316907795835]

def bskin(_X, _N, _KODE, _M, _Y, _NZ, _IERR):
    """Compute repeated integrals of the K-zero Bessel function."""
    X = _X[0][_X[1]]
    N = _N[0][_N[1]]
    KODE = _KODE[0][_KODE[1]]
    M = _M[0][_M[1]]
    NZ_, oNZ = _NZ
    IERR_, oIERR = _IERR
    NE_ = [0]
    GR_ = [0.0]
    W_ = [0.0]
    I = ICASE = IL = I1M = K = KK = KTRMS = M3 = NFLG = NL = NLIM = NN = 0
    NP = NS = NT = 0
    ENLIM = FN = HN = SS = TOL = T1 = T2 = XLIM = XNLIM = XP = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    EXI = [0.0]*102
    H = [0.0]*31
    YS = [0.0, 0.0, 0.0]
    YSS = [0.0, 0.0, 0.0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 0
            NZ_[oNZ] = 0
            if X < 0.0:
                IERR_[oIERR] = 1
            if N < 0:
                IERR_[oIERR] = 1
            if KODE < 1 or KODE > 2:
                IERR_[oIERR] = 1
            if M < 1:
                IERR_[oIERR] = 1
            if X == 0.0 and N == 0:
                IERR_[oIERR] = 1
            if IERR_[oIERR] != 0:
                return
            if X == 0.0:
                FN = float(N)
                HN = 0.5*FN
                GR_[0] = gamrn(([HN], 0))
                Y_[oY+1] = HRTPI*GR_[0]
                if M == 1:
                    return
                Y_[oY+2] = HRTPI/(HN*GR_[0])
                if M == 2:
                    return
                _r2 = range(3, M + 1)
                for K in _r2:
                    Y_[oY+K] = FN*Y_[oY+K-2]/(FN + 1.0)
                    FN = FN + 1.0
                else: K = _r2.start + len(_r2)*_r2.step
                return
            I1M = -i1mach(([12], 0))
            T1 = 2.3026*r1mach(([5], 0))*I1M
            XLIM = T1 - 3.228086
            T2 = T1 + N + M - 1
            if T2 > 1000.0:
                XLIM = T1 - 0.5*(log(T2) - 0.451583)
            if not (X > XLIM and KODE == 1):
                _p3 = 0
                while True:
                    if _p3 == 0:
                        TOL = max(r1mach(([4], 0)), 1e-18)
                        I1M = i1mach(([11], 0))
                        XNLIM = 0.287823*(I1M - 1)*r1mach(([5], 0))
                        ENLIM = exp(XNLIM)
                        NLIM = int(ENLIM) + 2
                        NLIM = min(100, NLIM)
                        NLIM = max(20, NLIM)
                        M3 = min(M, 3)
                        NL = N + M - 1
                        if X > 2.0:
                            _p3 = 130
                            continue
                        if N > NLIM:
                            _p3 = 280
                            continue
                        NFLG = 0
                        NN = N
                        if not NL <= 2:
                            M3 = 3
                            NN = 0
                            NFLG = 1
                        XP = 1.0
                        if KODE == 2:
                            XP = exp(X)
                        for I in range(1, M3 + 1):
                            bkisr(_X, ([NN], 0), (W_, 0), _IERR)
                            if IERR_[oIERR] != 0:
                                return
                            W_[0] = W_[0]*XP
                            if not NN < N:
                                KK = NN - N + 1
                                Y_[oY+KK] = W_[0]
                            YS[I-1] = W_[0]
                            NN = NN + 1
                        if NFLG == 0:
                            return
                        NS = NN
                        XP = 1.0
                        _p3 = 90
                    if _p3 == 90:
                        FN = float(NS - 1)
                        IL = NL - NS + 1
                        if IL <= 0:
                            return
                        for I in range(1, IL + 1):
                            T1 = YS[1]
                            T2 = YS[2]
                            YS[2] = (X*(YS[0] - YS[2]) + (FN - 1.0)*YS[1])/FN
                            YS[1] = T2
                            YS[0] = T1
                            FN = FN + 1.0
                            if not NS < N:
                                KK = NS - N + 1
                                Y_[oY+KK] = YS[2]*XP
                            NS = NS + 1
                        return
                    if _p3 == 130:
                        W_[0] = X + 0.5
                        NT = int(W_[0])
                        if NL > NT:
                            _p3 = 270
                            continue
                        ICASE = 0
                        NN = NL
                        NFLG = min(M - M3, 1)
                        _p3 = 140
                    if _p3 == 140:
                        KK = _idiv(NLIM - NN, 2)
                        KTRMS = max(0, KK)
                        NS = NN + 1
                        NP = NN - M3 + 1
                        XP = 1.0
                        if KODE == 1:
                            XP = exp(-X)
                        for I in range(1, M3 + 1):
                            KK = I
                            bkias(_X, ([NP], 0), ([KTRMS], 0), (A, 0), (W_, 0), ([KK], 0), (NE_, 0), (GR_, 0), (H, 0), _IERR)
                            if IERR_[oIERR] != 0:
                                return
                            YS[I-1] = W_[0]
                            NP = NP + 1
                        if KTRMS != 0:
                            NE_[0] = KTRMS + KTRMS + 1
                            NP = NN - M3 + 2
                            exint(_X, ([NP], 0), ([2], 0), (NE_, 0), ([TOL], 0), (EXI, 0), _NZ, _IERR)
                            if NZ_[oNZ] != 0:
                                _p1 = 320
                                _j = 320
                                break
                            if IERR_[oIERR] == 2:
                                return
                        for I in range(1, M3 + 1):
                            SS = 0.0
                            if KTRMS != 0:
                                KK = I + KTRMS + KTRMS - 2
                                IL = KTRMS
                                _r4 = range(1, KTRMS + 1)
                                for K in _r4:
                                    SS = SS + A[IL-1]*EXI[KK-1]
                                    KK = KK - 2
                                    IL = IL - 1
                                else: K = _r4.start + len(_r4)*_r4.step
                            YS[I-1] = YS[I-1] + SS
                        if ICASE != 1:
                            if NFLG != 0:
                                _p3 = 220
                                continue
                        for I in range(1, M3 + 1):
                            Y_[oY+I] = YS[I-1]*XP
                        if ICASE == 1 and NFLG == 1:
                            _p3 = 90
                            continue
                        return
                    if _p3 == 220:
                        KK = NN - N + 1
                        K = M3
                        for I in range(1, M3 + 1):
                            Y_[oY+KK] = YS[K-1]*XP
                            YSS[I-1] = YS[I-1]
                            KK = KK - 1
                            K = K - 1
                        IL = KK
                        if not IL <= 0:
                            FN = float(NN - 3)
                            for I in range(1, IL + 1):
                                T1 = YS[1]
                                T2 = YS[0]
                                YS[0] = YS[1] + ((FN + 2.0)*YS[2] - (FN + 1.0)*YS[0])/X
                                YS[1] = T2
                                YS[2] = T1
                                Y_[oY+KK] = YS[0]*XP
                                KK = KK - 1
                                FN = FN - 1.0
                        if ICASE != 2:
                            return
                        for I in range(1, M3 + 1):
                            YS[I-1] = YSS[I-1]
                        _p3 = 90
                        continue
                    if _p3 == 270:
                        if N < NT:
                            _p3 = 290
                            continue
                        _p3 = 280
                    if _p3 == 280:
                        NN = N + M3 - 1
                        NFLG = min(M - M3, 1)
                        ICASE = 1
                        _p3 = 140
                        continue
                    if _p3 == 290:
                        NN = NT + 1
                        NFLG = min(M - M3, 1)
                        ICASE = 2
                        _p3 = 140
                        continue
                    break
                if _j:
                    _j = 0; continue
            _p1 = 320
        if _p1 == 320:
            NZ_[oNZ] = M
            for I in range(1, M + 1):
                Y_[oY+I] = 0.0
            return
        break
