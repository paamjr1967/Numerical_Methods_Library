from .d1mach import d1mach
from .i1mach import i1mach

B = [1.0, -0.5, 0.25, -0.0625, 0.046875, -0.06640625, 0.1513671875, -0.506103515625, 2.33319091796875, 
    -14.184097290039062, 109.94193649291992, -1058.2474756240845, 12384.24342417717, -173160.49590593576, 
    2851034.290849611, -54596461.93224452, 1203161746.680753, -30232631527.14523, 859229286072.3196, 
    -27423310409777.605, 976664637943633.2, -3.859315868384504e+16]

def dhkseq(_X, _M, _H, _IERR):
    """Subsidiary to DBSKIN"""
    X = _X[0][_X[1]]
    M = _M[0][_M[1]]
    IERR_, oIERR = _IERR
    I = J = K = MX = NX = 0
    FK = FLN = FN = FNP = HRX = RLN = RXSQ = R1M5 = S = SLOPE = T = TK = 0.0
    TST = WDTOL = XDMY = XH = XINC = XM = XMIN = YINT = 0.0
    H_, oH_ = _H
    oH = oH_ - 1
    TRM = [0.0]*22
    TRMH = [0.0]*25
    TRMR = [0.0]*25
    U = [0.0]*25
    V = [0.0]*25
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 0
            WDTOL = max(d1mach(([4], 0)), 1e-18)
            FN = float(M - 1)
            FNP = FN + 1.0
            R1M5 = d1mach(([5], 0))
            RLN = R1M5*i1mach(([14], 0))
            RLN = min(RLN, 18.06)
            FLN = max(RLN, 3.0) - 3.0
            YINT = 3.5 + 0.4*FLN
            SLOPE = 0.21 + FLN*(0.0006038*FLN + 0.008677)
            XM = YINT + SLOPE*FN
            MX = int(XM) + 1
            XMIN = float(MX)
            XDMY = X
            XINC = 0.0
            if not X >= XMIN:
                NX = int(X)
                XINC = XMIN - NX
                XDMY = X + XINC
            RXSQ = 1.0/(XDMY*XDMY)
            HRX = 0.5/XDMY
            TST = 0.5*WDTOL
            T = FNP*HRX
            S = T*B[2]
            if not abs(S) < TST:
                TK = 2.0
                for K in range(4, 23):
                    T = T*((TK + FN + 1.0)/(TK + 1.0))*((TK + FN)/(TK + 2.0))*RXSQ
                    TRM[K-1] = T*B[K-1]
                    if abs(TRM[K-1]) < TST:
                        _p1 = 30
                        _j = 30
                        break
                    S = S + TRM[K-1]
                    TK = TK + 2.0
                if _j:
                    _j = 0; continue
                IERR_[oIERR] = 2
                return
            _p1 = 30
        if _p1 == 30:
            H_[oH+M] = S + 0.5
            if M != 1:
                for I in range(2, M + 1):
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            FNP = FN
                            FN = FN - 1.0
                            S = FNP*HRX*B[2]
                            if not abs(S) < TST:
                                FK = FNP + 3.0
                                for K in range(4, 23):
                                    TRM[K-1] = TRM[K-1]*FNP/FK
                                    if abs(TRM[K-1]) < TST:
                                        _p2 = 50
                                        _j = 50
                                        break
                                    S = S + TRM[K-1]
                                    FK = FK + 2.0
                                if _j:
                                    _j = 0; continue
                                IERR_[oIERR] = 2
                                return
                            _p2 = 50
                        if _p2 == 50:
                            MX = M - I + 1
                            H_[oH+MX] = S + 0.5
                        break
            if XINC == 0.0:
                return
            XH = X + 0.5
            S = 0.0
            NX = int(XINC)
            for I in range(1, NX + 1):
                TRMR[I-1] = X/(X + NX - I)
                U[I-1] = TRMR[I-1]
                TRMH[I-1] = X/(XH + NX - I)
                V[I-1] = TRMH[I-1]
                S = S + U[I-1] - V[I-1]
            MX = NX + 1
            TRMR[MX-1] = X/XDMY
            U[MX-1] = TRMR[MX-1]
            H_[oH+1] = H_[oH+1]*TRMR[MX-1] + S
            if M == 1:
                return
            for J in range(2, M + 1):
                S = 0.0
                for I in range(1, NX + 1):
                    TRMR[I-1] = TRMR[I-1]*U[I-1]
                    TRMH[I-1] = TRMH[I-1]*V[I-1]
                    S = S + TRMR[I-1] - TRMH[I-1]
                TRMR[MX-1] = TRMR[MX-1]*U[MX-1]
                H_[oH+J] = H_[oH+J]*TRMR[MX-1] + S
            return
        break
