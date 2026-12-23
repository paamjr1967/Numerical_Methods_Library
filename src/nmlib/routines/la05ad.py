from .._rt import _common, _idiv, _io, _pad
from .d1mach import d1mach
from .la05ed import la05ed
from .mc20ad import mc20ad
from .xermsg import xermsg
from .xsetun import xsetun

C_LA05DD = _common('LA05DD', 7)
EPS_ = [0.0]
FIRST_ = [True]

def la05ad(_A, _IND, _NZ, _IA, _N, _IP, _IW, _W, _G, _U):
    """Subsidiary to DSPLP"""
    NZ_, oNZ = _NZ
    IA = _IA[0][_IA[1]]
    N = _N[0][_N[1]]
    G_, oG = _G
    U_, oU = _U
    AMAX = AU = AM = 0.0
    XERN0 = XERN1 = XERN2 = '        '
    I = J = L = K = MCP = IR = KL = II = KP = KR = IN = IPV = 0
    JCOST = KCOST = K1 = K2 = KK = KJ = IPP = JP = IL = KPC = KLC = KC = 0
    NZC = NC = KRL = KNP = KQ = KPL = KS = KN = 0
    A_, oA_ = _A
    oA = oA_ - 1
    IND_, oIND_ = _IND
    s1IND = IA
    oIND = oIND_ - s1IND - 1
    IP_, oIP_ = _IP
    s1IP = N
    oIP = oIP_ - s1IP - 1
    IW_, oIW_ = _IW
    s1IW = N
    oIW = oIW_ - s1IW - 1
    W_, oW_ = _W
    oW = oW_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                EPS_[0] = 2.0*d1mach(([4], 0))
            FIRST_[0] = False
            xsetun((C_LA05DD, 1))
            if U_[oU] > 1.0:
                U_[oU] = 1.0
            if U_[oU] < EPS_[0]:
                U_[oU] = EPS_[0]
            if N < 1:
                if C_LA05DD[1] > 0:
                    xermsg((['SLATEC'], 0), (['LA05AD'], 0), (['THE ORDER OF THE SYSTEM, N, IS NOT POSITIVE.'], 0), ([-1], 0), ([1], 0))
                G_[oG] = -1.0
                return
            G_[oG] = 0.0
            _r2 = range(1, N + 1)
            for I in _r2:
                W_[oW+I] = 0.0
                _r3 = range(1, 6)
                for J in _r3:
                    IW_[oIW+I+J*s1IW] = 0
                else: J = _r3.start + len(_r3)*_r3.step
            else: I = _r2.start + len(_r2)*_r2.step
            L = 1
            C_LA05DD[3] = NZ_[oNZ]
            for IDUMMY in range(1, NZ_[oNZ] + 1):
                _p4 = 0
                while True:
                    if _p4 == 0:
                        if L > C_LA05DD[3]:
                            _p1 = 90
                            _j = 90
                            break
                        _r5 = range(L, C_LA05DD[3] + 1)
                        for K in _r5:
                            if abs(A_[oA+K]) <= C_LA05DD[0]:
                                _p4 = 70
                                _j = 70
                                break
                            I = IND_[oIND+K+s1IND]
                            J = IND_[oIND+K+2*s1IND]
                            G_[oG] = max(abs(A_[oA+K]), G_[oG])
                            if I < 1 or I > N:
                                _p1 = 680
                                _j = 680
                                break
                            if J < 1 or J > N:
                                _p1 = 680
                                _j = 680
                                break
                            IW_[oIW+I+s1IW] = IW_[oIW+I+s1IW] + 1
                            IW_[oIW+J+2*s1IW] = IW_[oIW+J+2*s1IW] + 1
                        else: K = _r5.start + len(_r5)*_r5.step
                        if _j in (70,):
                            _j = 0; continue
                        if _j: break
                        _p1 = 90
                        _j = 90
                        break
                    if _p4 == 70:
                        L = K
                        A_[oA+L] = A_[oA+C_LA05DD[3]]
                        IND_[oIND+L+s1IND] = IND_[oIND+C_LA05DD[3]+s1IND]
                        IND_[oIND+L+2*s1IND] = IND_[oIND+C_LA05DD[3]+2*s1IND]
                        C_LA05DD[3] = C_LA05DD[3] - 1
                    break
                if _j: break
            if _j:
                _j = 0; continue
            _p1 = 90
        if _p1 == 90:
            C_LA05DD[2] = 0
            C_LA05DD[5] = C_LA05DD[3]
            C_LA05DD[6] = C_LA05DD[5]
            MCP = max(_idiv(N, 10), 20)
            C_LA05DD[4] = 0
            K = 1
            _r6 = range(1, N + 1)
            for IR in _r6:
                K = K + IW_[oIW+IR+2*s1IW]
                IP_[oIP+IR+2*s1IP] = K
                _r7 = range(1, 3)
                for L in _r7:
                    if IW_[oIW+IR+L*s1IW] <= 0:
                        if C_LA05DD[1] > 0:
                            XERN1 = _pad(_io.sformat('(I8)', [L]), 8)
                            xermsg((['SLATEC'], 0), (['LA05AD'], 0), (['ROW OR COLUMN HAS NO ' + 'ELEMENTS.  HERE INDEX = ' + XERN1], 0), ([-2], 0), ([1], 0))
                        G_[oG] = -2.0
                        return
                else: L = _r7.start + len(_r7)*_r7.step
            else: IR = _r6.start + len(_r6)*_r6.step
            mc20ad(_N, (C_LA05DD, 3), _A, (IND_, oIND+2*s1IND+1), _IP, (IND_, oIND+s1IND+1), ([0], 0))
            KL = C_LA05DD[3]
            _r8 = range(1, N + 1)
            for II in _r8:
                IR = N + 1 - II
                KP = IP_[oIP+IR+s1IP]
                _r9 = range(KP, KL + 1)
                for K in _r9:
                    J = IND_[oIND+K+2*s1IND]
                    if IW_[oIW+J+5*s1IW] == IR:
                        if C_LA05DD[1] > 0:
                            XERN1 = _pad(_io.sformat('(I8)', [IR]), 8)
                            XERN2 = _pad(_io.sformat('(I8)', [J]), 8)
                            xermsg((['SLATEC'], 0), (['LA05AD'], 0), (['MORE THAN ONE MATRIX ' + 'ENTRY.  HERE ROW = ' + XERN1 + ' AND COL = ' + XERN2], 0), ([-4], 0), ([1], 0))
                        G_[oG] = -4.0
                        return
                    IW_[oIW+J+5*s1IW] = IR
                    KR = IP_[oIP+J+2*s1IP] - 1
                    IP_[oIP+J+2*s1IP] = KR
                    IND_[oIND+KR+s1IND] = IR
                else: K = _r9.start + len(_r9)*_r9.step
                KL = KP - 1
            else: II = _r8.start + len(_r8)*_r8.step
            _r10 = range(1, 3)
            for L in _r10:
                _r11 = range(1, N + 1)
                for I in _r11:
                    NZ_[oNZ] = IW_[oIW+I+L*s1IW]
                    IN = IW_[oIW+NZ_[oNZ]+(L + 2)*s1IW]
                    IW_[oIW+NZ_[oNZ]+(L + 2)*s1IW] = I
                    IW_[oIW+I+(L + 6)*s1IW] = IN
                    IW_[oIW+I+(L + 4)*s1IW] = 0
                    if IN != 0:
                        IW_[oIW+IN+(L + 4)*s1IW] = I
                else: I = _r11.start + len(_r11)*_r11.step
            else: L = _r10.start + len(_r10)*_r10.step
            _r12 = range(1, N + 1)
            for IPV in _r12:
                _p13 = 0
                while True:
                    if _p13 == 0:
                        JCOST = N*N
                        _r14 = range(1, N + 1)
                        for NZ_[oNZ] in _r14:
                            _p15 = 0
                            while True:
                                if _p15 == 0:
                                    if JCOST <= (NZ_[oNZ] - 1)**2:
                                        _p13 = 250
                                        _j = 250
                                        break
                                    J = IW_[oIW+NZ_[oNZ]+4*s1IW]
                                    for IDUMMY in range(1, N + 1):
                                        if J <= 0:
                                            _p15 = 200
                                            _j = 200
                                            break
                                        KP = IP_[oIP+J+2*s1IP]
                                        KL = KP + IW_[oIW+J+2*s1IW] - 1
                                        _r16 = range(KP, KL + 1)
                                        for K in _r16:
                                            I = IND_[oIND+K+s1IND]
                                            KCOST = (NZ_[oNZ] - 1)*(IW_[oIW+I+s1IW] - 1)
                                            if not KCOST >= JCOST:
                                                if NZ_[oNZ] != 1:
                                                    AMAX = 0.0
                                                    K1 = IP_[oIP+I+s1IP]
                                                    K2 = IW_[oIW+I+s1IW] + K1 - 1
                                                    _r17 = range(K1, K2 + 1)
                                                    for KK in _r17:
                                                        AMAX = max(AMAX, abs(A_[oA+KK]))
                                                        if IND_[oIND+KK+2*s1IND] == J:
                                                            KJ = KK
                                                    else: KK = _r17.start + len(_r17)*_r17.step
                                                    if abs(A_[oA+KJ]) < AMAX*U_[oU]:
                                                        continue
                                                JCOST = KCOST
                                                IPP = I
                                                JP = J
                                                if JCOST <= (NZ_[oNZ] - 1)**2:
                                                    _p13 = 250
                                                    _j = 250
                                                    break
                                        else: K = _r16.start + len(_r16)*_r16.step
                                        if _j: break
                                        J = IW_[oIW+J+8*s1IW]
                                    if _j in (200,):
                                        _j = 0; continue
                                    if _j: break
                                    _p15 = 200
                                if _p15 == 200:
                                    I = IW_[oIW+NZ_[oNZ]+3*s1IW]
                                    for IDUMMY in range(1, N + 1):
                                        if I <= 0:
                                            _j = 240
                                            break
                                        AMAX = 0.0
                                        KP = IP_[oIP+I+s1IP]
                                        KL = KP + IW_[oIW+I+s1IW] - 1
                                        _r18 = range(KP, KL + 1)
                                        for K in _r18:
                                            AMAX = max(abs(A_[oA+K]), AMAX)
                                        else: K = _r18.start + len(_r18)*_r18.step
                                        AU = AMAX*U_[oU]
                                        _r19 = range(KP, KL + 1)
                                        for K in _r19:
                                            if not abs(A_[oA+K]) < AU:
                                                J = IND_[oIND+K+2*s1IND]
                                                KCOST = (NZ_[oNZ] - 1)*(IW_[oIW+J+2*s1IW] - 1)
                                                if KCOST >= JCOST:
                                                    continue
                                                JCOST = KCOST
                                                IPP = I
                                                JP = J
                                                if JCOST <= (NZ_[oNZ] - 1)**2:
                                                    _p13 = 250
                                                    _j = 250
                                                    break
                                        else: K = _r19.start + len(_r19)*_r19.step
                                        if _j: break
                                        I = IW_[oIW+I+7*s1IW]
                                    if _j: break
                                break
                            if _j in (240,):
                                _j = 0; continue
                            if _j: break
                        else: NZ_[oNZ] = _r14.start + len(_r14)*_r14.step
                        if _j:
                            _j = 0; continue
                        _p13 = 250
                    if _p13 == 250:
                        KP = IP_[oIP+JP+2*s1IP]
                        KL = IW_[oIW+JP+2*s1IW] + KP - 1
                        _r20 = range(1, 3)
                        for L in _r20:
                            _r21 = range(KP, KL + 1)
                            for K in _r21:
                                I = IND_[oIND+K+L*s1IND]
                                IL = IW_[oIW+I+(L + 4)*s1IW]
                                IN = IW_[oIW+I+(L + 6)*s1IW]
                                if IL != 0:
                                    IW_[oIW+IL+(L + 6)*s1IW] = IN
                                else:
                                    NZ_[oNZ] = IW_[oIW+I+L*s1IW]
                                    IW_[oIW+NZ_[oNZ]+(L + 2)*s1IW] = IN
                                if IN > 0:
                                    IW_[oIW+IN+(L + 4)*s1IW] = IL
                            else: K = _r21.start + len(_r21)*_r21.step
                            KP = IP_[oIP+IPP+s1IP]
                            KL = KP + IW_[oIW+IPP+s1IW] - 1
                        else: L = _r20.start + len(_r20)*_r20.step
                        IW_[oIW+IPP+5*s1IW] = -IPV
                        IW_[oIW+JP+6*s1IW] = -IPV
                        _r22 = range(KP, KL + 1)
                        for K in _r22:
                            _p23 = 0
                            while True:
                                if _p23 == 0:
                                    J = IND_[oIND+K+2*s1IND]
                                    KPC = IP_[oIP+J+2*s1IP]
                                    IW_[oIW+J+2*s1IW] = IW_[oIW+J+2*s1IW] - 1
                                    KLC = KPC + IW_[oIW+J+2*s1IW]
                                    _r24 = range(KPC, KLC + 1)
                                    for KC in _r24:
                                        if IPP == IND_[oIND+KC+s1IND]:
                                            _p23 = 310
                                            _j = 310
                                            break
                                    else: KC = _r24.start + len(_r24)*_r24.step
                                    if _j:
                                        _j = 0; continue
                                    _p23 = 310
                                if _p23 == 310:
                                    IND_[oIND+KC+s1IND] = IND_[oIND+KLC+s1IND]
                                    IND_[oIND+KLC+s1IND] = 0
                                    if J == JP:
                                        KR = K
                                break
                        else: K = _r22.start + len(_r22)*_r22.step
                        AU = A_[oA+KR]
                        A_[oA+KR] = A_[oA+KP]
                        A_[oA+KP] = AU
                        IND_[oIND+KR+2*s1IND] = IND_[oIND+KP+2*s1IND]
                        IND_[oIND+KP+2*s1IND] = JP
                        NZC = IW_[oIW+JP+2*s1IW]
                        if NZC != 0:
                            for NC in range(1, NZC + 1):
                                _p25 = 0
                                while True:
                                    if _p25 == 0:
                                        KC = IP_[oIP+JP+2*s1IP] + NC - 1
                                        IR = IND_[oIND+KC+s1IND]
                                        KR = IP_[oIP+IR+s1IP]
                                        KRL = KR + IW_[oIW+IR+s1IW] - 1
                                        _r26 = range(KR, KRL + 1)
                                        for KNP in _r26:
                                            if JP == IND_[oIND+KNP+2*s1IND]:
                                                _p25 = 340
                                                _j = 340
                                                break
                                        else: KNP = _r26.start + len(_r26)*_r26.step
                                        if _j:
                                            _j = 0; continue
                                        _p25 = 340
                                    if _p25 == 340:
                                        AM = A_[oA+KNP]
                                        A_[oA+KNP] = A_[oA+KR]
                                        A_[oA+KR] = AM
                                        IND_[oIND+KNP+2*s1IND] = IND_[oIND+KR+2*s1IND]
                                        IND_[oIND+KR+2*s1IND] = JP
                                        AM = -(A_[oA+KR]/A_[oA+KP])
                                        if not C_LA05DD[5] + IW_[oIW+IR+s1IW] + IW_[oIW+IPP+s1IW] + C_LA05DD[2] <= IA:
                                            if C_LA05DD[4] >= MCP or C_LA05DD[3] + IW_[oIW+IR+s1IW] + IW_[oIW+IPP+s1IW] + C_LA05DD[2] > IA:
                                                _p1 = 710
                                                _j = 710
                                                break
                                            la05ed(_A, (IND_, oIND+2*s1IND+1), _IP, _N, _IW, _IA, ([True], 0))
                                            KP = IP_[oIP+IPP+s1IP]
                                            KR = IP_[oIP+IR+s1IP]
                                        KRL = KR + IW_[oIW+IR+s1IW] - 1
                                        KQ = KP + 1
                                        KPL = KP + IW_[oIW+IPP+s1IW] - 1
                                        if not KQ > KPL:
                                            _r27 = range(KQ, KPL + 1)
                                            for K in _r27:
                                                J = IND_[oIND+K+2*s1IND]
                                                W_[oW+J] = A_[oA+K]
                                            else: K = _r27.start + len(_r27)*_r27.step
                                        IP_[oIP+IR+s1IP] = C_LA05DD[5] + 1
                                        IND_[oIND+KR+2*s1IND] = 0
                                        KR = KR + 1
                                        if not KR > KRL:
                                            for KS in range(KR, KRL + 1):
                                                J = IND_[oIND+KS+2*s1IND]
                                                AU = A_[oA+KS] + AM*W_[oW+J]
                                                IND_[oIND+KS+2*s1IND] = 0
                                                if not abs(AU) <= C_LA05DD[0]:
                                                    G_[oG] = max(G_[oG], abs(AU))
                                                    C_LA05DD[5] = C_LA05DD[5] + 1
                                                    A_[oA+C_LA05DD[5]] = AU
                                                    IND_[oIND+C_LA05DD[5]+2*s1IND] = J
                                                else:
                                                    _p28 = 0
                                                    while True:
                                                        if _p28 == 0:
                                                            C_LA05DD[3] = C_LA05DD[3] - 1
                                                            K = IP_[oIP+J+2*s1IP]
                                                            KL = K + IW_[oIW+J+2*s1IW] - 1
                                                            IW_[oIW+J+2*s1IW] = KL - K
                                                            _r29 = range(K, KL + 1)
                                                            for KK in _r29:
                                                                if IND_[oIND+KK+s1IND] == IR:
                                                                    _p28 = 400
                                                                    _j = 400
                                                                    break
                                                            else: KK = _r29.start + len(_r29)*_r29.step
                                                            if _j:
                                                                _j = 0; continue
                                                            _p28 = 400
                                                        if _p28 == 400:
                                                            IND_[oIND+KK+s1IND] = IND_[oIND+KL+s1IND]
                                                            IND_[oIND+KL+s1IND] = 0
                                                        break
                                                W_[oW+J] = 0.0
                                        if not KQ > KPL:
                                            for KS in range(KQ, KPL + 1):
                                                J = IND_[oIND+KS+2*s1IND]
                                                AU = AM*W_[oW+J]
                                                if not abs(AU) <= C_LA05DD[0]:
                                                    _p30 = 0
                                                    while True:
                                                        if _p30 == 0:
                                                            C_LA05DD[5] = C_LA05DD[5] + 1
                                                            A_[oA+C_LA05DD[5]] = AU
                                                            IND_[oIND+C_LA05DD[5]+2*s1IND] = J
                                                            C_LA05DD[3] = C_LA05DD[3] + 1
                                                            NZ_[oNZ] = IW_[oIW+J+2*s1IW]
                                                            K = IP_[oIP+J+2*s1IP]
                                                            KL = K + NZ_[oNZ] - 1
                                                            if NZ_[oNZ] != 0:
                                                                if KL == C_LA05DD[6]:
                                                                    if C_LA05DD[6] + C_LA05DD[2] >= IA:
                                                                        _p30 = 460
                                                                        continue
                                                                    C_LA05DD[6] = C_LA05DD[6] + 1
                                                                else:
                                                                    if IND_[oIND+KL+s1IND+1] != 0:
                                                                        _p30 = 460
                                                                        continue
                                                                IND_[oIND+KL+s1IND+1] = IR
                                                                _p30 = 490
                                                                continue
                                                            _p30 = 460
                                                        if _p30 == 460:
                                                            if not C_LA05DD[6] + C_LA05DD[2] + NZ_[oNZ] + 1 < IA:
                                                                if C_LA05DD[4] >= MCP or C_LA05DD[3] + C_LA05DD[2] + NZ_[oNZ] + 1 >= IA:
                                                                    _p1 = 710
                                                                    _j = 710
                                                                    break
                                                                la05ed(_A, _IND, (IP_, oIP+2*s1IP+1), _N, (IW_, oIW+2*s1IW+1), _IA, ([False], 0))
                                                                K = IP_[oIP+J+2*s1IP]
                                                                KL = K + NZ_[oNZ] - 1
                                                            IP_[oIP+J+2*s1IP] = C_LA05DD[6] + 1
                                                            if not KL < K:
                                                                _r31 = range(K, KL + 1)
                                                                for KK in _r31:
                                                                    C_LA05DD[6] = C_LA05DD[6] + 1
                                                                    IND_[oIND+C_LA05DD[6]+s1IND] = IND_[oIND+KK+s1IND]
                                                                    IND_[oIND+KK+s1IND] = 0
                                                                else: KK = _r31.start + len(_r31)*_r31.step
                                                            C_LA05DD[6] = C_LA05DD[6] + 1
                                                            IND_[oIND+C_LA05DD[6]+s1IND] = IR
                                                            _p30 = 490
                                                        if _p30 == 490:
                                                            G_[oG] = max(G_[oG], abs(AU))
                                                            IW_[oIW+J+2*s1IW] = NZ_[oNZ] + 1
                                                        break
                                                    if _j: break
                                                W_[oW+J] = 0.0
                                            if _j: break
                                        IW_[oIW+IR+s1IW] = C_LA05DD[5] + 1 - IP_[oIP+IR+s1IP]
                                        if not C_LA05DD[2] + C_LA05DD[6] + 1 <= IA:
                                            if C_LA05DD[4] >= MCP:
                                                _p1 = 710
                                                _j = 710
                                                break
                                            la05ed(_A, _IND, (IP_, oIP+2*s1IP+1), _N, (IW_, oIW+2*s1IW+1), _IA, ([False], 0))
                                        K = IA - C_LA05DD[2]
                                        C_LA05DD[2] = C_LA05DD[2] + 1
                                        A_[oA+K] = AM
                                        IND_[oIND+K+s1IND] = IPP
                                        IND_[oIND+K+2*s1IND] = IR
                                        C_LA05DD[3] = C_LA05DD[3] - 1
                                    break
                                if _j: break
                            if _j: break
                        K1 = IP_[oIP+JP+2*s1IP]
                        K2 = IW_[oIW+JP+2*s1IW] + K1 - 1
                        IW_[oIW+JP+2*s1IW] = 0
                        _r32 = range(1, 3)
                        for L in _r32:
                            if not K2 < K1:
                                _r33 = range(K1, K2 + 1)
                                for K in _r33:
                                    IR = IND_[oIND+K+L*s1IND]
                                    if L == 1:
                                        IND_[oIND+K+L*s1IND] = 0
                                    NZ_[oNZ] = IW_[oIW+IR+L*s1IW]
                                    if NZ_[oNZ] <= 0:
                                        _p1 = 720
                                        _j = 720
                                        break
                                    IN = IW_[oIW+NZ_[oNZ]+(L + 2)*s1IW]
                                    IW_[oIW+IR+(L + 6)*s1IW] = IN
                                    IW_[oIW+IR+(L + 4)*s1IW] = 0
                                    IW_[oIW+NZ_[oNZ]+(L + 2)*s1IW] = IR
                                    if IN != 0:
                                        IW_[oIW+IN+(L + 4)*s1IW] = IR
                                else: K = _r33.start + len(_r33)*_r33.step
                                if _j: break
                            K1 = IP_[oIP+IPP+s1IP] + 1
                            K2 = IW_[oIW+IPP+s1IW] + K1 - 2
                        else: L = _r32.start + len(_r32)*_r32.step
                        if _j: break
                    break
                if _j: break
            else: IPV = _r12.start + len(_r12)*_r12.step
            if _j:
                _j = 0; continue
            _r34 = range(1, N + 1)
            for I in _r34:
                J = -IW_[oIW+I+5*s1IW]
                IW_[oIW+J+3*s1IW] = I
                J = -IW_[oIW+I+6*s1IW]
                IW_[oIW+J+4*s1IW] = I
                IW_[oIW+I+2*s1IW] = 0
            else: I = _r34.start + len(_r34)*_r34.step
            _r35 = range(1, N + 1)
            for I in _r35:
                KP = IP_[oIP+I+s1IP]
                KL = IW_[oIW+I+s1IW] + KP - 1
                _r36 = range(KP, KL + 1)
                for K in _r36:
                    J = IND_[oIND+K+2*s1IND]
                    IW_[oIW+J+2*s1IW] = IW_[oIW+J+2*s1IW] + 1
                else: K = _r36.start + len(_r36)*_r36.step
            else: I = _r35.start + len(_r35)*_r35.step
            K = 1
            _r37 = range(1, N + 1)
            for I in _r37:
                K = K + IW_[oIW+I+2*s1IW]
                IP_[oIP+I+2*s1IP] = K
            else: I = _r37.start + len(_r37)*_r37.step
            C_LA05DD[6] = K - 1
            _r38 = range(1, N + 1)
            for II in _r38:
                I = IW_[oIW+II+3*s1IW]
                KP = IP_[oIP+I+s1IP]
                KL = IW_[oIW+I+s1IW] + KP - 1
                _r39 = range(KP, KL + 1)
                for K in _r39:
                    J = IND_[oIND+K+2*s1IND]
                    KN = IP_[oIP+J+2*s1IP] - 1
                    IP_[oIP+J+2*s1IP] = KN
                    IND_[oIND+KN+s1IND] = I
                else: K = _r39.start + len(_r39)*_r39.step
            else: II = _r38.start + len(_r38)*_r38.step
            return
        if _p1 == 680:
            if C_LA05DD[1] > 0:
                XERN0 = _pad(_io.sformat('(I8)', [K]), 8)
                XERN1 = _pad(_io.sformat('(I8)', [I]), 8)
                XERN2 = _pad(_io.sformat('(I8)', [J]), 8)
                xermsg((['SLATEC'], 0), (['LA05AD'], 0), (['ELEMENT K = ' + XERN0 + ' IS OUT OF BOUNDS.$$HERE ROW = ' + XERN1 + ' AND COL = ' + XERN2], 0), ([-3], 0), ([1], 0))
            G_[oG] = -3.0
            return
        if _p1 == 710:
            if C_LA05DD[1] > 0:
                xermsg((['SLATEC'], 0), (['LA05AD'], 0), (['LENGTHS OF ARRAYS A(*) AND IND(*,2) ARE TOO SMALL.'], 0), ([-7], 0), ([1], 0))
            G_[oG] = -7.0
            return
        if _p1 == 720:
            IPV = IPV + 1
            IW_[oIW+IPV+s1IW] = IR
            _r40 = range(1, N + 1)
            for I in _r40:
                II = -IW_[oIW+I+(L + 4)*s1IW]
                if II > 0:
                    IW_[oIW+II+s1IW] = I
            else: I = _r40.start + len(_r40)*_r40.step
            if C_LA05DD[1] > 0:
                XERN1 = _pad('ROWS', 8)
                if L == 2:
                    XERN1 = _pad('COLUMNS', 8)
                xermsg((['SLATEC'], 0), (['LA05AD'], 0), (['DEPENDANT ' + XERN1], 0), ([-5], 0), ([1], 0))
                while True:
                    XERN1 = _pad(_io.sformat('(I8)', [IW_[oIW+I+s1IW]]), 8)
                    XERN2 = _pad(' ', 8)
                    if I + 1 <= IPV:
                        XERN2 = _pad(_io.sformat('(I8)', [IW_[oIW+I+s1IW+1]]), 8)
                    xermsg((['SLATEC'], 0), (['LA05AD'], 0), (['DEPENDENT VECTOR INDICES ARE ' + XERN1 + ' AND ' + XERN2], 0), ([-5], 0), ([1], 0))
                    I = I + 2
                    if I <= IPV:
                        continue
                    break
            G_[oG] = -5.0
            return
        break
