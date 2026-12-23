from .._rt import _common, _io, _pad
from .la05ed import la05ed
from .xermsg import xermsg
from .xsetun import xsetun

C_LA05DD = _common('LA05DD', 7)

def la05cd(_A, _IND, _IA, _N, _IP, _IW, _W, _G, _U, _MM):
    """Subsidiary to DSPLP"""
    IA = _IA[0][_IA[1]]
    N = _N[0][_N[1]]
    G_, oG = _G
    U = _U[0][_U[1]]
    MM = _MM[0][_MM[1]]
    AM = AU = 0.0
    XERN1 = '        '
    JM = MCP = KP = IM = KL = K = I = KR = NZ = KRL = KM = II = 0
    M = LAST = KPL = INS = M1 = J = IJ = LAST1 = JNS = IS = L = KNP = 0
    IN = LAST2 = IR = IPP = JP = KJ = KQ = KS = KK = 0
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
            xsetun((C_LA05DD, 1))
            if G_[oG] < 0.0:
                if C_LA05DD[1] > 0:
                    xermsg((['SLATEC'], 0), (['LA05CD'], 0), (['EARLIER ENTRY GAVE ERROR RETURN.'], 0), ([-8], 0), ([2], 0))
                G_[oG] = -8.0
                return
            JM = MM
            MCP = C_LA05DD[4] + 20
            C_LA05DD[3] = C_LA05DD[3] - IW_[oIW+JM+2*s1IW]
            KP = IP_[oIP+JM+2*s1IP]
            IM = IND_[oIND+KP+s1IND]
            KL = KP + IW_[oIW+JM+2*s1IW] - 1
            IW_[oIW+JM+2*s1IW] = 0
            _r2 = range(KP, KL + 1)
            for K in _r2:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        I = IND_[oIND+K+s1IND]
                        IND_[oIND+K+s1IND] = 0
                        KR = IP_[oIP+I+s1IP]
                        NZ = IW_[oIW+I+s1IW] - 1
                        IW_[oIW+I+s1IW] = NZ
                        KRL = KR + NZ
                        _r4 = range(KR, KRL + 1)
                        for KM in _r4:
                            if IND_[oIND+KM+2*s1IND] == JM:
                                _p3 = 20
                                _j = 20
                                break
                        else: KM = _r4.start + len(_r4)*_r4.step
                        if _j:
                            _j = 0; continue
                        _p3 = 20
                    if _p3 == 20:
                        A_[oA+KM] = A_[oA+KRL]
                        IND_[oIND+KM+2*s1IND] = IND_[oIND+KRL+2*s1IND]
                        IND_[oIND+KRL+2*s1IND] = 0
                    break
            else: K = _r2.start + len(_r2)*_r2.step
            _r5 = range(1, N + 1)
            for II in _r5:
                I = IW_[oIW+II+3*s1IW]
                if I == IM:
                    M = II
                if not abs(W_[oW+I]) <= C_LA05DD[0]:
                    _p6 = 0
                    while True:
                        if _p6 == 0:
                            C_LA05DD[3] = C_LA05DD[3] + 1
                            LAST = II
                            if not C_LA05DD[6] + C_LA05DD[2] < IA:
                                if C_LA05DD[4] >= MCP or C_LA05DD[2] + C_LA05DD[3] >= IA:
                                    _p1 = 610
                                    _j = 610
                                    break
                                la05ed(_A, _IND, (IP_, oIP+2*s1IP+1), _N, (IW_, oIW+2*s1IW+1), _IA, ([False], 0))
                            C_LA05DD[6] = C_LA05DD[6] + 1
                            NZ = IW_[oIW+JM+2*s1IW]
                            if NZ == 0:
                                IP_[oIP+JM+2*s1IP] = C_LA05DD[6]
                            IW_[oIW+JM+2*s1IW] = NZ + 1
                            IND_[oIND+C_LA05DD[6]+s1IND] = I
                            NZ = IW_[oIW+I+s1IW]
                            KPL = IP_[oIP+I+s1IP] + NZ
                            if not KPL > C_LA05DD[5]:
                                if IND_[oIND+KPL+2*s1IND] == 0:
                                    _p6 = 90
                                    continue
                            if not C_LA05DD[2] + C_LA05DD[5] + NZ < IA:
                                if C_LA05DD[4] >= MCP or C_LA05DD[2] + C_LA05DD[3] + NZ >= IA:
                                    _p1 = 610
                                    _j = 610
                                    break
                                la05ed(_A, (IND_, oIND+2*s1IND+1), _IP, _N, _IW, _IA, ([True], 0))
                            KP = IP_[oIP+I+s1IP]
                            IP_[oIP+I+s1IP] = C_LA05DD[5] + 1
                            if NZ != 0:
                                KPL = KP + NZ - 1
                                _r7 = range(KP, KPL + 1)
                                for K in _r7:
                                    C_LA05DD[5] = C_LA05DD[5] + 1
                                    A_[oA+C_LA05DD[5]] = A_[oA+K]
                                    IND_[oIND+C_LA05DD[5]+2*s1IND] = IND_[oIND+K+2*s1IND]
                                    IND_[oIND+K+2*s1IND] = 0
                                else: K = _r7.start + len(_r7)*_r7.step
                            C_LA05DD[5] = C_LA05DD[5] + 1
                            KPL = C_LA05DD[5]
                            _p6 = 90
                        if _p6 == 90:
                            IW_[oIW+I+s1IW] = NZ + 1
                            A_[oA+KPL] = W_[oW+I]
                            IND_[oIND+KPL+2*s1IND] = JM
                        break
                    if _j: break
                W_[oW+I] = 0.0
            else: II = _r5.start + len(_r5)*_r5.step
            if _j:
                _j = 0; continue
            if not (IW_[oIW+IM+s1IW] == 0 or IW_[oIW+JM+2*s1IW] == 0 or M > LAST):
                _p8 = 0
                while True:
                    if _p8 == 0:
                        INS = M
                        M1 = M
                        W_[oW+JM] = 1.0
                        _r9 = range(M, LAST + 1)
                        for II in _r9:
                            I = IW_[oIW+II+3*s1IW]
                            J = IW_[oIW+II+4*s1IW]
                            if W_[oW+J] != 0.0:
                                KP = IP_[oIP+I+s1IP]
                                KL = KP + IW_[oIW+I+s1IW] - 1
                                _r10 = range(KP, KL + 1)
                                for K in _r10:
                                    J = IND_[oIND+K+2*s1IND]
                                    W_[oW+J] = 1.0
                                else: K = _r10.start + len(_r10)*_r10.step
                                IW_[oIW+INS+4*s1IW] = I
                                INS = INS + 1
                            else:
                                IW_[oIW+M1+3*s1IW] = I
                                M1 = M1 + 1
                        else: II = _r9.start + len(_r9)*_r9.step
                        IJ = M + 1
                        _r11 = range(M1, LAST)
                        for II in _r11:
                            IW_[oIW+II+3*s1IW] = IW_[oIW+IJ+4*s1IW]
                            IJ = IJ + 1
                        else: II = _r11.start + len(_r11)*_r11.step
                        IW_[oIW+LAST+3*s1IW] = IM
                        LAST1 = LAST
                        JNS = LAST
                        W_[oW+IM] = 2.0
                        J = JM
                        _r12 = range(M1, LAST + 1)
                        for IJ in _r12:
                            II = LAST + M1 - IJ
                            I = IW_[oIW+II+3*s1IW]
                            if W_[oW+I] == 2.0:
                                K = IP_[oIP+I+s1IP]
                                if II != LAST:
                                    J = IND_[oIND+K+2*s1IND]
                                KP = IP_[oIP+J+2*s1IP]
                                KL = KP + IW_[oIW+J+2*s1IW] - 1
                                IW_[oIW+JNS+4*s1IW] = I
                                JNS = JNS - 1
                                _r13 = range(KP, KL + 1)
                                for K in _r13:
                                    I = IND_[oIND+K+s1IND]
                                    W_[oW+I] = 2.0
                                else: K = _r13.start + len(_r13)*_r13.step
                            else:
                                IW_[oIW+LAST1+3*s1IW] = I
                                LAST1 = LAST1 - 1
                        else: IJ = _r12.start + len(_r12)*_r12.step
                        _r14 = range(M1, LAST1 + 1)
                        for II in _r14:
                            JNS = JNS + 1
                            I = IW_[oIW+JNS+4*s1IW]
                            W_[oW+I] = 3.0
                            IW_[oIW+II+3*s1IW] = I
                        else: II = _r14.start + len(_r14)*_r14.step
                        _r15 = range(M1, LAST1 + 1)
                        for II in _r15:
                            _p16 = 0
                            while True:
                                if _p16 == 0:
                                    KP = IP_[oIP+JM+2*s1IP]
                                    KL = KP + IW_[oIW+JM+2*s1IW] - 1
                                    IS = 0
                                    _r17 = range(KP, KL + 1)
                                    for K in _r17:
                                        L = IND_[oIND+K+s1IND]
                                        if W_[oW+L] == 3.0:
                                            if IS != 0:
                                                _p8 = 240
                                                _j = 240
                                                break
                                            I = L
                                            KNP = K
                                            IS = 1
                                    else: K = _r17.start + len(_r17)*_r17.step
                                    if _j: break
                                    if IS == 0:
                                        _p1 = 590
                                        _j = 590
                                        break
                                    IND_[oIND+KNP+s1IND] = IND_[oIND+KP+s1IND]
                                    IND_[oIND+KP+s1IND] = I
                                    KP = IP_[oIP+I+s1IP]
                                    _r18 = range(KP, IA + 1)
                                    for K in _r18:
                                        if IND_[oIND+K+2*s1IND] == JM:
                                            _p16 = 220
                                            _j = 220
                                            break
                                    else: K = _r18.start + len(_r18)*_r18.step
                                    if _j:
                                        _j = 0; continue
                                    _p16 = 220
                                if _p16 == 220:
                                    AM = A_[oA+KP]
                                    A_[oA+KP] = A_[oA+K]
                                    A_[oA+K] = AM
                                    IND_[oIND+K+2*s1IND] = IND_[oIND+KP+2*s1IND]
                                    IND_[oIND+KP+2*s1IND] = JM
                                    JM = IND_[oIND+K+2*s1IND]
                                    IW_[oIW+II+4*s1IW] = I
                                    W_[oW+I] = 2.0
                                break
                            if _j: break
                        else: II = _r15.start + len(_r15)*_r15.step
                        if _j in (240,):
                            _j = 0; continue
                        if _j: break
                        II = LAST1
                        _p8 = 260
                        continue
                    if _p8 == 240:
                        IN = M1
                        _r19 = range(II, LAST1 + 1)
                        for IJ in _r19:
                            IW_[oIW+IJ+4*s1IW] = IW_[oIW+IN+3*s1IW]
                            IN = IN + 1
                        else: IJ = _r19.start + len(_r19)*_r19.step
                        _p8 = 260
                    if _p8 == 260:
                        LAST2 = LAST1 - 1
                        if M1 != LAST1:
                            _r20 = range(M1, LAST2 + 1)
                            for I in _r20:
                                IW_[oIW+I+3*s1IW] = IW_[oIW+I+4*s1IW]
                            else: I = _r20.start + len(_r20)*_r20.step
                            M1 = II
                            if M1 == LAST1:
                                _p8 = 570
                                continue
                            _r21 = range(1, N + 1)
                            for I in _r21:
                                W_[oW+I] = 0.0
                            else: I = _r21.start + len(_r21)*_r21.step
                            IR = IW_[oIW+LAST1+3*s1IW]
                            _r22 = range(M1, LAST1 + 1)
                            for II in _r22:
                                _p23 = 0
                                while True:
                                    if _p23 == 0:
                                        IPP = IW_[oIW+II+3*s1IW]
                                        KP = IP_[oIP+IPP+s1IP]
                                        KR = IP_[oIP+IR+s1IP]
                                        JP = IND_[oIND+KP+2*s1IND]
                                        if II == LAST1:
                                            JP = JM
                                        KRL = KR + IW_[oIW+IR+s1IW] - 1
                                        _r24 = range(KR, KRL + 1)
                                        for KNP in _r24:
                                            if JP == IND_[oIND+KNP+2*s1IND]:
                                                _p23 = 300
                                                _j = 300
                                                break
                                        else: KNP = _r24.start + len(_r24)*_r24.step
                                        if _j:
                                            _j = 0; continue
                                        _t25 = II - LAST1
                                        if _t25 < 0:
                                            _j = 560
                                            break
                                        if _t25 == 0:
                                            _p1 = 590
                                            _j = 590
                                            break
                                        _j = 560
                                        break
                                    if _p23 == 300:
                                        AM = A_[oA+KNP]
                                        A_[oA+KNP] = A_[oA+KR]
                                        A_[oA+KR] = AM
                                        IND_[oIND+KNP+2*s1IND] = IND_[oIND+KR+2*s1IND]
                                        IND_[oIND+KR+2*s1IND] = JP
                                        if II != LAST1:
                                            if abs(A_[oA+KP]) < U*abs(AM):
                                                _p23 = 310
                                                continue
                                            if abs(AM) < U*abs(A_[oA+KP]):
                                                _p23 = 340
                                                continue
                                            if IW_[oIW+IPP+s1IW] <= IW_[oIW+IR+s1IW]:
                                                _p23 = 340
                                                continue
                                        _p23 = 310
                                    if _p23 == 310:
                                        IW_[oIW+LAST1+3*s1IW] = IPP
                                        IW_[oIW+II+3*s1IW] = IR
                                        IR = IPP
                                        IPP = IW_[oIW+II+3*s1IW]
                                        K = KR
                                        KR = KP
                                        KP = K
                                        KJ = IP_[oIP+JP+2*s1IP]
                                        _r26 = range(KJ, IA + 1)
                                        for K in _r26:
                                            if IND_[oIND+K+s1IND] == IPP:
                                                _p23 = 330
                                                _j = 330
                                                break
                                        else: K = _r26.start + len(_r26)*_r26.step
                                        if _j:
                                            _j = 0; continue
                                        _p23 = 330
                                    if _p23 == 330:
                                        IND_[oIND+K+s1IND] = IND_[oIND+KJ+s1IND]
                                        IND_[oIND+KJ+s1IND] = IPP
                                        _p23 = 340
                                    if _p23 == 340:
                                        if A_[oA+KP] == 0.0:
                                            _p1 = 590
                                            _j = 590
                                            break
                                        if II != LAST1:
                                            _p27 = 0
                                            while True:
                                                if _p27 == 0:
                                                    AM = -(A_[oA+KR]/A_[oA+KP])
                                                    if not C_LA05DD[5] + IW_[oIW+IR+s1IW] + IW_[oIW+IPP+s1IW] + C_LA05DD[2] <= IA:
                                                        if C_LA05DD[4] >= MCP or C_LA05DD[3] + IW_[oIW+IR+s1IW] + IW_[oIW+IPP+s1IW] + C_LA05DD[2] > IA:
                                                            _p1 = 610
                                                            _j = 610
                                                            break
                                                        la05ed(_A, (IND_, oIND+2*s1IND+1), _IP, _N, _IW, _IA, ([True], 0))
                                                        KP = IP_[oIP+IPP+s1IP]
                                                        KR = IP_[oIP+IR+s1IP]
                                                    KRL = KR + IW_[oIW+IR+s1IW] - 1
                                                    KQ = KP + 1
                                                    KPL = KP + IW_[oIW+IPP+s1IW] - 1
                                                    if not KQ > KPL:
                                                        _r28 = range(KQ, KPL + 1)
                                                        for K in _r28:
                                                            J = IND_[oIND+K+2*s1IND]
                                                            W_[oW+J] = A_[oA+K]
                                                        else: K = _r28.start + len(_r28)*_r28.step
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
                                                                _p29 = 0
                                                                while True:
                                                                    if _p29 == 0:
                                                                        C_LA05DD[3] = C_LA05DD[3] - 1
                                                                        K = IP_[oIP+J+2*s1IP]
                                                                        KL = K + IW_[oIW+J+2*s1IW] - 1
                                                                        IW_[oIW+J+2*s1IW] = KL - K
                                                                        _r30 = range(K, KL + 1)
                                                                        for KK in _r30:
                                                                            if IND_[oIND+KK+s1IND] == IR:
                                                                                _p29 = 400
                                                                                _j = 400
                                                                                break
                                                                        else: KK = _r30.start + len(_r30)*_r30.step
                                                                        if _j:
                                                                            _j = 0; continue
                                                                        _p29 = 400
                                                                    if _p29 == 400:
                                                                        IND_[oIND+KK+s1IND] = IND_[oIND+KL+s1IND]
                                                                        IND_[oIND+KL+s1IND] = 0
                                                                    break
                                                            W_[oW+J] = 0.0
                                                    if not KQ > KPL:
                                                        for KS in range(KQ, KPL + 1):
                                                            J = IND_[oIND+KS+2*s1IND]
                                                            AU = AM*W_[oW+J]
                                                            if not abs(AU) <= C_LA05DD[0]:
                                                                _p31 = 0
                                                                while True:
                                                                    if _p31 == 0:
                                                                        C_LA05DD[5] = C_LA05DD[5] + 1
                                                                        A_[oA+C_LA05DD[5]] = AU
                                                                        IND_[oIND+C_LA05DD[5]+2*s1IND] = J
                                                                        C_LA05DD[3] = C_LA05DD[3] + 1
                                                                        NZ = IW_[oIW+J+2*s1IW]
                                                                        K = IP_[oIP+J+2*s1IP]
                                                                        KL = K + NZ - 1
                                                                        if KL == C_LA05DD[6]:
                                                                            if C_LA05DD[6] + C_LA05DD[2] >= IA:
                                                                                _p31 = 460
                                                                                continue
                                                                            C_LA05DD[6] = C_LA05DD[6] + 1
                                                                        else:
                                                                            if IND_[oIND+KL+s1IND+1] != 0:
                                                                                _p31 = 460
                                                                                continue
                                                                        IND_[oIND+KL+s1IND+1] = IR
                                                                        _p31 = 490
                                                                        continue
                                                                    if _p31 == 460:
                                                                        if not C_LA05DD[6] + C_LA05DD[2] + NZ + 1 < IA:
                                                                            if C_LA05DD[4] >= MCP or C_LA05DD[3] + C_LA05DD[2] + NZ + 1 >= IA:
                                                                                _p1 = 610
                                                                                _j = 610
                                                                                break
                                                                            la05ed(_A, _IND, (IP_, oIP+2*s1IP+1), _N, (IW_, oIW+2*s1IW+1), _IA, ([False], 0))
                                                                            K = IP_[oIP+J+2*s1IP]
                                                                            KL = K + NZ - 1
                                                                        IP_[oIP+J+2*s1IP] = C_LA05DD[6] + 1
                                                                        _r32 = range(K, KL + 1)
                                                                        for KK in _r32:
                                                                            C_LA05DD[6] = C_LA05DD[6] + 1
                                                                            IND_[oIND+C_LA05DD[6]+s1IND] = IND_[oIND+KK+s1IND]
                                                                            IND_[oIND+KK+s1IND] = 0
                                                                        else: KK = _r32.start + len(_r32)*_r32.step
                                                                        C_LA05DD[6] = C_LA05DD[6] + 1
                                                                        IND_[oIND+C_LA05DD[6]+s1IND] = IR
                                                                        _p31 = 490
                                                                    if _p31 == 490:
                                                                        G_[oG] = max(G_[oG], abs(AU))
                                                                        IW_[oIW+J+2*s1IW] = NZ + 1
                                                                    break
                                                                if _j: break
                                                            W_[oW+J] = 0.0
                                                        if _j: break
                                                    IW_[oIW+IR+s1IW] = C_LA05DD[5] + 1 - IP_[oIP+IR+s1IP]
                                                    if not C_LA05DD[2] + C_LA05DD[6] + 1 <= IA:
                                                        if C_LA05DD[4] >= MCP:
                                                            _p1 = 610
                                                            _j = 610
                                                            break
                                                        la05ed(_A, _IND, (IP_, oIP+2*s1IP+1), _N, (IW_, oIW+2*s1IW+1), _IA, ([False], 0))
                                                    K = IA - C_LA05DD[2]
                                                    C_LA05DD[2] = C_LA05DD[2] + 1
                                                    A_[oA+K] = AM
                                                    IND_[oIND+K+s1IND] = IPP
                                                    IND_[oIND+K+2*s1IND] = IR
                                                    KP = IP_[oIP+JP+2*s1IP]
                                                    NZ = IW_[oIW+JP+2*s1IW] - 1
                                                    KL = KP + NZ
                                                    _r33 = range(KP, KL + 1)
                                                    for K in _r33:
                                                        if IND_[oIND+K+s1IND] == IR:
                                                            _p27 = 550
                                                            _j = 550
                                                            break
                                                    else: K = _r33.start + len(_r33)*_r33.step
                                                    if _j:
                                                        _j = 0; continue
                                                    _p27 = 550
                                                if _p27 == 550:
                                                    IND_[oIND+K+s1IND] = IND_[oIND+KL+s1IND]
                                                    IW_[oIW+JP+2*s1IW] = NZ
                                                    IND_[oIND+KL+s1IND] = 0
                                                    C_LA05DD[3] = C_LA05DD[3] - 1
                                                break
                                            if _j: break
                                    break
                                if _j in (560,):
                                    _j = 0; continue
                                if _j: break
                            else: II = _r22.start + len(_r22)*_r22.step
                            if _j: break
                        _p8 = 570
                    if _p8 == 570:
                        _r34 = range(M, LAST + 1)
                        for II in _r34:
                            I = IW_[oIW+II+3*s1IW]
                            K = IP_[oIP+I+s1IP]
                            J = IND_[oIND+K+2*s1IND]
                            IW_[oIW+II+4*s1IW] = J
                        else: II = _r34.start + len(_r34)*_r34.step
                        return
                    break
                if _j:
                    _j = 0; continue
            _p1 = 590
        if _p1 == 590:
            if C_LA05DD[1] > 0:
                XERN1 = _pad(_io.sformat('(I8)', [MM]), 8)
                xermsg((['SLATEC'], 0), (['LA05CD'], 0), (['SINGULAR MATRIX AFTER ' + 'REPLACEMENT OF COLUMN.  INDEX = ' + XERN1], 0), ([-6], 0), ([1], 0))
            G_[oG] = -6.0
            return
        if _p1 == 610:
            if C_LA05DD[1] > 0:
                xermsg((['SLATEC'], 0), (['LA05CD'], 0), (['LENGTHS OF ARRAYS A(*) AND IND(*,2) ARE TOO SMALL.'], 0), ([-7], 0), ([1], 0))
            G_[oG] = -7.0
            return
        break
