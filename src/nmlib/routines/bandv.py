from .._rt import _drange, _idiv, _sign, sqrt

def bandv(_NM, _N, _MBW, _A, _E21, _M, _W, _Z, _IERR, _NV, _RV, _RV6):
    """Form the eigenvectors of a real symmetric band matrix associated with a set of ordered approximate eigenvalues by inverse iteration."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MBW = _MBW[0][_MBW[1]]
    E21 = _E21[0][_E21[1]]
    M = _M[0][_M[1]]
    IERR_, oIERR = _IERR
    NV = _NV[0][_NV[1]]
    I = J = K = R = II = IJ = JJ = KJ = MB = M1 = IJ1 = ITS = 0
    KJ1 = M21 = MAXJ = MAXK = GROUP = 0
    U = V = UK = XU = X0 = X1 = EPS2 = EPS3 = EPS4 = NORM = ORDER = S = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    W_, oW_ = _W
    oW = oW_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    RV_, oRV_ = _RV
    oRV = oRV_ - 1
    RV6_, oRV6_ = _RV6
    oRV6 = oRV6_ - 1
    _j = 0
    IERR_[oIERR] = 0
    if M == 0:
        return
    MB = MBW
    if E21 < 0.0:
        MB = _idiv(MBW + 1, 2)
    M1 = MB - 1
    M21 = M1 + MB
    ORDER = 1.0 - abs(E21)
    for R in range(1, M + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                ITS = 1
                X1 = W_[oW+R]
                if R != 1:
                    _p1 = 100
                    continue
                NORM = 0.0
                _r2 = range(1, MB + 1)
                for J in _r2:
                    JJ = MB + 1 - J
                    KJ = JJ + M1
                    IJ = 1
                    S = 0.0
                    _r3 = range(JJ, N + 1)
                    for I in _r3:
                        S = S + abs(A_[oA+I+J*s1A])
                        if not E21 >= 0.0:
                            S = S + abs(A_[oA+IJ+KJ*s1A])
                            IJ = IJ + 1
                    else: I = _r3.start + len(_r3)*_r3.step
                    NORM = max(NORM, S)
                else: J = _r2.start + len(_r2)*_r2.step
                if E21 < 0.0:
                    NORM = 0.5*NORM
                if NORM == 0.0:
                    NORM = 1.0
                EPS2 = 0.001*NORM*abs(ORDER)
                EPS3 = NORM
                while True:
                    EPS3 = 0.5*EPS3
                    if NORM + EPS3 > NORM:
                        continue
                    break
                UK = sqrt(float(N))
                EPS3 = UK*EPS3
                EPS4 = UK*EPS3
                _p1 = 80
            if _p1 == 80:
                GROUP = 0
                _p1 = 120
                continue
            if _p1 == 100:
                if abs(X1 - X0) >= EPS2:
                    _p1 = 80
                    continue
                GROUP = GROUP + 1
                if ORDER*(X1 - X0) <= 0.0:
                    X1 = X0 + ORDER*EPS3
                _p1 = 120
            if _p1 == 120:
                _r4 = range(1, N + 1)
                for I in _r4:
                    IJ = I + min(0, I - M1)*N
                    KJ = IJ + MB*N
                    IJ1 = KJ + M1*N
                    if M1 != 0:
                        _r5 = range(1, M1 + 1)
                        for J in _r5:
                            _p6 = 0
                            while True:
                                if _p6 == 0:
                                    if not IJ > M1:
                                        if IJ > 0:
                                            _p6 = 130
                                            continue
                                        RV_[oRV+IJ1] = 0.0
                                        IJ1 = IJ1 + N
                                    else:
                                        RV_[oRV+IJ] = A_[oA+I+J*s1A]
                                    _p6 = 130
                                if _p6 == 130:
                                    IJ = IJ + N
                                    II = I + J
                                    if not II > N:
                                        JJ = MB - J
                                        if not E21 >= 0.0:
                                            II = I
                                            JJ = MB + J
                                        RV_[oRV+KJ] = A_[oA+II+JJ*s1A]
                                        KJ = KJ + N
                                break
                        else: J = _r5.start + len(_r5)*_r5.step
                    RV_[oRV+IJ] = A_[oA+I+MB*s1A] - X1
                    RV6_[oRV6+I] = EPS4
                    if ORDER == 0.0:
                        RV6_[oRV6+I] = Z_[oZ+I+R*s1Z]
                else: I = _r4.start + len(_r4)*_r4.step
                if M1 != 0:
                    _r7 = range(1, N + 1)
                    for I in _r7:
                        II = I + 1
                        MAXK = min(I + M1 - 1, N)
                        MAXJ = min(N - I, M21 - 2)*N
                        _r8 = range(I, MAXK + 1)
                        for K in _r8:
                            KJ1 = K
                            J = KJ1 + N
                            JJ = J + MAXJ
                            _r9 = _drange(J, JJ, N)
                            for KJ in _r9:
                                RV_[oRV+KJ1] = RV_[oRV+KJ]
                                KJ1 = KJ
                            else: KJ = _r9.start + len(_r9)*_r9.step
                            RV_[oRV+KJ1] = 0.0
                        else: K = _r8.start + len(_r8)*_r8.step
                        if I != N:
                            _p10 = 0
                            while True:
                                if _p10 == 0:
                                    U = 0.0
                                    MAXK = min(I + M1, N)
                                    MAXJ = min(N - II, M21 - 2)*N
                                    _r11 = range(I, MAXK + 1)
                                    for J in _r11:
                                        if not abs(RV_[oRV+J]) < abs(U):
                                            U = RV_[oRV+J]
                                            K = J
                                    else: J = _r11.start + len(_r11)*_r11.step
                                    J = I + N
                                    JJ = J + MAXJ
                                    if K != I:
                                        KJ = K
                                        _r12 = _drange(I, JJ, N)
                                        for IJ in _r12:
                                            V = RV_[oRV+IJ]
                                            RV_[oRV+IJ] = RV_[oRV+KJ]
                                            RV_[oRV+KJ] = V
                                            KJ = KJ + N
                                        else: IJ = _r12.start + len(_r12)*_r12.step
                                        if ORDER != 0.0:
                                            _p10 = 520
                                            continue
                                        V = RV6_[oRV6+I]
                                        RV6_[oRV6+I] = RV6_[oRV6+K]
                                        RV6_[oRV6+K] = V
                                    _p10 = 520
                                if _p10 == 520:
                                    if U == 0.0:
                                        _j = 580
                                        break
                                    _r13 = range(II, MAXK + 1)
                                    for K in _r13:
                                        V = RV_[oRV+K]/U
                                        KJ = K
                                        _r14 = _drange(J, JJ, N)
                                        for IJ in _r14:
                                            KJ = KJ + N
                                            RV_[oRV+KJ] = RV_[oRV+KJ] - V*RV_[oRV+IJ]
                                        else: IJ = _r14.start + len(_r14)*_r14.step
                                        if ORDER == 0.0:
                                            RV6_[oRV6+K] = RV6_[oRV6+K] - V*RV6_[oRV6+I]
                                    else: K = _r13.start + len(_r13)*_r13.step
                                break
                            if _j:
                                _j = 0; continue
                    else: I = _r7.start + len(_r7)*_r7.step
                while True:
                    _r15 = range(1, N + 1)
                    for II in _r15:
                        I = N + 1 - II
                        MAXJ = min(II, M21)
                        if MAXJ != 1:
                            IJ1 = I
                            J = IJ1 + N
                            JJ = J + (MAXJ - 2)*N
                            _r16 = _drange(J, JJ, N)
                            for IJ in _r16:
                                IJ1 = IJ1 + 1
                                RV6_[oRV6+I] = RV6_[oRV6+I] - RV_[oRV+IJ]*RV6_[oRV6+IJ1]
                            else: IJ = _r16.start + len(_r16)*_r16.step
                        V = RV_[oRV+I]
                        if not abs(V) >= EPS3:
                            if ORDER == 0.0:
                                IERR_[oIERR] = -R
                            V = _sign(EPS3, V)
                        RV6_[oRV6+I] = RV6_[oRV6+I]/V
                    else: II = _r15.start + len(_r15)*_r15.step
                    XU = 1.0
                    if ORDER != 0.0:
                        if GROUP != 0:
                            _r17 = range(1, GROUP + 1)
                            for JJ in _r17:
                                J = R - GROUP - 1 + JJ
                                XU = 0.0
                                _r18 = range(1, N + 1)
                                for I in _r18:
                                    XU = XU + RV6_[oRV6+I]*Z_[oZ+I+J*s1Z]
                                else: I = _r18.start + len(_r18)*_r18.step
                                _r19 = range(1, N + 1)
                                for I in _r19:
                                    RV6_[oRV6+I] = RV6_[oRV6+I] - XU*Z_[oZ+I+J*s1Z]
                                else: I = _r19.start + len(_r19)*_r19.step
                            else: JJ = _r17.start + len(_r17)*_r17.step
                        NORM = 0.0
                        _r20 = range(1, N + 1)
                        for I in _r20:
                            NORM = NORM + abs(RV6_[oRV6+I])
                        else: I = _r20.start + len(_r20)*_r20.step
                        if not NORM >= 0.1:
                            if not ITS >= N:
                                ITS = ITS + 1
                                XU = EPS4/(UK + 1.0)
                                RV6_[oRV6+1] = EPS4
                                _r21 = range(2, N + 1)
                                for I in _r21:
                                    RV6_[oRV6+I] = XU
                                else: I = _r21.start + len(_r21)*_r21.step
                                RV6_[oRV6+ITS] = RV6_[oRV6+ITS] - EPS4*UK
                                continue
                            IERR_[oIERR] = -R
                            XU = 0.0
                            _p1 = 870
                            _j = 870
                            break
                        U = 0.0
                        _r22 = range(1, N + 1)
                        for I in _r22:
                            U = U + RV6_[oRV6+I]**2
                        else: I = _r22.start + len(_r22)*_r22.step
                        XU = 1.0/sqrt(U)
                    break
                if _j:
                    _j = 0; continue
                _p1 = 870
            if _p1 == 870:
                _r23 = range(1, N + 1)
                for I in _r23:
                    Z_[oZ+I+R*s1Z] = RV6_[oRV6+I]*XU
                else: I = _r23.start + len(_r23)*_r23.step
                X0 = X1
            break
    return
