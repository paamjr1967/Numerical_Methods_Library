from .xermsg import xermsg

def avint(_X, _Y, _N, _XLO, _XUP, _ANS, _IERR):
    """Integrate a function tabulated at arbitrarily spaced abscissas using overlapping parabolas."""
    N = _N[0][_N[1]]
    XLO = _XLO[0][_XLO[1]]
    XUP = _XUP[0][_XUP[1]]
    ANS_, oANS = _ANS
    IERR_, oIERR = _IERR
    R3 = RP5 = SUM = SYL = SYL2 = SYL3 = SYU = SYU2 = SYU3 = X1 = X2 = X3 = 0.0
    X12 = X13 = X23 = TERM1 = TERM2 = TERM3 = A = B = C = CA = CB = CC = 0.0
    SLOPE = FL = FR = 0.0
    I = INLFT = INRT = ISTART = ISTOP = 0
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 1
            ANS_[oANS] = 0.0
            _t2 = XLO - XUP
            if _t2 < 0:
                _p1 = 3
                continue
            if _t2 == 0:
                _p1 = 100
                continue
            _p1 = 200
            continue
        if _p1 == 3:
            if N < 2:
                IERR_[oIERR] = 5
                xermsg((['SLATEC'], 0), (['AVINT'], 0), (['LESS THAN TWO FUNCTION VALUES WERE SUPPLIED.'], 0), ([4], 0), ([1], 0))
                return
            _r3 = range(2, N + 1)
            for I in _r3:
                if X_[oX+I] <= X_[oX+I-1]:
                    IERR_[oIERR] = 4
                    xermsg((['SLATEC'], 0), (['AVINT'], 0), (['THE ABSCISSAS WERE NOT STRICTLY INCREASING.  MUST HAVE ' + 'X(I-1) .LT. X(I) FOR ALL I.'], 0), ([4], 0), ([1], 0))
                    return
                if X_[oX+I] > XUP:
                    _p1 = 6
                    _j = 6
                    break
            else: I = _r3.start + len(_r3)*_r3.step
            if _j:
                _j = 0; continue
            _p1 = 6
        if _p1 == 6:
            if not N >= 3:
                SLOPE = (Y_[oY+2] - Y_[oY+1])/(X_[oX+2] - X_[oX+1])
                FL = Y_[oY+1] + SLOPE*(XLO - X_[oX+1])
                FR = Y_[oY+2] + SLOPE*(XUP - X_[oX+2])
                ANS_[oANS] = 0.5*(FL + FR)*(XUP - XLO)
                return
            if X_[oX+N-2] < XLO:
                IERR_[oIERR] = 3
                xermsg((['SLATEC'], 0), (['AVINT'], 0), (['THERE WERE LESS THAN THREE FUNCTION VALUES BETWEEN THE ' + 'LIMITS OF INTEGRATION.'], 0), ([4], 0), ([1], 0))
                return
            if X_[oX+3] > XUP:
                IERR_[oIERR] = 3
                xermsg((['SLATEC'], 0), (['AVINT'], 0), (['THERE WERE LESS THAN THREE FUNCTION VALUES BETWEEN THE ' + 'LIMITS OF INTEGRATION.'], 0), ([4], 0), ([1], 0))
                return
            I = 1
            while True:
                if not X_[oX+I] >= XLO:
                    I = I + 1
                    continue
                break
            INLFT = I
            I = N
            while True:
                if not X_[oX+I] <= XUP:
                    I = I - 1
                    continue
                break
            INRT = I
            if INRT - INLFT < 2:
                IERR_[oIERR] = 3
                xermsg((['SLATEC'], 0), (['AVINT'], 0), (['THERE WERE LESS THAN THREE FUNCTION VALUES BETWEEN THE ' + 'LIMITS OF INTEGRATION.'], 0), ([4], 0), ([1], 0))
                return
            ISTART = INLFT
            if INLFT == 1:
                ISTART = 2
            ISTOP = INRT
            if INRT == N:
                ISTOP = N - 1
            R3 = 3.0
            RP5 = 0.5
            SUM = 0.0
            SYL = XLO
            SYL2 = SYL*SYL
            SYL3 = SYL2*SYL
            _r4 = range(ISTART, ISTOP + 1)
            for I in _r4:
                _p5 = 0
                while True:
                    if _p5 == 0:
                        X1 = X_[oX+I-1]
                        X2 = X_[oX+I]
                        X3 = X_[oX+I+1]
                        X12 = X1 - X2
                        X13 = X1 - X3
                        X23 = X2 - X3
                        TERM1 = Y_[oY+I-1]/(X12*X13)
                        TERM2 = -(Y_[oY+I]/(X12*X23))
                        TERM3 = Y_[oY+I+1]/(X13*X23)
                        A = TERM1 + TERM2 + TERM3
                        B = -((X2 + X3)*TERM1) - (X1 + X3)*TERM2 - (X1 + X2)*TERM3
                        C = X2*X3*TERM1 + X1*X3*TERM2 + X1*X2*TERM3
                        _t6 = I - ISTART
                        if _t6 <= 0:
                            _p5 = 30
                            continue
                        _p5 = 35
                        continue
                    if _p5 == 30:
                        CA = A
                        CB = B
                        CC = C
                        _p5 = 40
                        continue
                    if _p5 == 35:
                        CA = 0.5*(A + CA)
                        CB = 0.5*(B + CB)
                        CC = 0.5*(C + CC)
                        _p5 = 40
                    if _p5 == 40:
                        SYU = X2
                        SYU2 = SYU*SYU
                        SYU3 = SYU2*SYU
                        SUM = SUM + CA*(SYU3 - SYL3)/R3 + CB*RP5*(SYU2 - SYL2) + CC*(SYU - SYL)
                        CA = A
                        CB = B
                        CC = C
                        SYL = SYU
                        SYL2 = SYU2
                        SYL3 = SYU3
                    break
            else: I = _r4.start + len(_r4)*_r4.step
            SYU = XUP
            ANS_[oANS] = SUM + CA*(SYU**3 - SYL3)/R3 + CB*RP5*(SYU*SYU - SYL2) + CC*(SYU - SYL)
            _p1 = 100
        if _p1 == 100:
            return
        if _p1 == 200:
            IERR_[oIERR] = 2
            xermsg((['SLATEC'], 0), (['AVINT'], 0), (['THE UPPER LIMIT OF INTEGRATION WAS NOT GREATER THAN THE ' + 'LOWER LIMIT.'], 0), ([4], 0), ([1], 0))
            return
        break
