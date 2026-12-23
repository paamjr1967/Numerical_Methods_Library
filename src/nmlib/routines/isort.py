from .xermsg import xermsg

def isort(_IX, _IY, _N, _KFLAG):
    """Sort an array and optionally make the same interchanges in an auxiliary array.  The array may be sorted in increasing or decreasing order.  A slightly modified QUICKSORT algorithm is used."""
    N = _N[0][_N[1]]
    KFLAG = _KFLAG[0][_KFLAG[1]]
    R = 0.0
    I = IJ = J = K = KK = L = M = NN = T = TT = TTY = TY = 0
    IX_, oIX_ = _IX
    oIX = oIX_ - 1
    IY_, oIY_ = _IY
    oIY = oIY_ - 1
    IL = [0]*21
    IU = [0]*21
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NN = N
            if NN < 1:
                xermsg((['SLATEC'], 0), (['ISORT'], 0), (['The number of values to be sorted is not positive.'], 0), ([1], 0), ([1], 0))
                return
            KK = abs(KFLAG)
            if KK != 1 and KK != 2:
                xermsg((['SLATEC'], 0), (['ISORT'], 0), (['The sort control parameter, K, is not 2, 1, -1, or -2.'], 0), ([2], 0), ([1], 0))
                return
            if KFLAG <= -1:
                _r2 = range(1, NN + 1)
                for I in _r2:
                    IX_[oIX+I] = -IX_[oIX+I]
                else: I = _r2.start + len(_r2)*_r2.step
            if KK != 2:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        M = 1
                        I = 1
                        J = NN
                        R = 0.375
                        _p3 = 20
                    if _p3 == 20:
                        if I == J:
                            _p3 = 60
                            continue
                        if R <= 0.5898437:
                            R = R + 0.0390625
                        else:
                            R = R - 0.21875
                        _p3 = 30
                    if _p3 == 30:
                        K = I
                        IJ = I + int((J - I)*R)
                        T = IX_[oIX+IJ]
                        if IX_[oIX+I] > T:
                            IX_[oIX+IJ] = IX_[oIX+I]
                            IX_[oIX+I] = T
                            T = IX_[oIX+IJ]
                        L = J
                        if IX_[oIX+J] < T:
                            IX_[oIX+IJ] = IX_[oIX+J]
                            IX_[oIX+J] = T
                            T = IX_[oIX+IJ]
                            if IX_[oIX+I] > T:
                                IX_[oIX+IJ] = IX_[oIX+I]
                                IX_[oIX+I] = T
                                T = IX_[oIX+IJ]
                        while True:
                            L = L - 1
                            if IX_[oIX+L] > T:
                                continue
                            while True:
                                K = K + 1
                                if IX_[oIX+K] < T:
                                    continue
                                break
                            if K <= L:
                                TT = IX_[oIX+L]
                                IX_[oIX+L] = IX_[oIX+K]
                                IX_[oIX+K] = TT
                                continue
                            break
                        if L - I > J - K:
                            IL[M-1] = I
                            IU[M-1] = L
                            I = K
                            M = M + 1
                        else:
                            IL[M-1] = K
                            IU[M-1] = J
                            J = L
                            M = M + 1
                        _p3 = 70
                        continue
                    if _p3 == 60:
                        M = M - 1
                        if M == 0:
                            _p1 = 190
                            _j = 190
                            break
                        I = IL[M-1]
                        J = IU[M-1]
                        _p3 = 70
                    if _p3 == 70:
                        if J - I >= 1:
                            _p3 = 30
                            continue
                        if I == 1:
                            _p3 = 20
                            continue
                        I = I - 1
                        while True:
                            I = I + 1
                            if I == J:
                                _p3 = 60
                                _j = 60
                                break
                            T = IX_[oIX+I+1]
                            if IX_[oIX+I] <= T:
                                continue
                            K = I
                            while True:
                                IX_[oIX+K+1] = IX_[oIX+K]
                                K = K - 1
                                if T < IX_[oIX+K]:
                                    continue
                                break
                            IX_[oIX+K+1] = T
                            continue
                        if _j:
                            _j = 0; continue
                    break
                if _j:
                    _j = 0; continue
            M = 1
            I = 1
            J = NN
            R = 0.375
            _p1 = 110
        if _p1 == 110:
            if I == J:
                _p1 = 150
                continue
            if R <= 0.5898437:
                R = R + 0.0390625
            else:
                R = R - 0.21875
            _p1 = 120
        if _p1 == 120:
            K = I
            IJ = I + int((J - I)*R)
            T = IX_[oIX+IJ]
            TY = IY_[oIY+IJ]
            if IX_[oIX+I] > T:
                IX_[oIX+IJ] = IX_[oIX+I]
                IX_[oIX+I] = T
                T = IX_[oIX+IJ]
                IY_[oIY+IJ] = IY_[oIY+I]
                IY_[oIY+I] = TY
                TY = IY_[oIY+IJ]
            L = J
            if IX_[oIX+J] < T:
                IX_[oIX+IJ] = IX_[oIX+J]
                IX_[oIX+J] = T
                T = IX_[oIX+IJ]
                IY_[oIY+IJ] = IY_[oIY+J]
                IY_[oIY+J] = TY
                TY = IY_[oIY+IJ]
                if IX_[oIX+I] > T:
                    IX_[oIX+IJ] = IX_[oIX+I]
                    IX_[oIX+I] = T
                    T = IX_[oIX+IJ]
                    IY_[oIY+IJ] = IY_[oIY+I]
                    IY_[oIY+I] = TY
                    TY = IY_[oIY+IJ]
            while True:
                L = L - 1
                if IX_[oIX+L] > T:
                    continue
                while True:
                    K = K + 1
                    if IX_[oIX+K] < T:
                        continue
                    break
                if K <= L:
                    TT = IX_[oIX+L]
                    IX_[oIX+L] = IX_[oIX+K]
                    IX_[oIX+K] = TT
                    TTY = IY_[oIY+L]
                    IY_[oIY+L] = IY_[oIY+K]
                    IY_[oIY+K] = TTY
                    continue
                break
            if L - I > J - K:
                IL[M-1] = I
                IU[M-1] = L
                I = K
                M = M + 1
            else:
                IL[M-1] = K
                IU[M-1] = J
                J = L
                M = M + 1
            _p1 = 160
            continue
        if _p1 == 150:
            M = M - 1
            if M == 0:
                _p1 = 190
                continue
            I = IL[M-1]
            J = IU[M-1]
            _p1 = 160
        if _p1 == 160:
            if J - I >= 1:
                _p1 = 120
                continue
            if I == 1:
                _p1 = 110
                continue
            I = I - 1
            while True:
                I = I + 1
                if I == J:
                    _p1 = 150
                    _j = 150
                    break
                T = IX_[oIX+I+1]
                TY = IY_[oIY+I+1]
                if IX_[oIX+I] <= T:
                    continue
                K = I
                while True:
                    IX_[oIX+K+1] = IX_[oIX+K]
                    IY_[oIY+K+1] = IY_[oIY+K]
                    K = K - 1
                    if T < IX_[oIX+K]:
                        continue
                    break
                IX_[oIX+K+1] = T
                IY_[oIY+K+1] = TY
                continue
            if _j:
                _j = 0; continue
            _p1 = 190
        if _p1 == 190:
            if KFLAG <= -1:
                _r4 = range(1, NN + 1)
                for I in _r4:
                    IX_[oIX+I] = -IX_[oIX+I]
                else: I = _r4.start + len(_r4)*_r4.step
            return
        break
