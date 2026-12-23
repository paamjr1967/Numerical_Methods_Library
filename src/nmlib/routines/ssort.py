from .xermsg import xermsg

def ssort(_X, _Y, _N, _KFLAG):
    """Sort an array and optionally make the same interchanges in an auxiliary array.  The array may be sorted in increasing or decreasing order.  A slightly modified QUICKSORT algorithm is used."""
    N = _N[0][_N[1]]
    KFLAG = _KFLAG[0][_KFLAG[1]]
    R = T = TT = TTY = TY = 0.0
    I = IJ = J = K = KK = L = M = NN = 0
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    IL = [0]*21
    IU = [0]*21
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NN = N
            if NN < 1:
                xermsg((['SLATEC'], 0), (['SSORT'], 0), (['The number of values to be sorted is not positive.'], 0), ([1], 0), ([1], 0))
                return
            KK = abs(KFLAG)
            if KK != 1 and KK != 2:
                xermsg((['SLATEC'], 0), (['SSORT'], 0), (['The sort control parameter, K, is not 2, 1, -1, or -2.'], 0), ([2], 0), ([1], 0))
                return
            if KFLAG <= -1:
                _r2 = range(1, NN + 1)
                for I in _r2:
                    X_[oX+I] = -X_[oX+I]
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
                        T = X_[oX+IJ]
                        if X_[oX+I] > T:
                            X_[oX+IJ] = X_[oX+I]
                            X_[oX+I] = T
                            T = X_[oX+IJ]
                        L = J
                        if X_[oX+J] < T:
                            X_[oX+IJ] = X_[oX+J]
                            X_[oX+J] = T
                            T = X_[oX+IJ]
                            if X_[oX+I] > T:
                                X_[oX+IJ] = X_[oX+I]
                                X_[oX+I] = T
                                T = X_[oX+IJ]
                        while True:
                            L = L - 1
                            if X_[oX+L] > T:
                                continue
                            while True:
                                K = K + 1
                                if X_[oX+K] < T:
                                    continue
                                break
                            if K <= L:
                                TT = X_[oX+L]
                                X_[oX+L] = X_[oX+K]
                                X_[oX+K] = TT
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
                            T = X_[oX+I+1]
                            if X_[oX+I] <= T:
                                continue
                            K = I
                            while True:
                                X_[oX+K+1] = X_[oX+K]
                                K = K - 1
                                if T < X_[oX+K]:
                                    continue
                                break
                            X_[oX+K+1] = T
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
            T = X_[oX+IJ]
            TY = Y_[oY+IJ]
            if X_[oX+I] > T:
                X_[oX+IJ] = X_[oX+I]
                X_[oX+I] = T
                T = X_[oX+IJ]
                Y_[oY+IJ] = Y_[oY+I]
                Y_[oY+I] = TY
                TY = Y_[oY+IJ]
            L = J
            if X_[oX+J] < T:
                X_[oX+IJ] = X_[oX+J]
                X_[oX+J] = T
                T = X_[oX+IJ]
                Y_[oY+IJ] = Y_[oY+J]
                Y_[oY+J] = TY
                TY = Y_[oY+IJ]
                if X_[oX+I] > T:
                    X_[oX+IJ] = X_[oX+I]
                    X_[oX+I] = T
                    T = X_[oX+IJ]
                    Y_[oY+IJ] = Y_[oY+I]
                    Y_[oY+I] = TY
                    TY = Y_[oY+IJ]
            while True:
                L = L - 1
                if X_[oX+L] > T:
                    continue
                while True:
                    K = K + 1
                    if X_[oX+K] < T:
                        continue
                    break
                if K <= L:
                    TT = X_[oX+L]
                    X_[oX+L] = X_[oX+K]
                    X_[oX+K] = TT
                    TTY = Y_[oY+L]
                    Y_[oY+L] = Y_[oY+K]
                    Y_[oY+K] = TTY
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
                T = X_[oX+I+1]
                TY = Y_[oY+I+1]
                if X_[oX+I] <= T:
                    continue
                K = I
                while True:
                    X_[oX+K+1] = X_[oX+K]
                    Y_[oY+K+1] = Y_[oY+K]
                    K = K - 1
                    if T < X_[oX+K]:
                        continue
                    break
                X_[oX+K+1] = T
                Y_[oY+K+1] = TY
                continue
            if _j:
                _j = 0; continue
            _p1 = 190
        if _p1 == 190:
            if KFLAG <= -1:
                _r4 = range(1, NN + 1)
                for I in _r4:
                    X_[oX+I] = -X_[oX+I]
                else: I = _r4.start + len(_r4)*_r4.step
            return
        break
