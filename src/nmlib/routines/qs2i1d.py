from .xermsg import xermsg

def qs2i1d(_IA, _JA, _A, _N, _KFLAG):
    """Sort an integer array, moving an integer and DP array. This routine sorts the integer array IA and makes the same interchanges in the integer array JA and the double pre- cision array A.  The array IA may be sorted in increasing order or decreasing order.  A slightly modified QUICKSORT algorithm is used."""
    N = _N[0][_N[1]]
    KFLAG = _KFLAG[0][_KFLAG[1]]
    R = TA = TTA = 0.0
    I = IIT = IJ = IT = J = JJT = JT = K = KK = L = M = NN = 0
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    IL = [0]*21
    IU = [0]*21
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NN = N
            if NN < 1:
                xermsg((['SLATEC'], 0), (['QS2I1D'], 0), (['The number of values to be sorted was not positive.'], 0), ([1], 0), ([1], 0))
                return
            if N == 1:
                return
            KK = abs(KFLAG)
            if KK != 1:
                xermsg((['SLATEC'], 0), (['QS2I1D'], 0), (['The sort control parameter, K, was not 1 or -1.'], 0), ([2], 0), ([1], 0))
                return
            if KFLAG < 1:
                _r2 = range(1, NN + 1)
                for I in _r2:
                    IA_[oIA+I] = -IA_[oIA+I]
                else: I = _r2.start + len(_r2)*_r2.step
            M = 1
            I = 1
            J = NN
            R = 0.375
            _p1 = 210
        if _p1 == 210:
            if R <= 0.5898437:
                R = R + 0.0390625
            else:
                R = R - 0.21875
            _p1 = 225
        if _p1 == 225:
            K = I
            IJ = I + int((J - I)*R)
            IT = IA_[oIA+IJ]
            JT = JA_[oJA+IJ]
            TA = A_[oA+IJ]
            if IA_[oIA+I] > IT:
                IA_[oIA+IJ] = IA_[oIA+I]
                IA_[oIA+I] = IT
                IT = IA_[oIA+IJ]
                JA_[oJA+IJ] = JA_[oJA+I]
                JA_[oJA+I] = JT
                JT = JA_[oJA+IJ]
                A_[oA+IJ] = A_[oA+I]
                A_[oA+I] = TA
                TA = A_[oA+IJ]
            L = J
            if IA_[oIA+J] < IT:
                IA_[oIA+IJ] = IA_[oIA+J]
                IA_[oIA+J] = IT
                IT = IA_[oIA+IJ]
                JA_[oJA+IJ] = JA_[oJA+J]
                JA_[oJA+J] = JT
                JT = JA_[oJA+IJ]
                A_[oA+IJ] = A_[oA+J]
                A_[oA+J] = TA
                TA = A_[oA+IJ]
                if IA_[oIA+I] > IT:
                    IA_[oIA+IJ] = IA_[oIA+I]
                    IA_[oIA+I] = IT
                    IT = IA_[oIA+IJ]
                    JA_[oJA+IJ] = JA_[oJA+I]
                    JA_[oJA+I] = JT
                    JT = JA_[oJA+IJ]
                    A_[oA+IJ] = A_[oA+I]
                    A_[oA+I] = TA
                    TA = A_[oA+IJ]
            while True:
                L = L - 1
                if IA_[oIA+L] > IT:
                    continue
                while True:
                    K = K + 1
                    if IA_[oIA+K] < IT:
                        continue
                    break
                if K <= L:
                    IIT = IA_[oIA+L]
                    IA_[oIA+L] = IA_[oIA+K]
                    IA_[oIA+K] = IIT
                    JJT = JA_[oJA+L]
                    JA_[oJA+L] = JA_[oJA+K]
                    JA_[oJA+K] = JJT
                    TTA = A_[oA+L]
                    A_[oA+L] = A_[oA+K]
                    A_[oA+K] = TTA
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
            _p1 = 260
            continue
        if _p1 == 255:
            M = M - 1
            if M == 0:
                if KFLAG < 1:
                    _r3 = range(1, NN + 1)
                    for I in _r3:
                        IA_[oIA+I] = -IA_[oIA+I]
                    else: I = _r3.start + len(_r3)*_r3.step
                return
            I = IL[M-1]
            J = IU[M-1]
            _p1 = 260
        if _p1 == 260:
            if J - I >= 1:
                _p1 = 225
                continue
            if I == J:
                _p1 = 255
                continue
            if I == 1:
                _p1 = 210
                continue
            I = I - 1
            while True:
                I = I + 1
                if I == J:
                    _p1 = 255
                    _j = 255
                    break
                IT = IA_[oIA+I+1]
                JT = JA_[oJA+I+1]
                TA = A_[oA+I+1]
                if IA_[oIA+I] <= IT:
                    continue
                K = I
                while True:
                    IA_[oIA+K+1] = IA_[oIA+K]
                    JA_[oJA+K+1] = JA_[oJA+K]
                    A_[oA+K+1] = A_[oA+K]
                    K = K - 1
                    if IT < IA_[oIA+K]:
                        continue
                    break
                IA_[oIA+K+1] = IT
                JA_[oJA+K+1] = JT
                A_[oA+K+1] = TA
                continue
            if _j:
                _j = 0; continue
        break
