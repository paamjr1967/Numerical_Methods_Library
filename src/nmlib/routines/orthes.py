from .._rt import _sign, sqrt

def orthes(_NM, _N, _LOW, _IGH, _A, _ORT):
    """Reduce a real general matrix to upper Hessenberg form using orthogonal similarity transformations."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    I = J = M = II = JJ = LA = MP = KP1 = 0
    F = G = H = SCALE = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    ORT_, oORT_ = _ORT
    oORT = oORT_ - 1
    LA = IGH - 1
    KP1 = LOW + 1
    if LA < KP1:
        return
    for M in range(KP1, LA + 1):
        H = 0.0
        ORT_[oORT+M] = 0.0
        SCALE = 0.0
        _r1 = range(M, IGH + 1)
        for I in _r1:
            SCALE = SCALE + abs(A_[oA+I+(M - 1)*s1A])
        else: I = _r1.start + len(_r1)*_r1.step
        if SCALE != 0.0:
            MP = M + IGH
            for II in range(M, IGH + 1):
                I = MP - II
                ORT_[oORT+I] = A_[oA+I+(M - 1)*s1A]/SCALE
                H = H + ORT_[oORT+I]*ORT_[oORT+I]
            G = -_sign(sqrt(H), ORT_[oORT+M])
            H = H - ORT_[oORT+M]*G
            ORT_[oORT+M] = ORT_[oORT+M] - G
            _r2 = range(M, N + 1)
            for J in _r2:
                F = 0.0
                for II in range(M, IGH + 1):
                    I = MP - II
                    F = F + ORT_[oORT+I]*A_[oA+I+J*s1A]
                F = F/H
                _r3 = range(M, IGH + 1)
                for I in _r3:
                    A_[oA+I+J*s1A] = A_[oA+I+J*s1A] - F*ORT_[oORT+I]
                else: I = _r3.start + len(_r3)*_r3.step
            else: J = _r2.start + len(_r2)*_r2.step
            _r4 = range(1, IGH + 1)
            for I in _r4:
                F = 0.0
                for JJ in range(M, IGH + 1):
                    J = MP - JJ
                    F = F + ORT_[oORT+J]*A_[oA+I+J*s1A]
                F = F/H
                _r5 = range(M, IGH + 1)
                for J in _r5:
                    A_[oA+I+J*s1A] = A_[oA+I+J*s1A] - F*ORT_[oORT+J]
                else: J = _r5.start + len(_r5)*_r5.step
            else: I = _r4.start + len(_r4)*_r4.step
            ORT_[oORT+M] = SCALE*ORT_[oORT+M]
            A_[oA+M+(M - 1)*s1A] = SCALE*G
    return
