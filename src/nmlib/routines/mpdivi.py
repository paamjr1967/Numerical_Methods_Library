from .._rt import _common, _idiv, _io
from .mpchk import mpchk
from .mperr import mperr
from .mpnzr import mpnzr
from .mpstr import mpstr
from .mpunfl import mpunfl

C_MPCOM = _common('MPCOM', 35)

def mpdivi(_X, _IY, _Z):
    """Subsidiary to DQDOTA and DQDOTI"""
    IY = _IY[0][_IY[1]]
    RE_ = [0]
    RS = R1 = C = C2 = B2 = J = I2 = I = KH = K = J1 = J2 = 0
    J11 = IR = IQ = IQJ = 0
    X_, oX_ = _X
    oX = oX_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            RS = X_[oX+1]
            J = IY
            _t2 = J
            if _t2 < 0:
                _p1 = 30
                continue
            if _t2 == 0:
                _p1 = 10
                continue
            _p1 = 40
            continue
        if _p1 == 10:
            _io.write(C_MPCOM[3], "' *** ATTEMPTED DIVISION BY ZERO IN CALL TO MPDIVI ***'", [])
            mperr()
            Z_[oZ+1] = 0
            return
        if _p1 == 30:
            J = -J
            RS = -RS
            _p1 = 40
        if _p1 == 40:
            RE_[0] = X_[oX+2]
            if RS == 0:
                mpnzr(([RS], 0), (RE_, 0), _Z, ([0], 0))
                return
            if J == C_MPCOM[0]:
                mpstr(_X, _Z)
                if RE_[0] <= -C_MPCOM[2]:
                    mpunfl(_Z)
                    return
                Z_[oZ+1] = RS
                Z_[oZ+2] = RE_[0] - 1
                return
            if J == 1:
                mpstr(_X, _Z)
                Z_[oZ+1] = RS
                return
            C = 0
            I2 = C_MPCOM[1] + 4
            I = 0
            B2 = max(8*C_MPCOM[0], _idiv(32767, C_MPCOM[0]))
            if not J >= B2:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        while True:
                            I = I + 1
                            C = C_MPCOM[0]*C
                            if I <= C_MPCOM[1]:
                                C = C + X_[oX+I+2]
                            R1 = _idiv(C, J)
                            _t4 = R1
                            if _t4 < 0:
                                _p1 = 210
                                _j = 210
                                break
                            if _t4 == 0:
                                continue
                            _p3 = 80
                            _j = 80
                            break
                        if _j in (80,):
                            _j = 0; continue
                        if _j: break
                        _p3 = 80
                    if _p3 == 80:
                        RE_[0] = RE_[0] + 1 - I
                        C_MPCOM[5] = R1
                        C = C_MPCOM[0]*(C - J*R1)
                        KH = 2
                        if not I >= C_MPCOM[1]:
                            KH = 1 + C_MPCOM[1] - I
                            _r5 = range(2, KH + 1)
                            for K in _r5:
                                I = I + 1
                                C = C + X_[oX+I+2]
                                C_MPCOM[K+4] = _idiv(C, J)
                                C = C_MPCOM[0]*(C - J*C_MPCOM[K+4])
                            else: K = _r5.start + len(_r5)*_r5.step
                            if C < 0:
                                _p1 = 210
                                _j = 210
                                break
                            KH = KH + 1
                        _r6 = range(KH, I2 + 1)
                        for K in _r6:
                            C_MPCOM[K+4] = _idiv(C, J)
                            C = C_MPCOM[0]*(C - J*C_MPCOM[K+4])
                        else: K = _r6.start + len(_r6)*_r6.step
                        if C < 0:
                            _p1 = 210
                            _j = 210
                            break
                        mpnzr(([RS], 0), (RE_, 0), _Z, ([0], 0))
                        return
                    break
                if _j:
                    _j = 0; continue
            C2 = 0
            J1 = _idiv(J, C_MPCOM[0])
            J2 = J - J1*C_MPCOM[0]
            J11 = J1 + 1
            while True:
                _p7 = 0
                while True:
                    if _p7 == 0:
                        I = I + 1
                        C = C_MPCOM[0]*C + C2
                        C2 = 0
                        if I <= C_MPCOM[1]:
                            C2 = X_[oX+I+2]
                        _t8 = C - J1
                        if _t8 < 0:
                            _j = 140
                            break
                        if _t8 == 0:
                            _p7 = 150
                            continue
                        _p1 = 160
                        _j = 160
                        break
                    if _p7 == 150:
                        if C2 < J2:
                            _j = 140
                            break
                    break
                if _j in (140,):
                    _j = 0; continue
                if _j: break
                break
            if _j:
                _j = 0; continue
            _p1 = 160
        if _p1 == 160:
            RE_[0] = RE_[0] + 1 - I
            K = 1
            _p1 = 180
            continue
        if _p1 == 170:
            K = K + 1
            if K > I2:
                mpnzr(([RS], 0), (RE_, 0), _Z, ([0], 0))
                return
            I = I + 1
            _p1 = 180
        if _p1 == 180:
            IR = _idiv(C, J11)
            IQ = C - IR*J1
            if not IQ < B2:
                IR = IR + 1
                IQ = IQ - J1
            IQ = IQ*C_MPCOM[0] - IR*J2
            if not IQ >= 0:
                IR = IR - 1
                IQ = IQ + J
            if I <= C_MPCOM[1]:
                IQ = IQ + X_[oX+I+2]
            IQJ = _idiv(IQ, J)
            C_MPCOM[K+4] = IQJ + IR
            C = IQ - J*IQJ
            if C >= 0:
                _p1 = 170
                continue
            _p1 = 210
        if _p1 == 210:
            mpchk(([1], 0), ([4], 0))
            _io.write(C_MPCOM[3], "' *** INTEGER OVERFLOW IN MPDIVI, B TOO LARGE ***'", [])
            mperr()
            Z_[oZ+1] = 0
            return
        break
