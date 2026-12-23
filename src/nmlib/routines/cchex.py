from .crotg import crotg

def cchex(_R, _LDR, _P, _K, _L, _Z, _LDZ, _NZ, _C, _S, _JOB):
    """Update the Cholesky factorization  A=TRANS(R)*R  of a positive definite matrix A of order P under diagonal permutations of the form  TRANS(E)*A*E, where E is a permutation matrix."""
    LDR = _LDR[0][_LDR[1]]
    P = _P[0][_P[1]]
    K = _K[0][_K[1]]
    L = _L[0][_L[1]]
    LDZ = _LDZ[0][_LDZ[1]]
    NZ = _NZ[0][_NZ[1]]
    JOB = _JOB[0][_JOB[1]]
    I = II = IL = IU = J = JJ = KM1 = KP1 = LMK = LM1 = 0
    T = complex(0.0, 0.0)
    R_, oR_ = _R
    s1R = LDR
    oR = oR_ - s1R - 1
    Z_, oZ_ = _Z
    s1Z = LDZ
    oZ = oZ_ - s1Z - 1
    C_, oC_ = _C
    oC = oC_ - 1
    S_, oS_ = _S
    oS = oS_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            KM1 = K - 1
            KP1 = K + 1
            LMK = L - K
            LM1 = L - 1
            _t2 = JOB
            if _t2 == 1:
                _p1 = 10
                continue
            if _t2 == 2:
                _p1 = 130
                continue
            _p1 = 10
        if _p1 == 10:
            _r3 = range(1, L + 1)
            for I in _r3:
                II = L - I + 1
                S_[oS+I] = R_[oR+II+L*s1R]
            else: I = _r3.start + len(_r3)*_r3.step
            _r4 = range(K, LM1 + 1)
            for JJ in _r4:
                J = LM1 - JJ + K
                _r5 = range(1, J + 1)
                for I in _r5:
                    R_[oR+I+(J + 1)*s1R] = R_[oR+I+J*s1R]
                else: I = _r5.start + len(_r5)*_r5.step
                R_[oR+J+(J + 1)*s1R+1] = complex(0.0, 0.0)
            else: JJ = _r4.start + len(_r4)*_r4.step
            if K != 1:
                _r6 = range(1, KM1 + 1)
                for I in _r6:
                    II = L - I + 1
                    R_[oR+I+K*s1R] = S_[oS+II]
                else: I = _r6.start + len(_r6)*_r6.step
            T = S_[oS+1]
            _r7 = range(1, LMK + 1)
            for I in _r7:
                crotg((S_, oS+I+1), ([T], 0), (C_, oC+I), (S_, oS+I))
                T = S_[oS+I+1]
            else: I = _r7.start + len(_r7)*_r7.step
            R_[oR+K+K*s1R] = T
            _r8 = range(KP1, P + 1)
            for J in _r8:
                IL = max(1, L - J + 1)
                _r9 = range(IL, LMK + 1)
                for II in _r9:
                    I = L - II
                    T = C_[oC+II]*R_[oR+I+J*s1R] + S_[oS+II]*R_[oR+I+J*s1R+1]
                    R_[oR+I+J*s1R+1] = C_[oC+II]*R_[oR+I+J*s1R+1] - S_[oS+II].conjugate()*R_[oR+I+J*s1R]
                    R_[oR+I+J*s1R] = T
                else: II = _r9.start + len(_r9)*_r9.step
            else: J = _r8.start + len(_r8)*_r8.step
            if NZ < 1:
                return
            _r10 = range(1, NZ + 1)
            for J in _r10:
                _r11 = range(1, LMK + 1)
                for II in _r11:
                    I = L - II
                    T = C_[oC+II]*Z_[oZ+I+J*s1Z] + S_[oS+II]*Z_[oZ+I+J*s1Z+1]
                    Z_[oZ+I+J*s1Z+1] = C_[oC+II]*Z_[oZ+I+J*s1Z+1] - S_[oS+II].conjugate()*Z_[oZ+I+J*s1Z]
                    Z_[oZ+I+J*s1Z] = T
                else: II = _r11.start + len(_r11)*_r11.step
            else: J = _r10.start + len(_r10)*_r10.step
            return
        if _p1 == 130:
            _r12 = range(1, K + 1)
            for I in _r12:
                II = LMK + I
                S_[oS+II] = R_[oR+I+K*s1R]
            else: I = _r12.start + len(_r12)*_r12.step
            _r13 = range(K, LM1 + 1)
            for J in _r13:
                _r14 = range(1, J + 1)
                for I in _r14:
                    R_[oR+I+J*s1R] = R_[oR+I+(J + 1)*s1R]
                else: I = _r14.start + len(_r14)*_r14.step
                JJ = J - KM1
                S_[oS+JJ] = R_[oR+J+(J + 1)*s1R+1]
            else: J = _r13.start + len(_r13)*_r13.step
            _r15 = range(1, K + 1)
            for I in _r15:
                II = LMK + I
                R_[oR+I+L*s1R] = S_[oS+II]
            else: I = _r15.start + len(_r15)*_r15.step
            _r16 = range(KP1, L + 1)
            for I in _r16:
                R_[oR+I+L*s1R] = complex(0.0, 0.0)
            else: I = _r16.start + len(_r16)*_r16.step
            _r17 = range(K, P + 1)
            for J in _r17:
                if J != K:
                    IU = min(J - 1, L - 1)
                    _r18 = range(K, IU + 1)
                    for I in _r18:
                        II = I - K + 1
                        T = C_[oC+II]*R_[oR+I+J*s1R] + S_[oS+II]*R_[oR+I+J*s1R+1]
                        R_[oR+I+J*s1R+1] = C_[oC+II]*R_[oR+I+J*s1R+1] - S_[oS+II].conjugate()*R_[oR+I+J*s1R]
                        R_[oR+I+J*s1R] = T
                    else: I = _r18.start + len(_r18)*_r18.step
                if not J >= L:
                    JJ = J - K + 1
                    T = S_[oS+JJ]
                    crotg((R_, oR+J+J*s1R), ([T], 0), (C_, oC+JJ), (S_, oS+JJ))
            else: J = _r17.start + len(_r17)*_r17.step
            if NZ < 1:
                return
            _r19 = range(1, NZ + 1)
            for J in _r19:
                _r20 = range(K, LM1 + 1)
                for I in _r20:
                    II = I - KM1
                    T = C_[oC+II]*Z_[oZ+I+J*s1Z] + S_[oS+II]*Z_[oZ+I+J*s1Z+1]
                    Z_[oZ+I+J*s1Z+1] = C_[oC+II]*Z_[oZ+I+J*s1Z+1] - S_[oS+II].conjugate()*Z_[oZ+I+J*s1Z]
                    Z_[oZ+I+J*s1Z] = T
                else: I = _r20.start + len(_r20)*_r20.step
            else: J = _r19.start + len(_r19)*_r19.step
            return
        break
