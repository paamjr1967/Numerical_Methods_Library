from .._rt import cexp, clog, log

CZERO = complex(0.0, 0.0)

def cs1s2(_ZR, _S1, _S2, _NZ, _ASCLE, _ALIM, _IUF):
    """Subsidiary to CAIRY and CBESK"""
    ZR = _ZR[0][_ZR[1]]
    S1_, oS1 = _S1
    S2_, oS2 = _S2
    NZ_, oNZ = _NZ
    ASCLE = _ASCLE[0][_ASCLE[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    IUF_, oIUF = _IUF
    C1 = S1D = complex(0.0, 0.0)
    AA = ALN = AS1 = AS2 = XX = 0.0
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            AS1 = abs(S1_[oS1])
            AS2 = abs(S2_[oS2])
            AA = S1_[oS1].real
            ALN = S1_[oS1].imag
            if not (AA == 0.0 and ALN == 0.0):
                if AS1 == 0.0:
                    _p1 = 10
                    continue
                XX = ZR.real
                ALN = -XX - XX + log(AS1)
                S1D = S1_[oS1]
                S1_[oS1] = CZERO
                AS1 = 0.0
                if ALN < -ALIM:
                    _p1 = 10
                    continue
                C1 = clog(S1D) - ZR - ZR
                S1_[oS1] = cexp(C1)
                AS1 = abs(S1_[oS1])
                IUF_[oIUF] = IUF_[oIUF] + 1
            _p1 = 10
        if _p1 == 10:
            AA = max(AS1, AS2)
            if AA > ASCLE:
                return
            S1_[oS1] = CZERO
            S2_[oS2] = CZERO
            NZ_[oNZ] = 1
            IUF_[oIUF] = 0
            return
        break
