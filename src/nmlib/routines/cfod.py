def cfod(_METH, _ELCO, _TESCO):
    """Subsidiary to DEBDF"""
    METH = _METH[0][_METH[1]]
    I = IB = NQ = NQM1 = NQP1 = 0
    AGAMQ = FNQ = FNQM1 = PINT = RAGQ = RQFAC = RQ1FAC = TSIGN = XPIN = 0.0
    ELCO_, oELCO_ = _ELCO
    oELCO = oELCO_ - 14
    TESCO_, oTESCO_ = _TESCO
    oTESCO = oTESCO_ - 4
    PC = [0.0]*12
    _p1 = 0
    while True:
        if _p1 == 0:
            _t2 = METH
            if _t2 == 1:
                _p1 = 100
                continue
            if _t2 == 2:
                _p1 = 200
                continue
            _p1 = 100
        if _p1 == 100:
            ELCO_[oELCO+14] = 1.0
            ELCO_[oELCO+15] = 1.0
            TESCO_[oTESCO+4] = 0.0
            TESCO_[oTESCO+5] = 2.0
            TESCO_[oTESCO+7] = 1.0
            TESCO_[oTESCO+39] = 0.0
            PC[0] = 1.0
            RQFAC = 1.0
            for NQ in range(2, 13):
                RQ1FAC = RQFAC
                RQFAC = RQFAC/NQ
                NQM1 = NQ - 1
                FNQM1 = float(NQM1)
                NQP1 = NQ + 1
                PC[NQ-1] = 0.0
                for IB in range(1, NQM1 + 1):
                    I = NQP1 - IB
                    PC[I-1] = PC[I-2] + FNQM1*PC[I-1]
                PC[0] = FNQM1*PC[0]
                PINT = PC[0]
                XPIN = PC[0]/2.0
                TSIGN = 1.0
                _r3 = range(2, NQ + 1)
                for I in _r3:
                    TSIGN = -TSIGN
                    PINT = PINT + TSIGN*PC[I-1]/I
                    XPIN = XPIN + TSIGN*PC[I-1]/(I + 1)
                else: I = _r3.start + len(_r3)*_r3.step
                ELCO_[oELCO+NQ*13+1] = PINT*RQ1FAC
                ELCO_[oELCO+NQ*13+2] = 1.0
                _r4 = range(2, NQ + 1)
                for I in _r4:
                    ELCO_[oELCO+I+NQ*13+1] = RQ1FAC*PC[I-1]/I
                else: I = _r4.start + len(_r4)*_r4.step
                AGAMQ = RQFAC*XPIN
                RAGQ = 1.0/AGAMQ
                TESCO_[oTESCO+NQ*3+2] = RAGQ
                if NQ < 12:
                    TESCO_[oTESCO+NQP1*3+1] = RAGQ*RQFAC/NQP1
                TESCO_[oTESCO+NQM1*3+3] = RAGQ
            return
        if _p1 == 200:
            PC[0] = 1.0
            RQ1FAC = 1.0
            for NQ in range(1, 6):
                FNQ = float(NQ)
                NQP1 = NQ + 1
                PC[NQP1-1] = 0.0
                for IB in range(1, NQ + 1):
                    I = NQ + 2 - IB
                    PC[I-1] = PC[I-2] + FNQ*PC[I-1]
                PC[0] = FNQ*PC[0]
                _r5 = range(1, NQP1 + 1)
                for I in _r5:
                    ELCO_[oELCO+I+NQ*13] = PC[I-1]/PC[1]
                else: I = _r5.start + len(_r5)*_r5.step
                ELCO_[oELCO+NQ*13+2] = 1.0
                TESCO_[oTESCO+NQ*3+1] = RQ1FAC
                TESCO_[oTESCO+NQ*3+2] = NQP1/ELCO_[oELCO+NQ*13+1]
                TESCO_[oTESCO+NQ*3+3] = (NQ + 2)/ELCO_[oELCO+NQ*13+1]
                RQ1FAC = RQ1FAC/FNQ
            return
        break
