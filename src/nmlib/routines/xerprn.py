from .._rt import _index, _io, _scmp, _setsub
from .i1mach import i1mach
from .xgetua import xgetua

def xerprn(_PREFIX, _NPREF, _MESSG, _NWRAP):
    """Print error messages processed by XERMSG."""
    PREFIX = _PREFIX[0][_PREFIX[1]]
    NPREF = _NPREF[0][_NPREF[1]]
    MESSG = _MESSG[0][_MESSG[1]]
    NWRAP = _NWRAP[0][_NWRAP[1]]
    NUNIT_ = [0]
    CBUFF = '                                                                                                                                                    '
    N = I = LPREF = LWRAP = LENMSG = NEXTC = LPIECE = IDELTA = 0
    IU = [0]*5
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            xgetua((IU, 0), (NUNIT_, 0))
            N = i1mach(([4], 0))
            for I in range(1, NUNIT_[0] + 1):
                if IU[I-1] == 0:
                    IU[I-1] = N
            if NPREF < 0:
                LPREF = len(PREFIX)
            else:
                LPREF = NPREF
            LPREF = min(16, LPREF)
            if LPREF != 0:
                CBUFF = _setsub(CBUFF, 1, LPREF, PREFIX)
            LWRAP = max(16, min(132, NWRAP))
            LENMSG = len(MESSG)
            N = LENMSG
            for I in range(1, N + 1):
                if _scmp(MESSG[LENMSG - 1:LENMSG], ' ') != 0:
                    _p1 = 30
                    _j = 30
                    break
                LENMSG = LENMSG - 1
            if _j:
                _j = 0; continue
            _p1 = 30
        if _p1 == 30:
            if LENMSG == 0:
                CBUFF = _setsub(CBUFF, LPREF + 1, LPREF + 1, ' ')
                for I in range(1, NUNIT_[0] + 1):
                    _io.write(IU[I-1], '(A)', [CBUFF[:LPREF + 1]])
                return
            NEXTC = 1
            while True:
                LPIECE = _index(MESSG[NEXTC - 1:LENMSG], '$$')
                if LPIECE == 0:
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            IDELTA = 0
                            LPIECE = min(LWRAP, LENMSG + 1 - NEXTC)
                            if LPIECE < LENMSG + 1 - NEXTC:
                                for I in range(LPIECE + 1, 1, -1):
                                    if _scmp(MESSG[NEXTC + I - 1 - 1:NEXTC + I - 1], ' ') == 0:
                                        LPIECE = I - 1
                                        IDELTA = 1
                                        _p2 = 54
                                        _j = 54
                                        break
                                if _j:
                                    _j = 0; continue
                            _p2 = 54
                        if _p2 == 54:
                            CBUFF = _setsub(CBUFF, LPREF + 1, LPREF + LPIECE, MESSG[NEXTC - 1:NEXTC + LPIECE - 1])
                            NEXTC = NEXTC + LPIECE + IDELTA
                        break
                elif LPIECE == 1:
                    NEXTC = NEXTC + 2
                    continue
                elif LPIECE > LWRAP + 1:
                    _p3 = 0
                    while True:
                        if _p3 == 0:
                            IDELTA = 0
                            LPIECE = LWRAP
                            for I in range(LPIECE + 1, 1, -1):
                                if _scmp(MESSG[NEXTC + I - 1 - 1:NEXTC + I - 1], ' ') == 0:
                                    LPIECE = I - 1
                                    IDELTA = 1
                                    _p3 = 58
                                    _j = 58
                                    break
                            if _j:
                                _j = 0; continue
                            _p3 = 58
                        if _p3 == 58:
                            CBUFF = _setsub(CBUFF, LPREF + 1, LPREF + LPIECE, MESSG[NEXTC - 1:NEXTC + LPIECE - 1])
                            NEXTC = NEXTC + LPIECE + IDELTA
                        break
                else:
                    LPIECE = LPIECE - 1
                    CBUFF = _setsub(CBUFF, LPREF + 1, LPREF + LPIECE, MESSG[NEXTC - 1:NEXTC + LPIECE - 1])
                    NEXTC = NEXTC + LPIECE + 2
                for I in range(1, NUNIT_[0] + 1):
                    _io.write(IU[I-1], '(A)', [CBUFF[:LPREF + LPIECE]])
                if NEXTC <= LENMSG:
                    continue
                break
            return
        break
