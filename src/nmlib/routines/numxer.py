from .j4save import j4save

def numxer(_NERR):
    """Return the most recent error number."""
    NUMXER = 0
    NERR_, oNERR = _NERR
    NERR_[oNERR] = j4save(([1], 0), ([0], 0), ([False], 0))
    NUMXER = NERR_[oNERR]
    return NUMXER
