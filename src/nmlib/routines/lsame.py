from .._rt import _scmp

IOFF_ = [0]
FIRST_ = [True]

def lsame(_CA, _CB):
    """Test two characters to determine if they are the same letter, except for case."""
    LSAME = False
    CA = _CA[0][_CA[1]]
    CB = _CB[0][_CB[1]]
    if FIRST_[0]:
        IOFF_[0] = ord('a') - ord('A')
    FIRST_[0] = False
    LSAME = _scmp(CA, CB) == 0 or ord(CA) - IOFF_[0] == ord(CB)
    return LSAME
