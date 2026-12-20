"""Stop a block merge when its remaining width budget is exhausted."""
import ctypes as C
from pathlib import Path
from . import blockdp,fast,compact,fast5,indexed
from .fast3 import SplitScore

limited=C.CDLL(str(Path(__file__).with_name('limited.so'))).limited_connect
limited.argtypes=blockdp.lib.connect_blocks.argtypes+[C.c_int]

def align(seqs):
    return fast.align(seqs,scorer=SplitScore,flanks=indexed.placements,
                      choose=fast5._choose,dense_factor=4,intersect=indexed.intersect,
                      merge=compact._merge,limited=limited)
