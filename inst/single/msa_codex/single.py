"""One standard BlockDP chain per split, with the certified width bound."""
from . import bounded,fast,compact,fast5,indexed
from .fast3 import SplitScore

def align(seqs):
    return fast.align(seqs,scorer=SplitScore,flanks=indexed.placements,
                      choose=fast5._choose,dense_factor=4,intersect=indexed.intersect,
                      merge=compact._merge,limited=bounded.limited,extended=False)
