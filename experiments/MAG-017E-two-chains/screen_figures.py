"""Supplemental screen results. Keep rendering independent of the numerical gate."""
from paths_e import *
from enrich import enrich
from review_trace import review
if __name__=='__main__':
    enrich(sys.argv[1])
    review(SCREEN)
