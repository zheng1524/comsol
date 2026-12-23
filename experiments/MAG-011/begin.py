"""Single entry for the two budgeted screening stages."""
from pilot import main as pilot
from runs import screen,first_gradients
from common import *
if __name__=='__main__':
    if not EXPLICIT:
        from contact_test import main as check
        check()
    pilot()
    screen()
    if not ORIGINAL:first_gradients()
