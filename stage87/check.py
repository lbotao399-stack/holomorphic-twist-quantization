"""Conjugation, source residual, matrix heat transport and BMHV residues."""

import defect
import scalar

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    defect.check()
    scalar.test()
