"""Conifold matrix quotient, operator representatives and flux characters."""

from flux import check as flux
from operators import test_orbits, test_primitive
from quotient import Quotient

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    test_orbits()
    test_primitive()
    for rank, degree in ((2, 10), (3, 6), (4, 5)):
        Quotient(rank).check(degree)
    flux()
