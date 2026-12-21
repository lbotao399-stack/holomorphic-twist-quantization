"""The nontrivial finite heat homotopy and physical two-dimensional gauge family."""

import square
import transport

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    square.check()
    transport.gaussian()
    transport.curvature()
