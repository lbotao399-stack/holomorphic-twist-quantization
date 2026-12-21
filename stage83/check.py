"""Run the gauge kernel, both dotted derivatives and colour checks."""

import vertices
import test_kernel

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    vertices.check()
    test_kernel.lines()
    test_kernel.heat()
    test_kernel.rotations()
    test_kernel.independent()
