"""Check the split heat map in the repository's physical matrices."""

import lines
import fibre

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    lines.check()
    fibre.check()
