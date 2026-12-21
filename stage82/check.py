"""All one-loop coefficient tests."""

import gaussian
import moments

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    gaussian.check()
    moments.check()
