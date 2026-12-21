"""Connected point and homotopy checks."""

import flow
import curvature

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    flow.check_flow()
    flow.check_count()
    curvature.check()
