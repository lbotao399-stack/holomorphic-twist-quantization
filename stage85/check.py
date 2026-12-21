"""Physical linear jets, plus the charged block with finite source choices."""

import jets
import route

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    jets.test()
    route.test()
