"""The Ward subtraction, physical projection and ordered covariant jets."""

import gauge
import jets
import response


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    response.check()
    gauge.check()
    jets.check()
