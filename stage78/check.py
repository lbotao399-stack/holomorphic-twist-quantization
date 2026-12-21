"""Check off-shell jets, spinor cohomology and source transport."""

import components
import jets
import projector
import source


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    components.check()
    jets.main()
    projector.main()
    source.main()
