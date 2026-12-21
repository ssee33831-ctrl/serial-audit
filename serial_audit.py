"""Source-checkout entry point. The implementation lives in serial_audit.legacy."""
from serial_audit.legacy import LEGACY, audit, main, _robust_perm_hl, __version__


if __name__ == "__main__":
    main()
