import sys
from pathlib import Path

try:
    from catpylisa.cli import main
except ImportError:  # source checkout without installation (src/ layout, CAT-08)
    sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
    from catpylisa.cli import main


if __name__ == "__main__":
    raise SystemExit(main())
