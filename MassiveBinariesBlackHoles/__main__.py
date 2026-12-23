from __future__ import annotations

import argparse

from catpylisa.config import load_config
from catpylisa.workflow import workflow_summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m MassiveBinariesBlackHoles")
    parser.add_argument(
        "--summary",
        action="store_true",
        help="Print the active CATpyLISA workflow summary for MBHB workflows.",
    )
    args = parser.parse_args(argv)

    config = load_config()
    print("MassiveBinariesBlackHoles entrypoint")
    print(workflow_summary(config))
    if not args.summary:
        print("Legacy scientific scripts are available under MassiveBinariesBlackHoles/main_*.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
