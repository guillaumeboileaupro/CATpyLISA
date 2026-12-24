# CAT-16 — Branding

Date: 2026-12-24. Branch: `docs/cat-16-branding`.

Acceptance: approved logo, banner, accurate badges.

| Item | Status |
|------|--------|
| Approved logo | `assets/logo.svg`, committed by the owner (`4d7288a`). Now shown in the README header and the Sphinx sidebar (`html_logo`); the docs build with no new warning (84, all pre-existing) |
| Banner | **Proposal A awaiting approval**: `docs/branding/proposals/banner-proposal-A.svg`, derived byte-for-byte from the logo mark. Not used until approved |
| Small icon | **Proposal B awaiting approval**: `docs/branding/proposals/icon-proposal-B.svg`, the mark without the wordmark. Usable from 64 px; 32 px would need thicker strokes (owner decision) |
| Badges | License GPL-3.0-only and Python 3.10 \| 3.11. Both are checked against `pyproject.toml` by `tests/test_branding.py`. CI badge deferred until CI has run on the public repository |

Palette, type, usage rules and how to approve a proposal: `docs/branding/README.md`.

## Evidence

- Inkscape 1.4.4 renders: logo at 512, 64 and 32 px; banner at 1280 px; icon at 256, 64 and 32 px. Inspected visually; the banner mark was re-centred after the first render.
- `tests/test_branding.py` (4 tests) passes on Python 3.10 (CI replay environment, `tomli` from the lock) and on 3.11.
- Sphinx 8.1.3 build: rc 0, logo copied to `_static/logo.svg` and shown in the sidebar.

## Left for the owner

Approve, modify or reject banner proposal A and icon proposal B, including the
tagline "Catalogue fusion and evaluation for LISA".
