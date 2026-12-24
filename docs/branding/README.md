# CATpyLISA branding

## Approved

`assets/logo.svg` is the master: the **original CATpyLISA logo**, embedded
unchanged as a raster image in an SVG wrapper. The owner restored it on
2026-12-23 (`87f54e1`, "Restore original CATpyLISA logo without graphical
changes"). It replaces the earlier vector reconstruction (`4d7288a`).

It is used by the README header and the Sphinx sidebar (`html_logo`).
Every other asset must be derived from this file, never redrawn.

Palette, taken from the logo:

| Role | Colour | Used for |
|------|--------|----------|
| Text, spiral | `#304447` | wordmark "CAT" and "LISA", galaxy spiral |
| Accent | `#e63932` | "py", triangle |
| Signal | `#196184` | gravitational wave |
| Neutral | `#bcc8ca` | catalogue sheet |
| Background | `#ffffff` | |

Type: Arial / Helvetica, regular weight. Style: flat strokes, round caps, no
gradients or shadows.

Size (checked on the vector reconstruction, to recheck on the original): the full logo, with its wordmark, is legible from about 120 px wide. Below
that the wordmark blurs; use the mark alone (proposal B) once it is approved.

## Proposals awaiting approval

These are not used anywhere yet. **Both were derived from the vector reconstruction (`4d7288a`), which the owner has since replaced with the original logo**: if approved, they should be redone from the original artwork or kept as vector companions by explicit decision. `tests/test_branding.py` fails if the README
or the Sphinx configuration references `proposals/`.

| File | What | Derived how |
|------|------|-------------|
| `proposals/banner-proposal-A.svg` | 1280×320 README/social banner: mark on the left, wordmark and the tagline "Catalogue fusion and evaluation for LISA" on the right | The mark group is copied byte-for-byte from `assets/logo.svg` and scaled ×0.565; same colours and font |
| `proposals/icon-proposal-B.svg` | Square icon (mark without wordmark) for favicon and small sizes | Same mark group, cropped to a square with padding |

Checked by rendering with Inkscape 1.4.4 at 1280 px (banner) and at 256, 64 and
32 px (icon). The icon is recognisable at 64 px. At 32 px the thin strokes fade:
a true favicon would need thicker strokes, which changes the approved geometry
and is therefore left to the owner.

To approve one, move it next to `assets/logo.svg` (for example
`assets/banner.svg`), reference it, and record the approval here.

## Badges

Only badges whose claims are verified are shown:

- licence: GPL-3.0-only, which equals `project.license`;
- Python 3.10 | 3.11, which equals the classifiers and `requires-python`.

`tests/test_branding.py` checks both against `pyproject.toml`.

A CI status badge will be added once the workflow has run on the repository that
will be public. A badge for a private repository does not render for visitors,
and the public repository URL is not decided yet (CAT-20). No coverage,
documentation-hosting or PyPI badge is shown, because none of those exist yet.
