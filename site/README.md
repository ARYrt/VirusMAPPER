# The project page

This folder is the source of the page served by GitHub Pages at
<https://aryrt.github.io/VirusMAPPER/>.

**The page describes a development version with no release.** It says so at the
top, it offers no download, and it must keep doing both until a release
exists. `tests/test_site.py` holds it to that.

## How it is built

```sh
python scripts/build_site.py --out _site
```

writes the finished site into `_site/` (not committed). Open
`_site/index.html` in a browser to look at it. The build fills three things
into `index.html`, so the page cannot drift from the tool:

- the statements about what the tool may and may not claim, from
  `virusmapper/core/constraints.py` — the same module every report uses;
- the version, from the package;
- the terminal captures in `docs/images/`, which `scripts/make_readme_images.py`
  generates from real runs.

`.github/workflows/pages.yml` runs the tests for the page, builds it and
deploys it on every push to `dev` that touches the page or what it is built
from.

## Where the interface's pictures go

Put files in `docs/images/window/` with these names and the page picks them up
on the next build. They are the same files the README shows, kept once. The
built page serves them under `media/`. Nothing else needs editing. Until a
file exists, its fallback is shown.

| File | Where it appears | Until then |
| --- | --- | --- |
| `media/teaser.gif` | the top of the page, beside the headline | the terminal capture of a real run |
| `media/interface-windows.png` | "The optional window" | a note that the window is being redesigned |
| `media/interface-linux.png` | "The optional window" | the same note |
| `media/interface-macos.png` | "The optional window" | the same note |

The teaser's alternative text is in the `slot:teaser` comment in `index.html`;
change it there if the picture shows something else. Pictures of the interface
should be captures of the real program, as the terminal pictures are.

## Rules for this page

- **One theme, and it is dark.** There is no light variant and the page does
  not follow the visitor's system setting. The colours at the top of
  `style.css` are the colours of the program's own window
  (`virusmapper/gui/web/palette.css`), so the two look like one product; change
  them together, and a test compares them. The terminal captures use the same
  family (`scripts/make_readme_images.py`). Pictures added to `media/` should
  be taken in the dark interface. The tests measure the contrast of every
  pairing of text and background.

- **No download link and no link to a release** until a release exists.
- **No performance figure.** The same detector that guards the documents reads
  the built page.
- **No e-mail address.**
- **Wording about results comes from `constraints.py`**, through the
  `{{placeholders}}`, not typed here.
- Search engines are asked not to index the page while the project is in
  review (`<meta name="robots" content="noindex">`). Remove that line when it
  is released.
- No third-party script, font or tracker. The page makes no request to any
  other site.
