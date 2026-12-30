# Loader: the scientist and the cans

`canguy.js` and `canguy.css` draw a lab scientist who stacks ten cans into a pyramid. The pile is
the progress bar: a can is placed only when `progress()`, a later stage or `finish()` made it due.
Original artwork, plain script, no dependencies, no network, no build step.

```html
<link rel="stylesheet" href="loader/canguy.css">
<script src="loader/canguy.js"></script>
```

## Contract

`window.VMLoader.mount(element, { reducedMotion?: boolean })` returns an instance:

| Call | Effect |
| --- | --- |
| `setStage(name)` | Enter a stage. Missing cans of earlier rows become due. Earlier stages are ignored. |
| `progress(name, fraction)` | `floor(fraction * cans in row)` cans of that row are due. Never goes back. Enters the stage if it is new. |
| `finish()` | All ten due. Promise resolves after the last can and a short settle (about 1.2 s from an empty pile). |
| `fail()` | Failed or stopped. One can tips over, he watches it, shoulders drop. Promise resolves in about 1.5 s. |
| `reset()` | Back to an empty pile. Pending promises resolve. |
| `destroy()` | Removes the artwork and every timer, frame callback and listener. Pending promises resolve. |

After `finish()` or `fail()`, stage and progress calls are ignored until `reset()`.

## Stages and rows

| Stage | Row | Cans | While waiting |
| --- | --- | --- | --- |
| `collapse` | bottom | 4 | lifts a can and reads it, counts, squares up the crate |
| `search` | second | 3 | magnifier on the label, looks along the shelf, compares |
| `score` | third | 2 | weighs two cans, thinks, taps the pile |
| `write` | top | 1 | writes on a clipboard, checks the pile |

Waiting beats play in shuffled order. One or two due cans are carried; three or more are tossed by
the armful, one row at a time. Finishing says nothing about the result, and must stay that way.

## Theming

Reads `--cg-accent`, `--cg-accent-2`, `--cg-ink`, `--cg-ground`, `--cg-shadow` and, optionally,
`--cg-tint-1` to `--cg-tint-4` (can labels by row). It is drawn for a
dark page; the colours come from `../palette.css`. The background is transparent and the drawing scales to the width of its container (7:4).

## Behaviour to know about

- Hidden window: the clock stops and resumes without a jump. `finish()` and `fail()` settle at once
  if the window is hidden, and after 3.2 s at the latest if it stops painting.
- Reduced motion (option, or the system setting): still poses, cans appear in place.

## Swapping the artwork

Replace both files with anything that registers the same `window.VMLoader`. The app uses nothing else.
To restyle this one: `build()` holds the static shapes, `render()` and `renderHead()` draw the figure
from the skeleton, `BEATS` holds the waiting behaviour, `SLOT` and `CRATE` hold the layout.
