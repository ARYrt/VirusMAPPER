# Loader: the robot at work

`labwork.js` and `labwork.css` draw a robot that automates the work at a laboratory bench, in short
scenes taken from a plant-virus workflow: potato leaflets, liquid nitrogen, spin columns, PCR, ELISA,
sequencing, reading the results. The scenes are shuffled and never play the same way twice.
Beside the bench stands a rack of ten tubes. That rack is the progress bar: a tube fills only when
`progress()`, a later stage or `finish()` made it due.
Original artwork, plain script, no dependencies, no network, no build step.

```html
<link rel="stylesheet" href="loader/labwork.css">
<script src="loader/labwork.js"></script>
```

## Contract

`window.VMLoader.mount(element, { reducedMotion?: boolean, scene?: string })` returns an instance:

| Call | Effect |
| --- | --- |
| `setStage(name)` | Enter a stage. Missing tubes of earlier stages become due. Earlier stages are ignored. |
| `progress(name, fraction)` | `floor(fraction * tubes of the stage)` of its tubes are due. Never goes back. Enters the stage if it is new. |
| `finish()` | All ten due. It puts down what it holds. Promise resolves in about 1.2 s, whatever it was doing. |
| `fail()` | Failed or stopped. It sets things down and rests its hands on the bench; machines wind down. No tube is added. Promise resolves in about 1.5 s. |
| `reset()` | Back to an empty rack and a new scene. Pending promises resolve. |
| `destroy()` | Removes the artwork and every timer, frame callback and listener. Pending promises resolve. |

After `finish()` or `fail()`, stage and progress calls are ignored until `reset()`.

`scene` is for testing: it plays the named scene over and over, whatever the stage. Names are below.

## Stages, tubes and scenes

| Stage | Tubes | Scenes |
| --- | --- | --- |
| `collapse` | 4 | `leaf` leaflets from a potted potato plant into sampling tubes; `grind` mortar, liquid nitrogen and vapour; `weigh` leaf pieces on a balance; `vortex` tubes shaken on a mixer |
| `search` | 3 | `pipette` tube to tube with tip changes; `spin` columns in a microcentrifuge, and the wait; `cycler` tube strips in the thermocycler; `plate` twelve channels into a 96-well plate; `sequencer` cartridge in, run started |
| `score` | 2 | `drop` one drop on the small spectrophotometer; `reader` plate reader, then the plate against the light; `qpcr` round rotor, curves drawing on the screen |
| `write` | 1 | `type` typing, lines coming up; `notebook` notes by hand; `store` tubes into a freezer box |

- A scene lasts about 7 to 12 s. Then it puts things down and rolls along the bench to the next one.
- The next scene is never one of the last three. The scenes of the stage come first. Once all of them
  have played, about three in ten come from other stages.
- A new stage takes over after the current scene has had at least 1.3 s, so four stages in one second
  do not make it run.
- Within a scene the counts, order, targets, pace, pauses, glances, wall and bench clutter are drawn at random.

**The drawing never says anything about the result.** Wells, tubes and curves have one colour,
whatever the data. No ticks, plus signs or viruses, and no celebration. It must stay that way.
There are also no brand names, crests or text on objects.

## Theming

Reads `--cg-accent`, `--cg-accent-2`, `--cg-ink`, `--cg-ground` and `--cg-shadow`, which come from
`../palette.css`. The colours of the robot, equipment, glass and leaves are at the top of `labwork.css`
or beside their class. It is drawn for a dark page. The background is transparent and the drawing
scales to the width of its container (7:4).

## Behaviour to know about

- Hidden window: the clock stops and resumes without a jump. `finish()` and `fail()` settle at once
  if the window is hidden, and after 3.2 s at the latest if it stops painting.
- Reduced motion (option, or the system setting): one still pose per stage, tubes fill in place.

## Why it moves smoothly

Every move starts from the speed the arm already has, and the next one takes over just before the last
has stopped (`FLOW`). Short moves run into each other, the arms extend when something is far, and a
hand that lets go comes to rest instead of stopping dead. The page test measures it: no joint may
change place or speed in a jump between two frames.

The light on its chest is original artwork: twelve plain rays in a warm colour, a small nod to Claude,
which helped to build the program. It is not Anthropic's logo and must not be made into it.

## Adding a scene

Add an entry to `SCENES` in `labwork.js`: `name: { stage, pre, play(s) { ... } }`.

- `play(s)` first puts out the props, then returns a generator that is the script. It yields seconds to wait.
- `pre` is how many seconds into the script makes a good first picture.
- Coordinates: 420 wide; it stands near x = 178; it can reach about 70 to either side of its shoulders and
  steps sideways by himself. Things stand at y = `FR` (front row) or `BK` (back row). Keep x below 340: the
  trolley is there.
- `s.it(svg, x, y, { g: [x, y], l: layer })` makes an item; `g` is where a hand holds it. Layers, back to
  front: `w` wall, `b` under the bench, `m` on the bench behind its hands, `t` tubes, `f` fronts of racks and machines.
- `yield* s.grab(hand, item)`, `yield s.go(item, x, y, angle)`, `s.put(hand)`. Hand 0 is on the left of
  the picture. The hand follows the item it holds, so it always meets the tool.
- `s.tw(object, { key: value }, seconds)` moves anything else; `s.see(x, y)` is where it looks;
  `yield* s.idle(seconds, [hands that are free])` waits without freezing; `s.late(seconds)` says when to wrap up.
- `s.rack`, `s.tube`, `s.pip`, `s.plate`, `s.lid`, `s.screen`, `s.fog`, `s.decor` and `s.room` are the shared props.
- Moving machines register their speed object as `s.motor`, so that it winds down when it is interrupted.

It can be interrupted at any moment: what it holds goes back to where it picked it up.

## Swapping the artwork

Replace both files with anything that registers the same `window.VMLoader`. The app uses nothing else.
