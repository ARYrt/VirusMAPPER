"""How the command line prints: one heading shape, label rows, numbered steps.

The form follows the Plant Virus Detection Pipeline (PVDP), whose output reads
as a numbered story: a heading for the program, the settings repeated before
any work starts, one heading per step that ends with the step's own totals and
its own time, then the results, and the time of the whole run as the last
line. Plain ASCII and no colour, so that it can be pasted into a mail.

Three things differ on purpose:

* A step that fails ends the output there. A "Results" heading printed after
  an error, over an empty list, would read as a sample in which nothing was
  found.
* Columns are padded with spaces, since a tab breaks on a long label.
* Numbers are grouped (1,000,000), a step says how many steps there are, and a
  time of two minutes or more is also given in minutes.

Only the form is here. What a result may be taken to mean is said by
``core.constraints`` and written by ``core.report``.
"""

import sys
import time

from virusmapper import DISPLAY_NAME

#: The width of a heading's two rules. PVDP's own.
WIDTH = 42

#: The column where a value starts, in a row of settings or totals.
LABEL = 26

#: The same, inside an indented block of facts about one reference.
BLOCK_LABEL = 30


def rule():
    return "=" * WIDTH


def heading(title, centred=False):
    """A blank line, a rule, the title, a rule. No blank line after it."""

    title = str(title)
    if centred:
        line = (" " * max(0, (WIDTH - len(title)) // 2) + title).rstrip()
    else:
        line = " " + title
    return ["", rule(), line, rule()]


def program_heading():
    return heading(DISPLAY_NAME, centred=True)


def results_heading():
    return heading("Results", centred=True)


def row(label, value, width=LABEL, indent=0):
    """``Label:`` at the left, the value at a fixed column."""

    name = " " * indent + str(label) + ":"
    if len(name) >= width:
        return "%s %s" % (name, value)
    return "%-*s%s" % (width, name, value)


def block_row(label, value):
    return row(label, value, width=BLOCK_LABEL + 2, indent=2)


def count(number):
    """1000000 as 1,000,000. Anything that is not a whole number is left alone."""

    if isinstance(number, bool) or not isinstance(number, int):
        return str(number)
    return "{:,}".format(number)


def seconds(elapsed):
    """``0.032 seconds``, and the minutes as well from two minutes on."""

    elapsed = max(0.0, float(elapsed))
    text = "%.3f seconds" % elapsed
    if elapsed >= 120:
        whole = int(round(elapsed))
        text += " (%d min %d s)" % (whole // 60, whole % 60)
    return text


def step_time(number, elapsed):
    return "Execution time of step %d: %s" % (number, seconds(elapsed))


def total_time(elapsed):
    return "Total execution time: %s" % seconds(elapsed)


class Story(object):
    """Prints one command's story to a stream, a line at a time.

    Every line is flushed, so a heading is on screen before its step starts
    and not when the step ends. ``quiet`` prints nothing at all, for ``--json``
    and for callers that want the timing without the text.
    """

    def __init__(self, steps=0, stream=None, quiet=False, clock=time.time):
        self.steps = steps
        self.stream = stream
        self.quiet = quiet
        self.clock = clock
        self.started = clock()
        self.number = 0
        self.open = False
        self._step_started = None
        self._said = False
        self._under_heading = False

    def write(self, *lines):
        if self.quiet:
            return
        stream = self.stream if self.stream is not None else sys.stderr
        for line in lines:
            stream.write(line + "\n")
        stream.flush()

    # -- the start -----------------------------------------------------------

    def program(self, *notice):
        """The program heading, with the scope notice under it when given."""

        self.write(*program_heading())
        if notice:
            self.write(*["! " + line for line in notice])
        self._under_heading = not notice

    def parameters(self, rows):
        """Every setting, also the ones not given, before any work starts."""

        # Directly under the heading, as PVDP has it; after a notice, a blank line.
        self.write(*([] if self._under_heading else [""]) + ["Parameters"])
        self.write(*[row(label, value) for label, value in rows])
        self._under_heading = False

    # -- the steps -----------------------------------------------------------

    def begin(self, title):
        if self.open:
            self.end()
        self.number += 1
        self.open = True
        self._said = False
        self._step_started = self.clock()
        if self.steps:
            name = "Step %d of %d: %s" % (self.number, self.steps, title)
        else:
            name = "Step %d: %s" % (self.number, title)
        self.write(*heading(name))

    def say(self, *lines):
        """A line inside the step that is open, or a plain line before the first."""

        self._said = True
        self.write(*lines)

    def end(self, totals=()):
        """The step's own numbers after a blank line, then its own time."""

        if not self.open:
            return
        elapsed = self.clock() - self._step_started
        lines = []
        if totals:
            if self._said:
                lines.append("")
            lines.extend(row(label, value) for label, value in totals)
        lines.append("")
        lines.append(step_time(self.number, elapsed))
        self.write(*lines)
        self.open = False

    def skip(self, title, *lines):
        """A step that was not chosen is still shown, and says so."""

        self.begin(title)
        self.say(*lines)
        self.end()

    # -- the end -------------------------------------------------------------

    def stopped(self):
        """After an error or Ctrl+C. Nothing follows but the error line."""

        if self.open:
            self.write("", "Stopped in step %d." % self.number)
            self.open = False
        else:
            self.write("")

    def total(self):
        """The whole run, results included. The last line of a command."""

        self.write("", total_time(self.clock() - self.started))
