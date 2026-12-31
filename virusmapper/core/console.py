"""How a long command says what it is doing.

A command that works for a while prints three things before its result: its
name, what it is going to work on, and one line for each step.

    VirusMAPPER 2.0, v2.0.0
    Screening and triage. Not a diagnosis.

      reads       plot7_R1.fastq.gz
                  plot7_R2.fastq.gz
      catalogue   my-viruses
      host        none given, so no reads are removed
      results     ./results

      [1/5] Grouping identical reads ....... 2,400 reads, 2,091 different    0.03 s
      [2/5] Removing host reads ............ skipped (no host database)           -
      [3/5] Searching the catalogue ........ 1,997 alignments kept           0.44 s

      Finished in 0.69 s

The name of a step is written when the step starts and the rest of its line
when it ends, so a long search shows which step is running and not an empty
screen. Nothing is invented to fill the wait: the search programs report
nothing until they finish, so there is no percentage to show.

A step that fails ends its own line with ``stopped``. Nothing follows it but
the error: no later step, and no result over an empty list, which would read as
a sample in which nothing was found.

Plain ASCII and no colour, so the text can be pasted into a mail. Only the
form is here. What a result may be taken to mean is said by
``core.constraints`` and written by ``core.report``.
"""

import sys
import time

from virusmapper import DISPLAY_NAME, __version__

INDENT = "  "

#: The column where the dots of a step line end and its result starts.
NAME_WIDTH = 40

#: No line of the steps is longer than this, so that it fits any terminal.
LINE_WIDTH = 79


def title():
    """Return the name of the tool with its version."""

    return "%s, v%s" % (DISPLAY_NAME, __version__)


def count(number):
    """Return a whole number as text with commas between the thousands.

    1000000 as 1,000,000. Anything that is not a whole number is left alone.
    """

    if isinstance(number, bool) or not isinstance(number, int):
        return str(number)
    return "{:,}".format(number)


def counted(number, one, many=None):
    """Return a number with its noun, singular for one and plural for the rest.

    ``1 reference``, ``2 references``, ``1,284 records``.
    """

    word = one if number == 1 else (many or one + "s")
    return "%s %s" % (count(number), word)


def duration(seconds):
    """Return a number of seconds as short text for a person to read.

    ``0.44 s`` under a minute, then ``7 min 53 s``, then ``1 h 04 min``.
    """

    seconds = max(0.0, float(seconds))
    if seconds < 59.995:
        return "%.2f s" % seconds
    minutes, rest = divmod(int(round(seconds)), 60)
    if minutes < 60:
        return "%d min %02d s" % (minutes, rest)
    hours, minutes = divmod(minutes, 60)
    return "%d h %02d min" % (hours, minutes)


def settings(pairs):
    """Return lines with label and value in two columns.

    A value may be several lines.

    Only what the command is going to work on, and what the person changed:
    a wrong file is seen before the work starts, and a default is not noise.
    """

    pairs = [(label, value) for label, value in pairs if value is not None]
    width = max([len(label) for label, _value in pairs] or [0]) + 3
    lines = []
    for label, value in pairs:
        values = list(value) if isinstance(value, (list, tuple)) else [value]
        for index, item in enumerate(values):
            lines.append("%s%-*s%s" % (INDENT, width, "" if index else label, item))
    return lines


class Story(object):
    """Prints one command's steps to a stream, and flushes every write.

    ``steps`` is how many steps the command has, for the ``[1/5]`` at the
    start of each line. ``quiet`` prints nothing at all, for ``--json``.
    """

    def __init__(self, steps=0, stream=None, quiet=False, clock=time.time,
                 name_width=NAME_WIDTH):
        """Set the number of steps and where to print, and start timing the command."""

        self.steps = steps
        self.stream = stream
        self.quiet = quiet
        self.clock = clock
        self.name_width = name_width
        self.started = clock()
        self.number = 0
        self.open = False
        self._step_started = None
        self._head = 0
        self._waiting = []

    #: True while a command runs a second time in the same call (see ``start``).
    said_before = False

    def _write(self, text):
        """Write text to the stream and flush it, unless the story is quiet."""

        if self.quiet:
            return
        stream = self.stream if self.stream is not None else sys.stderr
        stream.write(text)
        stream.flush()

    def lines(self, *lines):
        """Write each of the given lines, with a line end after it."""

        self._write("".join(line + "\n" for line in lines))

    # -- the start -----------------------------------------------------------

    def start(self, pairs=(), subtitle=None):
        """Print the name, one line on what the tool is, and what it will work on.

        A command that is started a second time, after BLAST+ was downloaded,
        has said all this already and does not say it again.
        """

        if Story.said_before:
            return
        self.lines(title(), *([subtitle] if subtitle else []))
        rows = settings(pairs)
        if rows:
            self.lines("", *rows)
        self.lines("")

    # -- the steps -----------------------------------------------------------

    def begin(self, name):
        """Write the name of a step and leave its line open until it ends."""

        if self.open:
            self.end()
        self.number += 1
        counter = "[%d/%d]" % (self.number, self.steps) if self.steps else "[%d]" % self.number
        head = "%s%s %s " % (INDENT, counter, name)
        head += "." * max(3, self.name_width - len(head)) + " "
        self._head = len(head)
        self._step_started = self.clock()
        self.open = True
        self._write(head)

    def note(self, text):
        """Print a line for the reader.

        Inside a step it waits until the step's line is closed.
        """

        from virusmapper.core import tools

        text = tools.as_typed_here(text)
        if self.open:
            self._waiting.append(text)
        else:
            self.lines(INDENT + text)

    def _close(self, result, took):
        """End the open step line with its result and time, then print the waiting notes."""

        gap = LINE_WIDTH - self._head - len(result) - len(took)
        self._write("%s%s%s\n" % (result, " " * max(2, gap), took))
        self.open = False
        waiting, self._waiting = self._waiting, []
        self.lines(*[INDENT * 4 + text for text in waiting])

    def end(self, result="done"):
        """Close the step's line with what the step did and how long it took."""

        if self.open:
            self._close(str(result), duration(self.clock() - self._step_started))

    def skip(self, name, why):
        """Print the line of a step that was left out, with the reason.

        A step that was left out is still a line, and says why.
        """

        self.begin(name)
        self._close("skipped (%s)" % why, "-")

    # -- the end -------------------------------------------------------------

    def stopped(self):
        """End the open line after an error or Ctrl+C, so that only the error follows."""

        if self.open:
            self._write("stopped\n")
            self.open = False
            waiting, self._waiting = self._waiting, []
            self.lines(*[INDENT * 4 + text for text in waiting])
        if self.number:
            # Before the first step the blank line after the settings is there already.
            self.lines("")

    def finish(self):
        """Print the time of the whole command, then a blank line before its result."""

        if self.open:
            self.end()
        self.lines("", "%sFinished in %s" % (INDENT, duration(self.clock() - self.started)), "")
