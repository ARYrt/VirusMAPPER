"""A bug report a person can hand over without an account.

This module writes text and addresses. It sends nothing. The report holds the
version, the system and the last error, with file names and folders taken out:
the laboratory's data stays on the laboratory's computers, and that includes
the names people give to samples.
"""

import platform
import re
from urllib.parse import quote

from virusmapper import DISPLAY_NAME, __version__
from virusmapper.core import tools

EMAIL = "amrivillast@unal.edu.co"
ISSUES = "https://github.com/ARYrt/VirusMAPPER/issues/new"
SUBJECT = "%s bug report" % DISPLAY_NAME

TEMPLATE = """What I was doing:
{doing}

What happened:
{happened}

About this installation:
{facts}
"""

#: Longest report put into an address. Windows refuses longer ones; the whole
#: text is copied to the clipboard as well.
ADDRESS_LIMIT = 1200

# From where a path starts to the end of its line or quotation: a folder's name
# may hold spaces, and losing some words is better than sending a sample's name.
_PATH = re.compile(r"(?:\b[A-Za-z]:[\\/]|\\\\|(?<![\w.])~?/(?=[^\s/]))[^'\"\n]*")
_FILE = re.compile(
    r"[^\s'\"]+\.(?:fastq|fq|fasta|fa|fna|gbk?|genbank|csv|tsv|txt|jsonl?|xlsx?|pdf|n[a-z]{2})"
    r"(?:\.gz)?\b", re.IGNORECASE)
_FRAME = re.compile(r'File "[^"\n]*virusmapper[\\/]([^"\n]+)", line (\d+), in (\S+)')


def without_names(text):
    """``text`` with folders and data files replaced by a word."""

    return _FILE.sub("[file]", _PATH.sub("[path]", text or ""))


def facts(error=None, detail=None, interface="command line"):
    """Return text about the program, the system and the last error, for a bug report."""

    blast = tools.inspect(tools.REQUIRED).get("blastn")
    lines = [
        "%s, v%s, %s" % (DISPLAY_NAME, __version__, interface),
        platform.platform(),
        "Python %s" % platform.python_version(),
        "BLAST+ %s" % (blast.version if blast and blast.available else "not found"),
    ]
    if error:
        lines.append("Last error: " + without_names(error))
        # Which lines of this program, and nothing of what they were reading.
        frames = [(path.replace("\\", "/"), line, name)
                  for path, line, name in _FRAME.findall(detail or "")]
        lines.extend("  at %s:%s, %s" % frame for frame in frames[-4:])
    return "\n".join(lines)


def render(doing="", happened="", **about):
    """Return the text of a bug report, made from the template."""

    return TEMPLATE.format(doing=doing, happened=happened, facts=facts(**about))


def address(where, text):
    """The address that opens a new message, or a new issue, holding ``text``."""

    if len(text) > ADDRESS_LIMIT:
        text = text[:ADDRESS_LIMIT] + "\n[cut here: paste the copied report instead]"
    if where == "email":
        return "mailto:%s?subject=%s&body=%s" % (
            EMAIL, quote(SUBJECT), quote(text.replace("\n", "\r\n"), safe=""))
    if where == "github":
        return "%s?title=%s&body=%s" % (ISSUES, quote("Bug: "), quote(text, safe=""))
    raise ValueError("a report goes by email or to GitHub")
