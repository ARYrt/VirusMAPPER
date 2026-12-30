"""The wording rules of the project, and the detectors that hold them.

VirusMAPPER is a screening tool. Four rules about words follow from that, and
every test that checks one of them reads its lists from this file:

1. **No claim of performance.** No page, output or message says that the tool
   is accurate, sensitive, specific or validated, because nobody has measured
   that. ``claims_in`` finds such a sentence.
2. **Neutral wording.** The tool reports reads that align to a reference. It
   never says that a plant is infected, healthy or free of virus, and it never
   gives a diagnosis. ``not_neutral_in`` finds such a sentence.
3. **The score is not a probability.** ``confidence`` is a read-distribution
   score. ``probability_wording_in`` finds a sentence or a label that calls it
   a probability or a likelihood.
4. **Public pages say what is.** They do not say who decides, what waits or
   what a working session could not do. ``process_wording_in`` finds that.

How a detector reads a text. It splits the text into sentences. A sentence
that holds a listed word is a finding, unless the same sentence denies the
word ("No sensitivity figure is stated") or speaks of a case that is not real
("If a validation study is ever run"). ``DENIALS`` and ``LIMITS`` are the
lists of those words. Rule 4 has no such exception: a sentence about a working
session is a finding even when it says "no".

A sentence that holds a listed word and is right as it is has its exact text
in ``SAID_ON_PURPOSE``, with the reason. A sentence that breaks a rule today
and is not yet corrected has its exact text in ``KNOWN_UNTIL_FIXED``. The
check is strict for every other sentence.

What the detectors cannot see:

- A paraphrase with no listed word: "it finds every virus in the sample",
  "you can trust a negative result", "the plant carries the virus".
- A claim in a sentence that also holds a denial or a limit about something
  else: "No installation is needed and the results are validated."
- What a sentence is about. "Healthy" said of an installation and "infected"
  said of plants in general look the same as the same words said of a sample.
- Words in a picture, and words that a program builds from parts while it runs.
"""

import ast
import bisect
import fnmatch
import html
import os
import re
import subprocess

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

#: Folders that hold no page of the project: tools, builds and caches.
SKIPPED = {".git", "node_modules", "_site", "build", "dist", "blast", "__pycache__"}

#: The pages a reader meets: every document, the pages at the top of the
#: repository and the project page. The window's own pages are left to its tests.
PAGE_PATTERNS = ("README.md", "NOTICE", "CITATION.cff", "docs/*.md", "site/index.html",
                 "site/README.md", "benchmarks/README.md")


# --- reading the repository ---------------------------------------------------


def tracked(*patterns):
    """Return the files of the repository whose path matches one of the patterns, sorted.

    Git is asked, and it only reads. A new file that is not yet committed is
    on the list too, unless it is ignored: it is checked before it is added.
    """

    if os.path.exists(os.path.join(REPO, ".git")):
        # In a checkout a failing git is an error, so that the tests cannot go quiet.
        listing = subprocess.run(
            ("git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"),
            cwd=REPO, capture_output=True, check=True).stdout.decode("utf-8")
        names = sorted(set(name for name in listing.split("\0") if name))
    else:
        # A downloaded copy has no history. Every file in it was tracked.
        names = []
        for folder, folders, files in os.walk(REPO):
            folders[:] = [name for name in folders if name not in SKIPPED]
            for name in files:
                path = os.path.relpath(os.path.join(folder, name), REPO)
                names.append(path.replace(os.sep, "/"))
    return sorted(name for name in names
                  if any(fnmatch.fnmatch(name, pattern) for pattern in patterns)
                  and os.path.isfile(os.path.join(REPO, name)))


def pages():
    """Return the pages a reader meets, found by asking git and not listed by hand."""

    return tracked(*PAGE_PATTERNS)


def read(name):
    """Return the text of one file of the repository, given its path from the top."""

    with open(os.path.join(REPO, name), encoding="utf-8") as handle:
        return handle.read()


def page_text(name):
    """Return the words of one page of the repository: an HTML page without its tags."""

    return html_text(read(name)) if name.endswith(".html") else read(name)


def html_text(page):
    """Return the words of an HTML page, with one block of text for each block of the page."""

    page = re.sub(r"<!--.*?-->", " ", page, flags=re.S)
    page = re.sub(r"<(script|style)\b.*?</\1>", " ", page, flags=re.S)
    # The text that stands in for a picture is read by a visitor too.
    page = re.sub(r'<img\b[^>]*?\balt="([^"]*)"[^>]*>', r"\n\n\1\n\n", page)
    # A term and its description are one statement: "Validation: none".
    page = re.sub(r"\s*</dt>\s*<dd[^>]*>\s*", ": ", page)
    # The cells of one row are one statement, as in a Markdown table.
    page = re.sub(r"</t[dh]>\s*<t[dh][^>]*>", " | ", page)
    page = re.sub(r"</?(p|div|section|article|header|footer|main|nav|aside|figure|figcaption|"
                  r"h[1-6]|ul|ol|li|dl|dt|dd|table|thead|tbody|tr|td|th|pre|blockquote|br|hr|"
                  r"details|summary|title)\b[^>]*>", "\n\n", page)
    page = html.unescape(re.sub(r"<[^>]+>", " ", page))
    blocks = (" ".join(block.split()) for block in page.split("\n\n"))
    return "\n\n".join(block for block in blocks if block)


def package_files(skip=("gui",)):
    """Return the Python files of the package, without the folders that are left out."""

    return [name for name in tracked("virusmapper/*.py")
            if not any(part in skip for part in name.split("/")[1:-1])]


def strings_of(name):
    """Return every string written in one Python file as (line, text), docstrings too."""

    found = []
    _collect_strings(ast.parse(read(name), filename=name), found)
    return found


def docstrings_of(name):
    """Return the docstrings of one Python file as (line, text): module, classes, functions."""

    found = []
    for node in ast.walk(ast.parse(read(name), filename=name)):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):
            text = ast.get_docstring(node)
            if text:
                found.append((node.body[0].lineno, text))
    return found


def _whole_string(node):
    """Return the text of a string expression, or None if the node is not one."""

    if isinstance(node, ast.Constant):
        return node.value if isinstance(node.value, str) else None
    if isinstance(node, ast.JoinedStr):
        # A value put into the string is shown as "{}", so the words stay in one sentence.
        return "".join(part.value if isinstance(part, ast.Constant) else "{}"
                       for part in node.values)
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
        left, right = _whole_string(node.left), _whole_string(node.right)
        return None if left is None or right is None else left + right
    return None


def _collect_strings(node, found):
    """Add the strings under one syntax node to the list, each sentence kept whole."""

    text = _whole_string(node)
    if text is None:
        for child in ast.iter_child_nodes(node):
            _collect_strings(child, found)
        return
    found.append((node.lineno, text))
    # A value put into an f-string is code, and may hold strings of its own.
    for child in ast.walk(node):
        if isinstance(child, ast.FormattedValue):
            _collect_strings(child.value, found)


def json_text(value):
    """Return the names and the words of a JSON value as text, one block for each of them."""

    blocks = []
    _json_blocks("", value, blocks)
    return "\n\n".join(dict.fromkeys(block for block in blocks if block))


def _json_blocks(name, value, blocks):
    """Add one block of text for each name and each string under a JSON value."""

    name = name.replace("_", " ")
    if isinstance(value, dict):
        blocks.append(name)
        for key, inner in value.items():
            _json_blocks(str(key), inner, blocks)
    elif isinstance(value, list):
        for inner in value:
            _json_blocks(name, inner, blocks)
    elif isinstance(value, bool):
        # "wet lab validation: no" is the denial that the record makes.
        blocks.append("%s: %s" % (name, "yes" if value else "no"))
    elif isinstance(value, str):
        blocks.append("%s: %s" % (name, value))
    else:
        blocks.append(name)


# --- from a text to its sentences ---------------------------------------------

#: A line that opens a new statement: a heading or comment, a list item, a
#: table row, a line of a log, a note under a row, or a "name: value" line.
_OPENS_A_BLOCK = re.compile(
    r"\s*(?:#|[-*+]\s|\d+[.)]\s|\||\[|->|[A-Za-z][\w /()'-]{0,30}:(?:\s|$))")
#: A line marked as a quotation or a notice. Such lines continue each other.
_MARKED = re.compile(r"\s*([>!])\s?")
#: A line that stands alone: a heading or comment, a table row, a row of cells
#: set apart by tabs or by three gaps of spaces.
_STANDS_ALONE = re.compile(r"\s*(?:#|\|)|.*\t|(?:.*?\S {2,}(?=\S)){3}")
#: A short form that ends in a full stop and does not end a sentence. A single
#: capital letter is not on the list: "Potato virus Y." ends a sentence.
_NOT_AN_END = re.compile(r"\b(?:al|e\.g|i\.e|vs|cf|approx|[Ff]ig|spp?|var|ca)\.[\"')\]*_`]*$")
_SENTENCE_END = re.compile(r"[.!?][\"')\]*_`]*(?=\s+[\"'(\[*_`|]*[A-Z0-9]|\s*$)")
#: Words in emphasis that open a paragraph and end in a full stop: a run-in heading.
#: The heading and the sentence that it opens are read as one statement.
_RUN_IN_HEADING = re.compile(
    r"^(\s*(?:[-*+]\s+|\d+[.)]\s+)?)(\*{1,2}|_{1,2})([^*_]+?)[.:]\2(\s+\S)")
#: What stands before the words of a list item, a heading or a table row.
_LEADING_MARKS = re.compile(r"^(?:[-+*]\s+|\d+[.)]\s+|#+\s*|\|\s*)+")


def _blocks(text):
    """Split a text into blocks, each a list of (line number, line): one statement or more."""

    blocks, current, marker, alone = [], None, None, False
    for number, line in enumerate(text.replace("\r\n", "\n").split("\n"), 1):
        if not line.strip() or line.lstrip().startswith("```"):
            current = None
            continue
        marked = _MARKED.match(line)
        if marked:
            line = line[marked.end():]
        this_marker = marked.group(1) if marked else None
        this_alone = bool(_STANDS_ALONE.match(line))
        if (current is None or this_marker != marker or alone or this_alone
                or _OPENS_A_BLOCK.match(line)):
            current = []
            blocks.append(current)
        current.append((number, line))
        marker, alone = this_marker, this_alone
    return blocks


def _plain(text):
    """Return a text without its Markdown marks, links and addresses, on one line."""

    text = re.sub(r"!?\[([^\]]*)\]\([^)]*\)", r"\1", text)
    text = re.sub(r"https?://\S+", " ", text)
    text = re.sub(r"<[^>]+>", " ", text)
    text = " ".join(re.sub(r"[*`]", "", text).split())
    return _LEADING_MARKS.sub("", text).rstrip("| ")


def numbered_sentences(text):
    """Return the sentences of a text as (line number, sentence), in reading order."""

    found = []
    for block in _blocks(text):
        starts, joined = [], ""
        for _number, line in block:
            starts.append(len(joined))
            joined += line.strip() + " "
        # The same length as before, so that the line of each sentence stays right.
        joined = _RUN_IN_HEADING.sub(r"\1\2\3:\2\4", joined)
        begin = 0
        ends = [match.end() for match in _SENTENCE_END.finditer(joined)] + [len(joined)]
        for end in ends:
            if end < len(joined) and _NOT_AN_END.search(joined[begin:end]):
                continue
            sentence = _plain(joined[begin:end])
            if sentence:
                first = end - len(joined[begin:end].lstrip())
                found.append((block[bisect.bisect_right(starts, first) - 1][0], sentence))
            begin = end
    return found


def sentences(text):
    """Return the sentences of a text, without their line numbers."""

    return [sentence for _line, sentence in numbered_sentences(text)]


def numbered_labels(text):
    """Return the labels of a text as (line number, label): a cell or line of 1 to 3 words.

    The cells of a line are set apart by a tab, by a bar or by two spaces or more.
    """

    found = []
    for block in _blocks(text):
        for number, line in block if len(block) == 1 else []:
            for cell in re.split(r"[\t|]|\s{2,}", line):
                cell = " ".join(_plain(cell).replace("_", " ").strip(" #:-").split())
                if cell and len(cell.split()) <= 3 and cell[-1] not in ".,;":
                    found.append((number, cell))
    return found


# --- a sentence that denies, and a sentence about a case that is not real ------

#: Words that make a sentence a denial: "No sensitivity figure is stated."
DENIALS = (
    r"\bno\b", r"\bnot\b", r"\bnever\b", r"\bnor\b", r"\bneither\b", r"\bnone\b",
    r"\bnothing\b", r"\bnobody\b", r"\bwithout\b", r"\bcannot\b", r"n't\b",
    r"\brather than\b", r"\binstead of\b", r"\bprohibited\b", r"\bforbid(?:s|den)?\b",
)

#: Words that make a sentence speak of a case that is not real, or not yet.
LIMITS = (r"\bif\b", r"\bwould\b", r"\buntil\b", r"\bunless\b", r"\bwhether\b")

_DENIES = re.compile("|".join(DENIALS), re.I)
_LIMITS = re.compile("|".join(LIMITS), re.I)


def denies_or_limits(sentence):
    """Say whether a sentence denies what it names, or speaks of a case that is not real."""

    return bool(_DENIES.search(sentence) or _LIMITS.search(sentence))


def _search(pattern, text):
    """Search a text for a pattern. A pattern written with capital letters is read with them."""

    return re.search(pattern, text, 0 if re.search(r"(?<!\\)[A-Z]", pattern) else re.I)


def label_findings(cells, patterns, asks=None):
    """Return (words, "label: ...") for each short label that holds a listed word."""

    found = []
    for cell in cells:
        for _line, label in numbered_labels(cell):
            if denies_or_limits(label) or (asks and asks.search(label)):
                continue
            if any(_search(pattern, label) for pattern in patterns):
                found.append((label.lower(), "label: " + label))
    return found


def _scan(text, patterns, absolute=(), other_senses=(), label_patterns=(), asks=None):
    """Return (line, words, sentence) for each sentence or label with a listed word, not denied."""

    found = []
    for line, sentence in numbered_sentences(text):
        # A claim that is itself made of a denial word ("never misses") is no denial.
        rest, taken = sentence, []
        for pattern in absolute:
            taken.extend(match.group(0) for match in re.finditer(pattern, rest, re.I))
            rest = re.sub(pattern, " ", rest, flags=re.I)
        for pattern in other_senses:
            rest = re.sub(pattern, " ", rest, flags=re.I)
        if not taken and not denies_or_limits(rest):
            taken = [match.group(0) for match in (_search(pattern, rest) for pattern in patterns)
                     if match]
        found.extend((line, words.strip(" .:;").lower(), sentence) for words in taken)
    for line, label in numbered_labels(text) if label_patterns else []:
        for words, sentence in label_findings([label], label_patterns, asks):
            found.append((line, words, sentence))
    return found


def _answer(found, lines):
    """Return the findings with their line numbers, or without them."""

    return found if lines else [(words, sentence) for _line, words, sentence in found]


# --- rule 1: no claim of performance ------------------------------------------

#: Words of a performance claim. A sentence that holds one, and does not deny
#: it, says that the tool was measured or approved.
CLAIM_TERMS = (
    r"\baccura(?:cy|te|tely)\b", r"\bsensitivity\b",
    r"\b(?:highly|very|more|most|extremely|sufficiently|ultra)[- ]sensitive\b",
    r"\bsensitive (?:enough|and specific|detection|tool|method|test|assay|screening)\b",
    r"\bspecificity\b", r"\bhighly specific\b", r"\bvalidated\b", r"\bvalidation\b",
    r"\bfalse[- ](?:positive|negative|discovery) rates?\b",
    r"\blimits? of detection\b", r"\blimit-of-detection\b", r"\blod\b", r"\bdetection limit\b",
    r"\bdetection rate\b", r"\berror rate\b",
    r"\bprecision\b", r"\brecall\b", r"\bf1(?:[- ]score)?\b", r"\broc curve\b",
    r"\boutperform\w*", r"\bstate[- ]of[- ]the[- ]art\b", r"\bbest[- ]in[- ]class\b",
    r"\bclinical(?:ly)?\b", r"\bdiagnostic (?:performance|accuracy|grade|quality)\b",
    r"\bdiagnostics?[- ]grade\b", r"\bgold[- ]standard\b", r"\bproven\b",
    r"\breliably detects?\b", r"\bguarantee\w*",
)

#: Claims that are made of a denial word, or that no denial in the sentence can
#: take back. They are findings wherever they stand.
ABSOLUTE_CLAIMS = (
    r"\bnever (?:misses|wrong|fails to (?:detect|find|report))\b",
    r"\bmiss(?:es)? (?:no|nothing)\b",
    r"\b(?:does not|doesn't|cannot|can't|will not|won't) miss\b",
    r"\b(?:no|zero|without|free of) (?:any )?false[- ](?:positive|negative)s?\b(?! rate)",
    r"\bno (?:virus|infection) (?:is|goes|will be) (?:missed|undetected)\b",
    r"\bdetects (?:all|every|any)\b",
    r"\b100 ?(?:%|percent) of (?:the )?(?:virus|infect|case|positive)\w*",
    r"\b100 ?(?:%|percent) (?:accura|sensitiv|specific|reliab|correct)\w*",
    r"\balways (?:correct|right|detects|finds)\b", r"\berror[- ]free\b", r"\bfoolproof\b",
    # A metric with its figure: "accuracy is 100%", "Sensitivity was 0.98".
    r"\b(?:accuracy|sensitivity|specificity|precision|recall)(?: (?:is|was|of|at|reached|"
    r"above|over|about))*[ :=]+\d[\d.,]*",
)

#: The same letters with another meaning. They are taken out before the search.
OTHER_SENSES = (
    # How many digits a number keeps.
    r"\b(?:full|double|single|floating[- ]point|numeric|numerical|decimal)[- ]precision\b",
    r"\b(?:script|paper|file|format)'s precision\b",
    # A check of what a program is given.
    r"\b(?:schema|input|file|format|argument|path) validation\b",
    r"\bcase[- ](?:in)?sensitive\b",
    # The title of a cited work: a year, then the title in quotation marks.
    r"(?<=\(\d{4}\)) \"[^\"]+\"",
)

#: The first rule of this file, kept from the first detector: a figure with a
#: unit beside a metric is a claim, whatever else the sentence says.
_FIGURE = r"\d+(?:\.\d+)?\s*(?:%|percent|copies|reads|ng|pg|fold)"


def _figures_beside_a_metric(text):
    """Return (line, term, excerpt) where a metric stands within 60 characters of a figure."""

    from virusmapper.core import constraints

    found = []
    lowered = text.lower()
    for term in constraints.PROHIBITED_METRICS:
        pattern = r"\b%s\b[^.\n]{0,60}?%s|%s[^.\n]{0,60}?\b%s\b" % (
            re.escape(term), _FIGURE, _FIGURE, re.escape(term))
        for match in re.finditer(pattern, lowered):
            found.append((lowered.count("\n", 0, match.start()) + 1, term, match.group(0)))
    return found


def claims_in(text, lines=False):
    """Return (term, sentence) for each claim of performance in a text. Empty means none."""

    found = _figures_beside_a_metric(text)
    found.extend(_scan(text, CLAIM_TERMS, ABSOLUTE_CLAIMS, OTHER_SENSES))
    return _answer(found, lines)


# --- rule 2: neutral wording --------------------------------------------------

#: What the tool never says about a sample or a plant.
NOT_NEUTRAL = (
    r"\binfected\b", r"\binfections?\b", r"\bdiseased?\b", r"\bdiseases\b",
    r"\bdiagnos(?:is|es|ed|e|ing)\b", r"\btested positive\b", r"\bpositive for\b",
    r"\bvirus[- ]free\b", r"\bfree (?:of|from) (?:any )?virus\w*", r"\bhealthy\b",
    r"\bclean (?:sample|plant|material|lot|tuber|seed)s?\b",
    r"\b(?:sample|plant|material|lot|tuber|seed)s? (?:is|are|was|were|looks?|tested) clean\b",
    r"\bclean bill of health\b", r"\b(?:comes?|came|coming) back clean\b",
    # "Confirmed" as a result. To ask for a confirmation is the tool's own notice.
    r"\b(?:[Vv]irus(?: [A-Z])?|[Vv]iruses|[Ii]nfection|[Pp]resence|[Dd]etection|[Dd]iagnosis|"
    r"[Ss]pecies|[A-Z]{2,6})(?: (?:is|was|are|were|has been|have been))? confirmed\b",
    r"\bconfirmed (?:infection|presence|positive|case|detection|diagnosis|virus)\w*",
    r"\bconfirms? (?:the |an? )?(?:infection|presence|diagnosis|virus)\b",
)

#: A label of one to three words that gives a result in a forbidden word.
NOT_NEUTRAL_LABELS = (
    r"\binfected\b", r"\binfection\b", r"\bdiagnos(?:is|ed)\b", r"\bhealthy\b", r"\bclean\b",
    r"\bconfirmed\b", r"\bdiseased?\b", r"^(?:[A-Z]{2,6}[- ])?[Pp]ositive$",
)

#: A label that asks for a confirmation gives no result.
ASKS = re.compile(r"\b(?:to be|must|should|required?)\b", re.I)


def not_neutral_in(text, lines=False):
    """Return (words, sentence) for each sentence that says what the tool never says."""

    return _answer(_scan(text, NOT_NEUTRAL, label_patterns=NOT_NEUTRAL_LABELS, asks=ASKS), lines)


# --- rule 3: the score is not a probability -----------------------------------

#: Wording that calls the score a probability or a likelihood of infection.
PROBABILITY = (
    r"\bprobabilit(?:y|ies) (?:of|that|the|a|an|is|was)\b", r"\bprobabilit(?:y|ies) ?[=:]",
    r"\b(?:the|a|as a|as the) probabilit(?:y|ies)\b",
    r"\blikelihood\b", r"\bchances? (?:of|that)\b", r"\bodds (?:of|that)\b",
    r"\b(?:likely|probably|certainly|surely|definitely) (?:to be )?"
    r"(?:infected|present|positive|diseased)\b",
    r"\d+ ?(?:%|percent) (?:probab|chance|likel|sure|certain|confiden)\w*",
    r"\b(?:confidence|confident|certain|sure) that (?:the |this |a )?"
    r"(?:plant|sample|virus|species|infection)\b",
    r"\bp ?\( ?(?:infection|infected|presence|virus)\b",
)

#: A label of one to three words that names a probability.
PROBABILITY_LABELS = (r"\bprobabilit(?:y|ies)\b", r"\blikelihood\b", r"\bodds\b")


def probability_wording_in(text, lines=False):
    """Return (words, sentence) where the score is called a probability or a likelihood."""

    return _answer(_scan(text, PROBABILITY, label_patterns=PROBABILITY_LABELS), lines)


# --- rule 4: public pages say what is -----------------------------------------

#: Words that belong to running the project, not to using the tool. Each is a
#: pattern, tried on the page in lower case. These are the first 18, as they
#: were written.
NOT_HERE = (
    r"supervisors?\b", r"the reviewers\b", r"still open\b", r"their answer\b",
    r"until they answer", r"\bis asked of\b", r"\basked of the\b", r"\bteachers?\b",
    r"\bprofessors?\b", r"\bpablo\b", r"\bmauricio\b",
    r"proposal\.md", r"lab_cloud", r"hosted_service", r"docs/archive",
    r"personal website", r"actuallysmart", r"laboratory-owned",
)

#: Words about work that waits, or about what a working session could not do.
#: Each is tried on a sentence of the page.
PROCESS = (
    r"\bdraft for review\b", r"\bstatus: draft\b", r"\bthis session\b",
    r"\bopen items?\b", r"\bopen questions?\b", r"\bblocked from\b", r"\bawaiting\b",
    r"\bto be decided\b", r"\bwaiting for\b", r"\bpending approval\b",
    r"\bnot yet (?:agreed|decided|approved|answered)\b", r"\bwill decide\b",
    r"\b(?:has|have|needs?) to approve\b",
    r"\bthis (?:environment|container|sandbox) (?:cannot|could not|can't)\b",
    r"\bmission brief\b", r"\bTODO\b", r"\bTBD\b", r"\bFIXME\b",
    r"\bI could not\b", r"(?:^|[.!?:;] )I [a-z]+\b",
)


def process_wording_in(text, lines=False):
    """Return (words, sentence) for each sentence about how the project is run."""

    found = []
    for line, sentence in numbered_sentences(text):
        taken = [match.group(0) for match in (_search(pattern, sentence) for pattern in PROCESS)
                 if match]
        found.extend((line, words.strip(" .:;").lower(), sentence) for words in taken)
    return _answer(found, lines)


# --- the exact sentences that are known ---------------------------------------

#: The four rules by name, as the two lists below and the tests call them.
DETECTORS = {
    "claim": claims_in,
    "neutral": not_neutral_in,
    "probability": probability_wording_in,
    "process": process_wording_in,
}

#: Sentences that hold a listed word and are right as they are. Each entry is
#: the rule, the file, the sentence as the detector reads it, and the reason.
#: A sentence leaves this list when it leaves its file: a test asks for that.
SAID_ON_PURPOSE = (
    ("neutral", "docs/project/CONTRIBUTING.md",
     "Any wording that turns an alignment into a diagnosis: A record means that reads aligned "
     "to a reference.",
     "It names what the project refuses."),
    ("process", "docs/project/CONTRIBUTING.md",
     "Notes about how the project is run are not kept in the repository: who is reviewing "
     "what, what is still to be decided and by whom, and proposals that have not been accepted.",
     "It is the rule itself."),
    ("claim", "docs/project/ROADMAP.md",
     "Anything that states diagnostic performance before item 11 exists.",
     "It stands in the list of what will not be built."),
    ("neutral", "docs/project/ROADMAP.md",
     "The tolerances the paper cites — below 5 percent for PVX, PVS, PLRV and PVY, 1 percent "
     "for PYVV — are incidence across a seed lot: the proportion of plants infected.",
     "It explains a seed certification tolerance, and speaks of no sample."),
    ("claim", "docs/project/AUDIT_REPORT.md",
     "GA-VirReport (Galaxy-based, built for regulated quarantine virus and viroid screening) "
     "and the VSD toolkit are the closest existing things to a diagnostics-grade plant-virus "
     "pipeline and are worth reading before scoping Phase 2.",
     "It describes two other tools."),
    ("neutral", "docs/project/AUDIT_REPORT.md",
     "They are better at that than VirusMAPPER will ever be, and they answer a different "
     "question than \"is this certified seed lot infected with PVY\".",
     "It quotes a question that other tools do not answer."),
    ("claim", "docs/project/AUDIT_REPORT.md",
     "21 | Bring-your-own-database as a first-class feature: CLI arguments to select a virus "
     "database and a host database, a db install path for a user's own FASTA or BLAST index, "
     "validation of what the user supplies, and documentation covering download, select, "
     "install and run",
     "The word means a check of the files a user gives."),
    ("claim", "docs/project/AUDIT_REPORT.md",
     "VALITEST D2.2, guidelines for validation of non-targeted techniques —",
     "It is the title of a cited guideline."),
    ("neutral", "virusmapper/cli.py", "healthy",
     "It is a name in the output of `doctor`, said of the installation and not of a plant."),
)

#: Sentences that break a rule today, in a file that is still to be corrected.
#: Each entry is the rule, the file and the sentence as the detector reads it.
#: When a sentence is corrected its entry must go: a test asks for that.
KNOWN_UNTIL_FIXED = ()


def known(rule, name, sentence):
    """Say whether a finding is one of the exact sentences that this file names."""

    if sentence.startswith("label: "):
        sentence = sentence[len("label: "):]
    return any((rule, name, sentence) == entry[:3] for entry in SAID_ON_PURPOSE + KNOWN_UNTIL_FIXED)


def findings(rule, name, text=None):
    """Return (line, words, sentence) for the findings of one rule in one file, known ones too."""

    detector = DETECTORS[rule]
    if text is not None:
        return detector(text, lines=True)
    if not name.endswith(".py"):
        return detector(page_text(name), lines=True)
    from virusmapper.core import constraints

    found = []
    for first, string in strings_of(name):
        # The list of prohibited words is the vocabulary itself, and claims nothing.
        if name == "virusmapper/core/constraints.py" and string in constraints.PROHIBITED_METRICS:
            continue
        found.extend((first + line - 1, words, sentence)
                     for line, words, sentence in detector(string, lines=True))
    return found


def unexpected(rule, name, text=None):
    """Return the findings of one rule in one file as messages, without the known sentences."""

    return ["%s:%d says %r: %s" % (name, line, words, sentence[:200])
            for line, words, sentence in findings(rule, name, text)
            if not known(rule, name, sentence)]
