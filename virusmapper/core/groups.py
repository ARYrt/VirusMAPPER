"""Name groups: a way to read a long list of reported references.

A read is counted for one reference, the one it fits best (``core/assign.py``).
A catalogue built for real work holds many records of one virus (isolates,
strains, single genes), and different reads fit different records best, so
one virus in a sample can still come back as many references. Printed one row
each, that is a long report in which the second virus of the sample is hard to
find.

A *name group* is every reported reference whose name starts the same: up to
the word that ends in "virus" or "viroid" and the single letter or number
after it. ``Potato virus Y isolate GG517, complete genome`` and ``Potato virus
Y strain NTN coat protein gene`` are both in the group ``Potato virus Y``. A
group is shown by its *leading reference*: the one with the strongest call,
then the most reads.

This is a reading aid and nothing more. It is made from the names the
catalogue holds, by the rule above, so it is not a species assignment, and the
tool does not decide which record of a group is the one in the sample. Every
reference keeps its own row in ``<sample>_summary.tsv`` and in
``<sample>_results.json``; nothing is dropped and no call is changed.
"""

import re

#: A run that reports more references than this is shown by name group.
SUMMARY_ABOVE = 20

#: The strongest call first. It orders the references of a group, and the groups.
CALL_ORDER = {"detected": 0, "weak": 1, "below_threshold": 2}

#: Name groups given a row in a report before the rest are left to the tables.
GROUP_LIMIT = 40

#: Why one virus can come back as hundreds of references. ``%d`` is the number
#: of references the search keeps for one read.
WHY_MANY = (
    "A read is counted for one reference, the one it fits best among up to %d that the "
    "search keeps for it. A catalogue with many records of one virus can still report "
    "several of them, because different reads fit different records best. The tool does "
    "not decide which record of a group is the one in the sample."
)

RULE = (
    "A name group is every reported reference whose name starts the same, up to the word "
    "virus or viroid and the letter or number after it. It is a way to read a long list, "
    "made from the names in the catalogue. It is not a species assignment."
)

_PREFIX = re.compile(r"^\s*(UNVERIFIED(_[A-Z]+)?|MAG|TPA(_[a-z]+)?)\s*:\s*", re.IGNORECASE)
_VIRUS_WORD = re.compile(r"(virus|viruses|viroid|virusoid|phage)$", re.IGNORECASE)
_DESIGNATOR = re.compile(r"^([A-Za-z]|\d{1,3}[A-Za-z]?)$")
_EPITHET = re.compile(r"^[a-z]{3,}$")
_MARKER = re.compile(
    r"(,|;|\(|\[|\s(isolate|strain|segment|clone|genotype|variant|voucher|cultivar|genome|"
    r"genomic|complete|partial)\b)", re.IGNORECASE)


def group_name(name):
    """The name group of one reference name. Never empty for a name that is not."""

    text = str(name or "").strip()
    while True:
        shorter = _PREFIX.sub("", text)
        if shorter == text:
            break
        text = shorter
    words = text.split()
    for index, word in enumerate(words):
        bare = word.rstrip(",;:.")
        if not _VIRUS_WORD.search(bare):
            continue
        end = index
        if word == bare and index + 1 < len(words):
            following = words[index + 1].rstrip(",;:.")
            if _DESIGNATOR.match(following):
                end = index + 1
            elif index == 0 and _EPITHET.match(following):
                # A binomial species name: the genus, then the epithet.
                end = index + 1
        return " ".join(words[:end + 1]).rstrip(",;:.")
    # No such word in the name: cut at the first word that starts a description.
    match = _MARKER.search(text)
    if match and match.start() > 0:
        text = text[:match.start()]
    return text.strip() or str(name or "").strip()


def name_of(record):
    """The name group of a result record: the ICTV species where the catalogue has one."""

    taxonomy = record.get("taxonomy") or {}
    species = taxonomy.get("ictv_species")
    if species:
        return str(species).strip()
    return group_name(taxonomy.get("name")) or str(record.get("reference"))


def rank(record):
    """Sort key: the strongest call, then the most reads, breadth and identity."""

    identity = (record.get("identity") or {}).get("mean_percent")
    return (
        CALL_ORDER.get(record.get("call"), len(CALL_ORDER)),
        -int(record["reads"]["total"]),
        -float(record["coverage"]["breadth_fraction"]),
        -(float(identity) if identity is not None else 0.0),
        str(record["reference"]),
    )


def groups_of(records):
    """The name groups of a list of result records, the strongest first.

    Each group is a dict: ``name``, ``records`` (strongest first), ``leader``
    (the first of them), ``count``, ``calls`` (how many of each call) and
    ``identity_range`` (lowest and highest mean identity, or ``None``).
    """

    gathered = {}
    for record in records:
        name = name_of(record)
        gathered.setdefault(name.casefold(), {"name": name, "records": []})["records"].append(
            record)
    groups = []
    for group in gathered.values():
        members = sorted(group["records"], key=rank)
        calls = {call: 0 for call in CALL_ORDER}
        for record in members:
            calls[record.get("call")] = calls.get(record.get("call"), 0) + 1
        identities = [record["identity"]["mean_percent"] for record in members
                      if (record.get("identity") or {}).get("mean_percent") is not None]
        groups.append({
            "name": group["name"],
            "records": members,
            "leader": members[0],
            "count": len(members),
            "calls": calls,
            "identity_range": (min(identities), max(identities)) if identities else None,
        })
    groups.sort(key=lambda group: (rank(group["leader"]), group["name"].casefold()))
    return groups


def is_long(records):
    """Whether a list of reported references is long enough to show by name group."""

    return len(records) > SUMMARY_ABOVE


def calls_text(calls):
    """Return how many references got each call, as short text.

    ``12 detected, 3 weak, 1 below threshold``, leaving out a call that has none.
    """

    words = (("detected", "detected"), ("weak", "weak"), ("below_threshold", "below threshold"))
    parts = ["%d %s" % (calls.get(key, 0), word) for key, word in words if calls.get(key)]
    return ", ".join(parts) if parts else "none"


def line(group):
    """One sentence on a group, to print under its leading reference."""

    count = group["count"]
    if count == 1:
        return "Name group %s: this is its only reported reference." % group["name"]
    text = "Name group %s: leading reference of %d (%s)." % (
        group["name"], count, calls_text(group["calls"]))
    span = group["identity_range"]
    if span and span[0] != span[1]:
        text += " Mean identity in the group from %.1f%% to %.1f%%." % span
    return text
