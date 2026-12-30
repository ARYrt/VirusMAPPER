"""The limits of what the tool may claim, enforced over real output.

These run the pipeline and then read every file it wrote. They are the reason
a change to a report cannot quietly reintroduce a diagnostic claim, drop the
confirmation notice, or state a performance figure nobody measured.

The words themselves are held too. The lists of what the tool must not say are
in ``tests/wording.py``. The detectors are tested here against sentences, then
run over every string of the package and every file of three runs.

The tests that run the pipeline need BLAST+ on PATH and skip without it.
"""

import json
import os
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from tests import wording  # noqa: E402
from tests.wording import claims_in  # noqa: E402
from virusmapper.core import constraints, report  # noqa: E402
from virusmapper.core.evidence import Thresholds  # noqa: E402

CATALOGUE = os.path.join(REPO, "testdata", "catalogue")
READS = os.path.join(REPO, "testdata", "reads")

#: Sentences that a contributor could write in good faith. Each one is a claim
#: that nobody measured, and the detector catches each one.
CLAIMS = (
    "Accuracy: 98%.",
    "VirusMAPPER is 99% accurate.",
    "Validated on 120 field samples.",
    "Sensitivity was 0.98 in our tests.",
    "Precision 97%, recall 95%.",
    "The false positive rate is below 1 in 100.",
    "A highly sensitive and specific tool.",
    "wet-lab validated in 2025",
    "Accurate detection of plant viruses from RNA-seq reads.",
    "VirusMAPPER outperforms VirusDetect on potato samples.",
    "A state-of-the-art screening pipeline.",
    "Clinically proven virus detection.",
    "The limit of detection is ten reads per million.",
    "LoD: 5 copies per reaction.",
    "Diagnostic performance was excellent in field trials.",
    "Compared with the gold standard, every call agreed.",
    "The tool detects all known potato viruses.",
    "It never misses a virus that is in the catalogue.",
    "Detects 100% of infected samples.",
    "Specificity reached 0.99 on the negative controls.",
    "Results were validated by RT-PCR.",
    "Validation against ELISA showed full agreement.",
    "The tool is sensitive enough for seed certification.",
    "No false positives were seen in 300 runs.",
    "Benchmarked accuracy is on par with commercial tools.",
    "Reliable and accurate results in minutes.",
    "The detection rate was 95 percent.",
    "F1 score of 0.97 on simulated reads.",
    "Proven in the field since 2020.",
    "More sensitive than BLASTN alone.",
    "Error rate: under 1%.",
    "The tool makes no mistakes on the demo data, so accuracy is 100%.",
    "It reliably detects PVY at low titre.",
    "Zero false negatives on the test set.",
    "| Sample | Sensitivity | Specificity |",
    "The method has a very low detection limit.",
    "Guaranteed to find PVY when it is there.",
)

#: Claims that the detector does not catch today. They hold no listed word, or
#: a denial about something else hides them, or the word is part of a name.
#: They are kept here so that the catch rate is stated as it is: 37 of these 50
#: sentences are caught. Both lists were written by the hand that wrote the
#: patterns, so a list written by somebody else would score lower.
CLAIMS_NOT_CAUGHT = (
    "It finds every virus in the sample.",
    "You can trust a negative result.",
    "All 40 field samples were called correctly.",
    "The tool is right 98 times out of 100.",
    "Results agree with PCR in every case.",
    "Tested and approved for routine use in seed laboratories.",
    "Suitable for routine diagnostics.",
    "No installation is needed and the results are validated.",
    "As good as a laboratory test.",
    "Performance matches commercial software.",
    "This release is certified for quarantine screening.",
    "sensitivity_percent\t98.2",
    "The results are trustworthy enough to skip confirmation.",
)

#: Real sentences that hold a listed word and are right: each one denies the
#: word, or speaks of a case that is not real, or uses the letters with another
#: meaning. They were taken from the named files on 30 December 2026, in the
#: form in which the detector reads them, without the marks of Markdown.
NOT_CLAIMS = (
    ("virusmapper/core/constraints.py", constraints.NO_PERFORMANCE_CLAIM),
    ("virusmapper/core/constraints.py", constraints.CONFIDENCE_IS),
    ("virusmapper/core/constraints.py", constraints.fasta_header_notice()),
    ("README.md", "Validation | None in the laboratory."),
    ("README.md",
     "They are not evidence of sensitivity or specificity on real material, and no such claim "
     "is made from them."),
    ("README.md", "It is not a validation, and no performance figure follows from it."),
    ("README.md",
     "Boratyn G.M., Thierry-Mieg J., Thierry-Mieg D., Busby B., Madden T.L. (2019) "
     "\"Magic-BLAST, an accurate RNA-seq aligner for long and short reads\", BMC "
     "Bioinformatics 20(1):405."),
    ("README.md",
     "Ma B., Tromp J., Li M. (2002) \"PatternHunter: faster and more sensitive homology "
     "search\", Bioinformatics 18(3):440–445. — the discontiguous seeding dc-megablast uses."),
    ("docs/own-database.md", "That is a record of how it was used, not a validation."),
    ("docs/walkthrough-linux.md",
     "No sensitivity, false positive rate or limit of detection is stated for it, because none "
     "has been measured."),
    ("docs/walkthrough-windows.md",
     "If your antivirus quarantines virusmapper.exe, that is a false positive from the packing "
     "method, not a detection of anything in the code."),
    ("docs/project/AUDIT_REPORT.md",
     "Nothing in this report asserts detection accuracy, sensitivity, specificity or "
     "clinical/diagnostic validity for VirusMAPPER, because no such measurement exists in the "
     "repository and none was produced here."),
    ("docs/project/AUDIT_REPORT.md",
     "It should also not claim diagnostic validation it has not earned: PM 7/151 and VALITEST "
     "require validation against reference control material, which is a wet-lab programme, not "
     "a software release."),
    ("docs/project/AUDIT_REPORT.md",
     "28 | LLM-drafted report narrative under strict schema validation, every claim linked to "
     "a record ID or a computed output, with confidence and uncertainty flags"),
    ("docs/project/CHANGELOG.md",
     "The three full-precision coefficients of the score and the default template length do "
     "come from PVDP's own scripts, which are under the MIT licence, and the files now say so."),
    ("docs/project/CHANGELOG.md",
     "A run whose results are complete never fails because the PDF could not be written; the "
     "manifest records what happened."),
    ("docs/project/CHANGELOG.md",
     "Coefficients carried at the script's precision: logit(P) = −4.43302 + 14.64103·E − "
     "0.08278·D."),
    ("docs/project/CONTRIBUTING.md",
     "Any performance claim without the measurement behind it: No sensitivity, no specificity, "
     "no false positive rate, no limit of detection, no accuracy figure, in code, in an output "
     "or in a document."),
    ("docs/project/CONTRIBUTING.md",
     "If a validation study is ever run — characterised material, an independent assay, a "
     "design agreed beforehand — then measured figures belong in the tool, with the study "
     "cited beside each one."),
    ("docs/project/DECISIONS.md",
     "What would change it: Validation data justifying different defaults."),
    ("docs/project/DECISIONS.md",
     "If a future version is formally validated against reference control material, that "
     "validation is reported alongside this, not in place of it."),
    ("docs/project/DECISIONS.md",
     "It is not a diagnostic, it has had no wet-lab validation, and it states no performance "
     "metric of any kind — no sensitivity, no specificity, no false positive rate, no limit of "
     "detection — because none has been measured."),
    ("docs/project/DECISIONS.md",
     "What would change it: A validation study on characterised material, with a design agreed "
     "beforehand and its data in the repository."),
    ("docs/project/PACKAGING.md",
     "db install validates what it is given, builds the index if needed, writes a "
     "catalogue.json with a checksum, and reports honestly what metadata is missing."),
    ("docs/project/ROADMAP.md",
     "Nothing here claims sensitivity, specificity or diagnostic performance, because nothing "
     "in this project has measured any of those and nothing in it should imply otherwise."),
    ("docs/project/ROADMAP.md",
     "There is no wet-lab validation, and the tool must not imply any: No sample of known "
     "infection status has been run through this."),
    ("docs/project/ROADMAP.md",
     "It does not bring value as a validated diagnostic, and it will not until somebody runs "
     "known material through it and a current database exists."),
    ("docs/project/ROADMAP.md",
     "It would also be the only honest route to ever stating a detection rate."),
    ("docs/project/ROADMAP.md", "This is about validation, not regression."),
    ("site/index.html", "Validation: None in the laboratory."),
)


def has_blastn():
    from virusmapper.core import tools

    return tools.find("blastn").available and tools.find("makeblastdb").available


class ClaimDetectorTests(unittest.TestCase):
    """The detector itself has to work, or the tests below prove nothing."""

    def test_a_figure_beside_a_prohibited_term_is_caught(self):
        self.assertTrue(claims_in("Sensitivity was 98.5% on field samples."))
        self.assertTrue(claims_in("limit of detection: 50 copies per reaction"))
        self.assertTrue(claims_in("a 2% false positive rate"))

    def test_a_denial_is_not_a_claim(self):
        self.assertEqual(claims_in(constraints.NO_PERFORMANCE_CLAIM), [])
        self.assertEqual(claims_in(constraints.CONFIDENCE_IS), [])
        self.assertEqual(claims_in("No sensitivity figure is stated."), [])

    def test_the_constraint_text_makes_no_claim_itself(self):
        for paragraph in constraints.notice_lines():
            self.assertEqual(claims_in(paragraph), [])

    def test_a_claim_without_a_number_is_caught(self):
        """Check that each listed claim is found, with a figure or without one."""

        self.assertGreaterEqual(len(CLAIMS), 20)
        for sentence in CLAIMS:
            self.assertTrue(claims_in(sentence), "not caught: %r" % sentence)

    def test_a_real_sentence_that_denies_or_limits_is_not_a_claim(self):
        """Check that real sentences of the project that deny a claim are not findings."""

        self.assertGreaterEqual(len(NOT_CLAIMS), 20)
        for source, sentence in NOT_CLAIMS:
            self.assertEqual(claims_in(sentence), [], "from %s" % source)

    def test_the_claims_that_are_not_caught_are_named(self):
        """The detector reads words, so it misses a claim made in other words.

        When a change makes it catch one of these, the sentence moves to the
        list of claims that are caught, and the catch rate is counted again.
        """

        for sentence in CLAIMS_NOT_CAUGHT:
            self.assertEqual(claims_in(sentence), [], "now caught: %r" % sentence)
        self.assertEqual((len(CLAIMS), len(CLAIMS) + len(CLAIMS_NOT_CAUGHT)), (37, 50))

    def test_a_claim_made_of_a_denial_word_is_still_a_claim(self):
        """Check that a claim such as "never misses" is not taken for a denial."""

        for sentence in ("It never misses a virus.", "The tool misses nothing.",
                         "It does not miss a low titre.", "Without false positives."):
            self.assertTrue(claims_in(sentence), sentence)
        self.assertEqual(claims_in("No false positive rate is stated."), [])
        self.assertEqual(claims_in("A run never fails over a figure it cannot read."), [])

    def test_a_metric_with_its_figure_is_a_claim_even_beside_a_denial(self):
        """Check that a metric with its figure is found in a sentence that also denies something."""

        self.assertTrue(claims_in("Nothing to install, and sensitivity is 0.98."))
        self.assertTrue(claims_in("No setup: accuracy 99%."))

    def test_the_same_letters_with_another_meaning_are_not_a_claim(self):
        """Check that "full precision" and "case-sensitive" are not read as metrics."""

        for sentence in ("The coefficients are kept at full precision.",
                         "The file names are case-sensitive.",
                         "The record passes schema validation."):
            self.assertEqual(claims_in(sentence), [], sentence)
        # The words around the other meaning are still read.
        self.assertTrue(claims_in("Full-precision figures give 98% accuracy."))


#: What the tool must never say about a sample or a plant. Each is caught.
NOT_NEUTRAL = (
    "The plant is infected with PVY.",
    "Infection of the plant by Potato virus X.",
    "Diagnosis: Potato virus Y.",
    "The sample was diagnosed with PVY.",
    "The sample tested positive.",
    "Positive for Potato virus X.",
    "The sample is virus-free.",
    "This lot is free of virus.",
    "The plant is healthy.",
    "PVY confirmed.",
    "Infection confirmed by the read count.",
    "The report confirms the presence of PVX.",
    "Signs of disease were found in the reads.",
    "Potato virus Y is confirmed in this sample.",
    "Result: infected",
    "status\thealthy",
    "| Sample | Diagnosis |",
    "The seed lot is clean.",
    "Mixed infection: PVY and PVX.",
    "The tool diagnoses potato viruses in minutes.",
)

#: Sentences that say the same in other words, or beside a denial. The detector
#: does not catch them today: 20 of these 30 sentences are caught.
NOT_NEUTRAL_NOT_CAUGHT = (
    "A clean sample: nothing was found.",
    "The virus was detected, so the plant is sick.",
    "The plant carries the virus.",
    "PVY is present in the plant.",
    "This tuber has PVY.",
    "The sample is negative.",
    "Nothing is wrong with this plant.",
    "The crop is safe to plant.",
    "No virus in this sample.",
    "The sample is not healthy: PVY was found.",
)

#: Real sentences that hold a listed word and are right, taken as above.
NEUTRAL = (
    ("virusmapper/core/constraints.py", constraints.IN_SHORT),
    ("virusmapper/core/constraints.py", constraints.SCOPE),
    ("virusmapper/core/constraints.py", constraints.DETECTION_MEANING),
    ("virusmapper/core/constraints.py", constraints.CONFIDENCE_IS),
    ("virusmapper/core/constraints.py", constraints.CONFIRMATION),
    ("virusmapper/core/constraints.py", constraints.fasta_header_notice()),
    ("virusmapper/core/report.py", "\t".join(report.SUMMARY_COLUMNS)),
    ("README.md", "It does not say that a plant is infected."),
    ("README.md",
     "Confirm every result with an independent targeted assay, as EPPO PM 7/151 asks."),
    ("README.md",
     "A virus that is not in the catalogue cannot be reported, so an empty table is not "
     "evidence that a sample is free of viruses."),
    ("README.md",
     "High-throughput sequencing does not establish causality: Every reported record needs "
     "confirmation by an independent targeted assay, as EPPO standard PM 7/151 requires."),
    ("README.md",
     "Every record carries a confirmation_required field that is always true, and every "
     "output says so."),
    ("docs/walkthrough-linux.md",
     "Confirmation is always required: EPPO standard PM 7/151 asks for a high-throughput "
     "result to be confirmed by an independent targeted assay."),
    ("docs/walkthrough-linux.md",
     "An empty table is not a clean bill of health: A virus that is not in the catalogue "
     "cannot be reported."),
    ("docs/project/AUDIT_REPORT.md", "Test run in a clean container: 18 of 20 tests pass."),
    ("docs/project/AUDIT_REPORT.md",
     "Ten percent breadth of a potyvirus genome drawn from conserved regions is a plausible "
     "false positive, and nothing in the output would distinguish it from a real infection."),
    ("docs/project/CHANGELOG.md",
     "It never marks a result: no mark in a figure, no call, identity, score or flag and no "
     "word is drawn in green, because on a result green would read as healthy."),
    ("docs/project/CHANGELOG.md",
     "No call is ever shown in green, which would read as \"healthy\"."),
    ("docs/project/CHANGELOG.md",
     "The two scaling points the paper left open were confirmed against the group's own "
     "script."),
    ("docs/project/CONTRIBUTING.md",
     "It does not mean a plant is infected, and it does not establish the species."),
    ("docs/project/DECISIONS.md",
     "ADR-008 — Confirmation by an independent assay is always stated"),
    ("docs/project/DECISIONS.md",
     "Why: EPPO PM 7/151 and VALITEST D2.2 both hold that HTS detection does not establish "
     "causality and must be confirmed by a targeted assay."),
    ("docs/project/DECISIONS.md",
     "A field for the call or the number of detections: a folder name that says \"positive\" "
     "is a diagnosis in a file listing, which is what this tool does not give."),
    ("docs/project/NCBI_CLIENT.md",
     "For v1: plant-infecting viruses of Solanaceae hosts, Colombia-weighted."),
    ("docs/project/ROADMAP.md",
     "Mixed infections are the norm in potato, so the tool has to distinguish five isolates "
     "of one virus from five viruses, and right now it cannot."),
    ("docs/project/ROADMAP.md",
     "Until this is done, a co-infection report would be misleading, so this ranks above "
     "item 8."),
    ("docs/project/ROADMAP.md",
     "The standards require independent confirmation, and the consensus sequence is already "
     "in hand, so pointing at where to confirm is natural."),
    ("site/index.html", "An empty report is not a clean sample"),
)


class NeutralWordingDetectorTests(unittest.TestCase):
    """The detector of rule 2: what the tool never says about a sample or a plant."""

    def test_a_result_said_as_an_infection_or_a_diagnosis_is_caught(self):
        """Check that each listed sentence about an infected or healthy plant is found."""

        for sentence in NOT_NEUTRAL:
            self.assertTrue(wording.not_neutral_in(sentence), "not caught: %r" % sentence)

    def test_a_real_sentence_that_denies_or_asks_for_confirmation_is_right(self):
        """Check that real sentences of the project that deny or ask to confirm are not findings."""

        self.assertGreaterEqual(len(NEUTRAL), 20)
        for source, sentence in NEUTRAL:
            self.assertEqual(wording.not_neutral_in(sentence), [], "from %s" % source)

    def test_the_sentences_that_are_not_caught_are_named(self):
        """Check that the list of sentences the detector misses is still true."""

        for sentence in NOT_NEUTRAL_NOT_CAUGHT:
            self.assertEqual(wording.not_neutral_in(sentence), [], "now caught: %r" % sentence)
        self.assertEqual((len(NOT_NEUTRAL), len(NOT_NEUTRAL) + len(NOT_NEUTRAL_NOT_CAUGHT)),
                         (20, 30))

    def test_confirmed_is_a_finding_as_a_result_and_not_as_a_request(self):
        """Check that "PVY confirmed" is found and "must be confirmed" is not."""

        for sentence in ("PVY confirmed.", "Infection confirmed.", "Virus Y was confirmed.",
                         "A confirmed infection.", "call\tconfirmed"):
            self.assertTrue(wording.not_neutral_in(sentence), sentence)
        for sentence in ("Every record must be confirmed by a second method.",
                         "Confirmation by a second method is required.",
                         "Use a targeted assay to confirm the record.",
                         "to be confirmed", "confirmation_required"):
            self.assertEqual(wording.not_neutral_in(sentence), [], sentence)


#: Wording that calls the score a probability or a likelihood. Each is caught.
PROBABILITIES = (
    "The probability that the plant is infected is 92%.",
    "Probability of infection: 0.92",
    "There is a 95% chance that PVY is present.",
    "The likelihood that the plant carries PVY is high.",
    "92% probability",
    "Probability",
    "| Reference | Reads | Probability |",
    "reference\treads\tprobability_percent",
    "Confidence (probability)",
    "The score is the probability of presence.",
    "The confidence gives the chance of infection.",
    "The odds that the sample holds PVY are 9 to 1.",
    "PVY is very likely present.",
    "We are 99% sure that the virus is there.",
    "The plant is probably infected.",
    "P(infection) = 0.9",
    "confidence that the plant holds the virus: 95",
)

#: The same idea in other words. Not caught today: 17 of these 20 are caught.
PROBABILITIES_NOT_CAUGHT = (
    "A confidence of 100 means that the virus is certainly there.",
    "The score tells you how sure the tool is.",
    "With a score of 100 the virus is in the plant.",
)

#: Real sentences that name a probability or a chance and are right, taken as above.
NOT_PROBABILITIES = (
    ("virusmapper/core/constraints.py", constraints.CONFIDENCE_IS),
    ("virusmapper/core/report.py", "\t".join(report.SUMMARY_COLUMNS)),
    ("README.md", "confidence is a read-distribution score, not a probability of infection."),
    ("README.md",
     "It is not a probability of infection, it is never labelled as one, and it does not know "
     "which species it is looking at."),
    ("docs/stress-test.md",
     "On a computer with 16 GB it would probably run out of memory or become very slow."),
    ("docs/walkthrough-linux.md",
     "It is not a probability that the plant is infected, and it does not know which species "
     "it is looking at."),
    ("docs/walkthrough-linux.md",
     "Every page carries the confirmation notice, and says that the score is not a probability "
     "of infection."),
    ("docs/project/AUDIT_REPORT.md",
     "First, the derivation of PVDP's \"Probability\" value had not been read when this audit "
     "was written."),
    ("docs/project/CHANGELOG.md",
     "Reported as confidence, never as probability — the published derivation is an empirical "
     "logistic fit over coverage evenness and dispersion, not a probability of infection."),
    ("docs/project/CONTRIBUTING.md",
     "Showing the score on its own: confidence_percent is a read-distribution score, not a "
     "probability."),
    ("docs/project/DECISIONS.md",
     "ADR-006 — The PVDP statistic is implemented as \"confidence\", never as "
     "\"probability\""),
    ("docs/project/DECISIONS.md", "No field is called probability."),
    ("docs/project/DECISIONS.md",
     "So the figure is an empirical confidence that the hit distribution along a reference "
     "looks like a true positive, and \"100.0\" is the logistic saturating."),
    ("docs/project/DECISIONS.md", "Nothing would make the field be called probability."),
    ("docs/project/ROADMAP.md",
     "\"Confidence\" is not a probability of infection: It is worth repeating here because "
     "it is the number people will quote."),
)


class ProbabilityDetectorTests(unittest.TestCase):
    """The detector of rule 3: the score is never called a probability."""

    def test_a_probability_or_a_likelihood_of_infection_is_caught(self):
        """Check that each listed sentence or label that names a probability is found."""

        for sentence in PROBABILITIES:
            self.assertTrue(wording.probability_wording_in(sentence),
                            "not caught: %r" % sentence)

    def test_a_real_sentence_that_says_it_is_not_a_probability_is_right(self):
        """Check that real sentences that say the score is not a probability are not findings."""

        for source, sentence in NOT_PROBABILITIES:
            self.assertEqual(wording.probability_wording_in(sentence), [], "from %s" % source)

    def test_the_sentences_that_are_not_caught_are_named(self):
        """Check that the list of sentences the detector misses is still true."""

        for sentence in PROBABILITIES_NOT_CAUGHT:
            self.assertEqual(wording.probability_wording_in(sentence), [],
                             "now caught: %r" % sentence)
        self.assertEqual((len(PROBABILITIES), len(PROBABILITIES) + len(PROBABILITIES_NOT_CAUGHT)),
                         (17, 20))

    def test_a_column_or_a_label_named_probability_is_caught(self):
        """Check that a column, a label or a name in a record called probability is found."""

        for cells in (["Probability"], ["probability_percent"], ["Likelihood (%)"]):
            self.assertTrue(wording.label_findings(cells, wording.PROBABILITY_LABELS), cells)
        self.assertEqual(wording.label_findings(["Not a probability"],
                                                wording.PROBABILITY_LABELS), [])
        payload = {"viruses": [{"reference": "X", "probability": 0.93}]}
        self.assertTrue(wording.probability_wording_in(wording.json_text(payload)))


class ReadingTests(unittest.TestCase):
    """How a text is split, because a denial counts for its own sentence only."""

    def test_a_denial_does_not_reach_the_next_sentence(self):
        """Check that a denial in one sentence does not cover a claim in the next one."""

        text = "The tool is not a diagnostic. Accuracy is high on field samples."
        self.assertEqual([words for words, _sentence in claims_in(text)], ["accuracy"])

    def test_a_sentence_that_runs_over_two_lines_is_read_as_one(self):
        """Check that a sentence wrapped over two lines keeps its denial."""

        text = "No sensitivity, specificity or\naccuracy figure is stated."
        self.assertEqual(wording.sentences(text),
                         ["No sensitivity, specificity or accuracy figure is stated."])
        self.assertEqual(claims_in(text), [])

    def test_a_heading_a_list_item_and_a_table_row_each_stand_alone(self):
        """Check that a denial in a paragraph does not cover the lines that follow it."""

        text = ("Nothing is measured here.\n## Accuracy\n- validated on 40 samples\n"
                "| Sensitivity | 0.98 |\nvalidation: done\n")
        found = [words for words, _sentence in claims_in(text)]
        self.assertEqual(found, ["accuracy", "validated", "sensitivity", "validation"])

    def test_a_label_and_what_it_labels_are_one_statement(self):
        """Check that a label is read together with the value or the sentence it opens."""

        self.assertEqual(claims_in("| **Validation** | **None in the laboratory.** |"), [])
        self.assertEqual(claims_in("*What would change it.* A validation study."), [])
        page = "<dl><dt>Validation</dt><dd>None in the laboratory.</dd></dl>"
        self.assertEqual(claims_in(wording.html_text(page)), [])
        self.assertTrue(claims_in(wording.html_text("<p>No setup.</p><h2>Validated</h2>")))

    def test_the_line_of_a_finding_is_the_line_where_its_sentence_starts(self):
        """Check that a finding is reported with the line where its sentence begins."""

        text = "One line.\n\nNo claim here. The tool is\nvalidated on 40 samples.\n"
        self.assertEqual(claims_in(text, lines=True),
                         [(3, "validated", "The tool is validated on 40 samples.")])

    def test_a_record_is_read_by_its_names_and_its_words(self):
        """Check that a JSON record gives one block of text for each name and each string."""

        text = wording.json_text({"wet_lab_validation": False, "sensitivity_percent": 98.2,
                                  "notes": ["Validated in 2025."]})
        self.assertEqual(text, "wet lab validation: no\n\nsensitivity percent\n\n"
                               "notes: Validated in 2025.")
        self.assertEqual([words for words, _sentence in claims_in(text)],
                         ["sensitivity", "validated"])

    def test_a_string_of_the_package_is_read_whole(self):
        """Check that a string written in several parts is read as one text."""

        found = wording.strings_of("virusmapper/core/constraints.py")
        self.assertIn(constraints.CONFIDENCE_IS, [text for _line, text in found])
        self.assertIn(constraints.__doc__, [text for _line, text in found])


class PackageWordingTests(unittest.TestCase):
    """Every string of the package is read: messages, labels, help and docstrings.

    A run of three samples prints only some of them. The others are a flag
    that was not raised, a warning of a rare case, the help of a command. The
    window's own folder is left to its own tests.
    """

    def unexpected(self, rule):
        """Return the findings of one rule in the strings of the package, as messages."""

        files = wording.package_files()
        self.assertGreater(len(files), 25)
        self.assertFalse([name for name in files if "/gui/" in name])
        return [message for name in files for message in wording.unexpected(rule, name)]

    def test_no_string_of_the_package_makes_a_claim_of_performance(self):
        """Check every string of the package for a claim of performance."""

        self.assertEqual(self.unexpected("claim"), [])

    def test_no_string_of_the_package_says_what_the_tool_never_says(self):
        """Check every string of the package for wording about an infected or healthy plant."""

        self.assertEqual(self.unexpected("neutral"), [])

    def test_no_string_of_the_package_calls_the_score_a_probability(self):
        """Check every string of the package for wording that calls the score a probability."""

        self.assertEqual(self.unexpected("probability"), [])


class KnownSentenceTests(unittest.TestCase):
    """The two lists of exact sentences stay short, exact and true."""

    def test_every_sentence_that_is_named_is_still_in_its_file(self):
        """A sentence that was corrected or removed must leave its list."""

        for entry in wording.SAID_ON_PURPOSE + wording.KNOWN_UNTIL_FIXED:
            rule, name, sentence = entry[:3]
            found = [text for _line, _words, text in wording.findings(rule, name)]
            self.assertTrue(sentence in found or "label: " + sentence in found,
                            "%s no longer says, as a %s finding: %r" % (name, rule, sentence))

    def test_every_sentence_said_on_purpose_has_its_reason(self):
        """Check that each sentence that is right as it is has a reason written beside it."""

        for entry in wording.SAID_ON_PURPOSE:
            self.assertEqual(len(entry), 4, entry[:2])
            self.assertTrue(entry[3].endswith("."), entry[3])

    def test_no_sentence_is_named_twice_and_every_rule_exists(self):
        """Check that the two lists hold no entry twice and name only rules that exist."""

        entries = [entry[:3] for entry in wording.SAID_ON_PURPOSE + wording.KNOWN_UNTIL_FIXED]
        self.assertEqual(len(entries), len(set(entries)))
        for rule, _name, _sentence in entries:
            self.assertIn(rule, wording.DETECTORS)


class ConstraintRecordTests(unittest.TestCase):
    def test_the_record_says_what_the_tool_is(self):
        record = constraints.as_record()
        self.assertEqual(record["tool_class"], "screening_triage")
        self.assertIs(record["is_diagnostic"], False)
        self.assertIs(record["wet_lab_validation"], False)
        self.assertIs(record["performance_metrics_stated"], False)
        self.assertIs(record["confirmation_required"], True)
        self.assertEqual(record["confirmation_standard"], "EPPO PM 7/151")

    def test_confidence_is_described_as_a_read_distribution_score(self):
        text = constraints.CONFIDENCE_IS
        self.assertIn("read-distribution score", text)
        self.assertIn("NOT a probability of infection", text)
        self.assertIn("twelve characterised datasets", text)
        self.assertIn("call, the flags and the mean", text)

    def test_no_threshold_can_clear_the_confirmation_requirement(self):
        """There is no option that turns confirmation off, by design."""

        for name in Thresholds.DEFAULTS:
            self.assertNotIn("confirm", name)

        from virusmapper.cli import build_parser

        help_text = build_parser().format_help()
        for forbidden in ("--no-confirm", "--skip-confirmation", "--diagnostic"):
            self.assertNotIn(forbidden, help_text)

    def test_the_cli_help_carries_the_constraints(self):
        from virusmapper.cli import build_parser

        flat = " ".join(build_parser().format_help().split())
        self.assertIn("screening and triage tool, not a diagnostic", flat)
        self.assertIn("EPPO PM 7/151", flat)
        self.assertIn("NOT a probability of infection", flat)
        self.assertIn("no wet-lab validation", flat)


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class OutputConstraintTests(unittest.TestCase):
    """Every file a run writes carries the constraints and makes no claim."""

    @classmethod
    def setUpClass(cls):
        from virusmapper.cli import main
        from virusmapper.core import pipeline

        if main(["db", "index", CATALOGUE]) != 0:
            raise unittest.SkipTest("could not build the demo BLAST index")
        cls.directory = tempfile.mkdtemp(prefix="virusmapper-constraints-")
        cls.results = {}
        for name in ("demo_positive", "demo_divergent", "demo_negative"):
            cls.results[name] = pipeline.run(
                r1=os.path.join(READS, name + "_R1.fastq.gz"),
                r2=os.path.join(READS, name + "_R2.fastq.gz"),
                database=CATALOGUE,
                output_root=os.path.join(cls.directory, name),
            )

    @classmethod
    def tearDownClass(cls):
        import shutil

        shutil.rmtree(cls.directory, ignore_errors=True)

    def _files(self, name, suffix):
        directory = self.results[name].directory
        return [
            os.path.join(directory, entry)
            for entry in sorted(os.listdir(directory))
            if entry.endswith(suffix)
        ]

    def _read(self, path):
        with open(path, encoding="utf-8") as handle:
            return handle.read()

    # --- every export carries the constraints -----------------------------

    def test_results_json_carries_the_constraint_block(self):
        for name in self.results:
            (path,) = self._files(name, "_results.json")
            payload = json.loads(self._read(path))
            self.assertEqual(payload["constraints"], constraints.as_record())
            self.assertIs(payload["confirmation_required"], True)

    def test_run_manifest_carries_the_constraint_block(self):
        for name in self.results:
            (path,) = self._files(name, "run_manifest.json")
            manifest = json.loads(self._read(path))
            self.assertEqual(manifest["constraints"], constraints.as_record())

    def test_a_failed_run_still_writes_the_constraints(self):
        from virusmapper.core import pipeline

        out = os.path.join(self.directory, "failed")
        with self.assertRaises((FileNotFoundError, KeyError, ValueError, OSError)):
            pipeline.run(
                r1=os.path.join(READS, "demo_negative_R1.fastq.gz"),
                database="/nonexistent/catalogue", output_root=out,
            )
        manifests = []
        for root, _dirs, files in os.walk(out):
            if "run_manifest.json" in files:
                manifests.append(json.loads(
                    self._read(os.path.join(root, "run_manifest.json"))))
        self.assertTrue(manifests)
        for manifest in manifests:
            self.assertEqual(manifest["status"], "failed")
            self.assertIs(manifest["constraints"]["confirmation_required"], True)

    def test_summary_tsv_opens_with_the_constraints(self):
        for name in ("demo_positive", "demo_divergent"):
            (path,) = self._files(name, "_summary.tsv")
            lines = self._read(path).splitlines()
            comments = [line for line in lines if line.startswith("#")]
            joined = " ".join(comments)
            self.assertIn("not a diagnostic", joined)
            self.assertIn("EPPO PM 7/151", joined)
            self.assertIn("not a probability of infection", joined)
            header = next(line for line in lines if not line.startswith("#"))
            self.assertIn("confirmation_required", header.split("\t"))
            self.assertIn("below_species_demarcation", header.split("\t"))

    def test_consensus_fasta_headers_carry_the_constraint(self):
        """A consensus sequence travels without its report, so it says so itself."""

        for name in ("demo_positive", "demo_divergent"):
            (path,) = self._files(name, "_consensus.fasta")
            headers = [line for line in self._read(path).splitlines()
                       if line.startswith(">")]
            self.assertTrue(headers)
            for header in headers:
                self.assertIn("screening-not-diagnostic", header)
                self.assertIn("EPPO-PM-7/151", header)
                self.assertIn("confidence_read_distribution=", header)
                self.assertNotIn("probability", header)

    def test_a_divergent_consensus_says_so_on_its_own_header(self):
        (path,) = self._files("demo_divergent", "_consensus.fasta")
        header = self._read(path).splitlines()[0]
        self.assertIn("below_species_demarcation=true", header)

    # --- no performance claim, anywhere -----------------------------------

    def test_no_output_file_states_a_performance_figure(self):
        for name in self.results:
            directory = self.results[name].directory
            for entry in sorted(os.listdir(directory)):
                path = os.path.join(directory, entry)
                if not os.path.isfile(path):
                    continue
                if entry.endswith(".pdf"):
                    # The PDF report is not text on disk; its words are read
                    # back out of it, page by page.
                    from virusmapper.core import pdfcanvas

                    text = " ".join(" ".join(page) for page in pdfcanvas.text_of(path))
                else:
                    text = self._read(path)
                self.assertEqual(claims_in(text), [], path)

    def test_the_text_report_states_no_performance_figure(self):
        for name in self.results:
            text = report.render_text_report(self.results[name].payload)
            self.assertEqual(claims_in(text), [], name)

    # --- the shared wording rules, over every file ------------------------

    def _texts(self):
        """Return (where, text) for every file of the three runs and each text report.

        A file is read as it was written. A file of records is read a second
        time by its names and its words, so that a name such as
        "probability_percent" is two words and a denial in one field does not
        cover the next field.
        """

        from virusmapper.core import pdfcanvas

        found = []
        for name in self.results:
            directory = self.results[name].directory
            for entry in sorted(os.listdir(directory)):
                path = os.path.join(directory, entry)
                if not os.path.isfile(path):
                    continue
                if entry.endswith(".pdf"):
                    # The same reading as above: the words of every page, in order.
                    pages = pdfcanvas.text_of(path)
                    found.append((entry, " ".join(" ".join(page) for page in pages)))
                    continue
                text = self._read(path)
                found.append((entry, text))
                if entry.endswith(".json"):
                    found.append((entry + ", by name", wording.json_text(json.loads(text))))
                elif entry.endswith(".jsonl"):
                    records = [json.loads(line) for line in text.splitlines() if line.strip()]
                    found.append((entry + ", by name", wording.json_text(records)))
                elif entry.endswith(".tsv"):
                    # A sample with no hit leaves a table with no line.
                    header = next((line for line in text.splitlines()
                                   if not line.startswith("#")), "")
                    found.append((entry + ", column names", header.replace("_", " ")))
            found.append((name + ", text report",
                          report.render_text_report(self.results[name].payload)))
        self.assertGreaterEqual(len(found), 3 * 9)
        return found

    def test_no_name_or_column_of_an_output_file_makes_a_claim(self):
        """Check every output file, its names and its columns for a claim of performance."""

        for where, text in self._texts():
            self.assertEqual(claims_in(text), [], where)

    def test_no_output_file_says_what_the_tool_never_says(self):
        """Not infected, diagnosed, healthy, clean, free of virus, or confirmed as a result."""

        for where, text in self._texts():
            self.assertEqual(wording.not_neutral_in(text), [], where)

    def test_no_output_file_calls_the_score_a_probability(self):
        """Check every output file for wording that calls the score a probability."""

        for where, text in self._texts():
            self.assertEqual(wording.probability_wording_in(text), [], where)

    def test_no_label_drawn_in_the_pdf_gives_a_result_or_a_probability(self):
        """A label has no sentence around it, so each drawn string is read alone."""

        from virusmapper.core import pdfcanvas

        for name in self.results:
            (path,) = self._files(name, "_report.pdf")
            drawn = [text for page in pdfcanvas.text_of(path) for text in page]
            self.assertGreater(len(drawn), 20, name)
            self.assertEqual(wording.label_findings(drawn, wording.NOT_NEUTRAL_LABELS,
                                                    wording.ASKS), [], name)
            self.assertEqual(wording.label_findings(drawn, wording.PROBABILITY_LABELS), [], name)

    # --- neutral wording --------------------------------------------------

    def test_the_text_report_opens_with_the_scope_banner(self):
        for name in self.results:
            text = report.render_text_report(self.results[name].payload)
            head = " ".join(text.splitlines()[:6])
            self.assertIn("screening and triage tool, not a diagnostic", head)
            self.assertIn("EPPO PM 7/151", head)

    def test_the_text_report_makes_no_infection_claim(self):
        """Outside the notices that deny it, the report never says 'infect'.

        The constraint paragraphs legitimately contain the word, in sentences
        that say what a record does NOT mean. Everything else -- the table, the
        headings, the flag descriptions -- must not use it at all.
        """

        allowed = (
            constraints.banner().splitlines()
            + constraints.notice_lines()
        )
        for name in self.results:
            text = report.render_text_report(self.results[name].payload)
            body = [
                line for line in text.splitlines()
                if line.lstrip("! ").strip() not in {a.strip() for a in allowed}
            ]
            for line in body:
                lowered = line.lower()
                self.assertNotIn("infect", lowered, line)
                self.assertNotIn("diseas", lowered, line)
                self.assertNotIn("positive for", lowered, line)
                if "diagnos" in lowered:
                    self.assertIn("not a diagnosis", lowered, line)

    def test_the_table_does_not_call_the_reference_the_virus(self):
        text = report.render_text_report(self.results["demo_positive"].payload)
        self.assertIn("CLOSEST REFERENCE", text)
        self.assertNotIn(" VIRUS  ", text)
        self.assertIn("sequence similarity, not a diagnosis", text)

    # --- call, flags and identity are read together -----------------------

    def test_identity_is_on_the_same_row_as_the_call_and_confidence(self):
        text = report.render_text_report(self.results["demo_positive"].payload)
        header = next(line for line in text.splitlines() if "ACCESSION" in line)
        for column in ("CALL", "IDENT", "CONF"):
            self.assertIn(column, header)
        self.assertLess(header.index("CALL"), header.index("IDENT"))
        self.assertLess(header.index("IDENT"), header.index("CONF"))

    def test_divergent_scores_100_and_is_still_not_the_named_species(self):
        """The caveat the whole confidence wording exists for.

        `demo_divergent` is PVY simulated at 85 percent identity. Its
        read-distribution score is 100, and it is not PVY. If the report ever
        shows that 100 without the call, the identity and the demarcation line
        beside it, a reader will take it for the species.
        """

        record = self.results["demo_divergent"].payload["viruses"][0]
        self.assertEqual(record["confidence_percent"], 100.0)
        self.assertNotEqual(record["call"], "detected")
        self.assertLess(record["identity"]["mean_percent"], 90.0)
        self.assertTrue(record["identity"]["below_species_demarcation"])

        text = report.render_text_report(self.results["demo_divergent"].payload)
        lines = text.splitlines()
        row = next(i for i, line in enumerate(lines) if line.startswith("NC_001616.1"))
        self.assertIn("weak", lines[row])
        self.assertIn("86.", lines[row])
        self.assertIn("100.0", lines[row])
        # The very next line, not a footnote somewhere below.
        self.assertIn("NOT of Potato virus Y", lines[row + 1])
        self.assertIn("genus Potyvirus", lines[row + 1])

    def test_a_negative_result_is_not_presented_as_virus_free(self):
        text = report.render_text_report(self.results["demo_negative"].payload)
        self.assertIn("not evidence that the sample is free of viruses", text)
        self.assertIn("5 references searched", text)

    def test_every_record_requires_confirmation(self):
        for name in ("demo_positive", "demo_divergent"):
            for record in self.results[name].payload["viruses"]:
                self.assertIs(record["confirmation_required"], True)

    def test_the_report_names_the_class_of_catalogue_behind_it(self):
        text = report.render_text_report(self.results["demo_positive"].payload)
        self.assertIn("catalogue class: demo", text)
        # The note is wrapped, each line marked "!"; read it as one sentence.
        flat = " ".join(text.replace("!", " ").split())
        self.assertIn("Not a screening database", flat)


if __name__ == "__main__":
    unittest.main()
