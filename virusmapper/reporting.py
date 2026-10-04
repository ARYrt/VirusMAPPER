"""Coverage figures, the summary table image, and scaffold output files."""

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from matplotlib.table import table as matplotlib_table


class CoveragePlotter:
    """Save the per-reference coverage line and remember it for the gallery."""

    def __init__(self, state):
        self.state = state

    def save(self, frame, title, image_path, y_max):
        sns.relplot(
            x="Genome position (nt)",
            y="No. of reads",
            data=frame,
            kind="line",
            height=2,
            aspect=4.5,
            linewidth=1,
        )
        plt.title(title)
        plt.tight_layout()
        plt.ylim(0, y_max)
        plt.fill_between(frame["Genome position (nt)"], frame["No. of reads"])
        plt.savefig(image_path)
        self.state.list_of_images.append(image_path)
        plt.clf()
        plt.cla()
        plt.close()


class SummaryTableImage:
    """Render ``*_summary.tsv`` as the last picture in the results gallery."""

    def __init__(self, state):
        self.state = state

    def save(self, summary_path, image_path):
        data = pd.read_csv(
            summary_path,
            delimiter="\t",
            names=[
                "Name [ID]",
                "ID length",
                "Scaffold length(coverage)",
                "Avg. Identity",
                "Associate reads",
            ],
        )
        data.sort_values(by=["Associate reads"], inplace=True, ascending=False)
        _figure, axis = plt.subplots(figsize=(9, 2))
        axis.xaxis.set_visible(False)
        axis.yaxis.set_visible(False)
        axis.set_frame_on(False)
        data = data.reset_index(drop=True)
        # Blank row labels match the historical pandas.plotting.table call.
        # Pandas 3 passes rowLabels twice and rejects that call.
        rendered = matplotlib_table(
            axis,
            cellText=data.values,
            rowLabels=[""] * data.shape[0],
            colLabels=list(data.columns),
            loc="center",
            cellLoc="center",
            rowLoc="center",
        )
        rendered.auto_set_font_size(False)
        rendered.auto_set_column_width(col=list(range(len(data.columns))))
        rendered.set_fontsize(8)
        rendered.scale(1, 1)
        plt.savefig(image_path)
        self.state.list_of_images.append(image_path)
        plt.clf()
        plt.cla()
        plt.close()


class ScaffoldReportWriter:
    """Append one consensus scaffold to the FASTA and the summary TSV."""

    def append(
        self,
        fasta_path,
        summary_path,
        catalog,
        accession,
        phred_average,
        sequence,
        metrics,
        read_count,
        coverage_limit_percent,
    ):
        title = catalog.description.get(accession) + " [" + accession + "]"
        with open(fasta_path, "a+") as fasta_file:
            print(
                title
                + " scaffold, has a coverage greater than "
                + str(coverage_limit_percent)
                + " percent, based on the reference\n"
            )
            print(
                ">"
                + str(accession)
                + "\t"
                + str(catalog.description.get(accession))
                + "\t"
                + "Segment: "
                + str(catalog.segment.get(accession))
                + "\t"
                + "Length: "
                + str(catalog.length.get(accession))
                + "\t"
                + "#Reads: "
                + str(read_count)
                + "\t"
                + "Phred: "
                + str(phred_average)
                + "\t"
                + "Scaffold length(Coverage): "
                + str(metrics["length"])
                + "("
                + str(metrics["coverage"])
                + "%)"
                + "\t"
                + "Avg. Identity: "
                + str(metrics["identity"])
                + "%"
                + "\t"
                + "Family: "
                + str(catalog.family.get(accession))
                + "\t"
                + "Genus: "
                + str(catalog.genus.get(accession))
                + "\t"
                + "Host: "
                + str(catalog.host.get(accession))
                + "\t"
                + "Country: "
                + str(catalog.country.get(accession))
                + "\t"
                + "Pubmed: "
                + str(catalog.pubmed.get(accession)),
                file=fasta_file,
            )
            print(str(sequence) + "\n", file=fasta_file)

        summary_row = (
            str(title)
            + "\t"
            + str(catalog.length.get(accession))
            + "\t"
            + str(metrics["length"])
            + " ("
            + str(metrics["coverage"])
            + "%)"
            + "\t"
            + str(metrics["identity"])
            + "%"
            + "\t"
            + str(read_count)
        )
        with open(summary_path, "a+") as summary_file:
            print(summary_row, file=summary_file)


def sample_output_paths(config, state):
    """Consensus FASTA and summary TSV for the sample being processed."""

    consensus = config.under_results(
        state.path_to_sr, state.name_main + "_mapping_assembly.fasta"
    )
    summary = config.under_results(
        state.path_to_sr, state.name_main + "_summary.tsv"
    )
    return consensus, summary
