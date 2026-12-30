"""Coverage figures for the desktop gallery.

matplotlib and seaborn are optional: the command line works without them, so
the import is deferred and a missing dependency returns no images rather than
failing the run.
"""

import os


def available():
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        return False
    return True


def coverage_plots(result, directory):
    """One PNG per reported reference. Returns the paths written."""

    if not available():
        return []

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    written = []
    os.makedirs(directory, exist_ok=True)
    for record in result.payload["viruses"]:
        depth = result.depth.get(record["reference"])
        if not depth:
            continue
        figure, axis = plt.subplots(figsize=(9, 2))
        positions = range(1, len(depth) + 1)
        axis.fill_between(positions, depth, step="mid")
        axis.plot(positions, depth, linewidth=0.8)
        axis.set_xlabel("Genome position (nt)")
        axis.set_ylabel("Reads")
        axis.set_title("%s [%s] - %s, confidence %.1f%%" % (
            record["taxonomy"]["name"], record["reference"],
            record["call"], record["confidence_percent"],
        ))
        axis.set_xlim(1, max(2, len(depth)))
        figure.tight_layout()
        path = os.path.join(directory, "%s_coverage.png" % record["reference"].replace("|", "_"))
        figure.savefig(path, dpi=110)
        plt.close(figure)
        written.append(path)
    return written
