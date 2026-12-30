"""Illumina-like paired-end read simulator.

This is ARYrt/Reads-Simulator, folded in so that the bundled test files can be
regenerated from the reference genomes rather than shipped as opaque blobs.
It is stdlib only and seeded, so a given seed gives byte-identical FASTQ.

Simulated reads are not evidence of sensitivity or specificity on real
material. They exercise the pipeline and pin the coordinate arithmetic.
"""

from virusmapper.simulate.config import SimulationConfig
from virusmapper.simulate.simulator import ReadSimulator

__all__ = ["SimulationConfig", "ReadSimulator"]
