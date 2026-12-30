"""VirusMAPPER: reference-guided detection of plant viruses in sequencing reads.

The command line in :mod:`virusmapper.cli` is the native interface; the desktop
window in :mod:`virusmapper.gui` is an optional front end over the same engine.
Both drive :func:`virusmapper.core.pipeline.run`, which imports no UI toolkit.

``python VirusMAPPER.py`` still opens the window, as the thesis version did.
"""

__author__ = "Ary Rivillas"
__copyright__ = (
    "Copyright 2020, Biotecnologia Microbiana Research Group, "
    "Universidad Nacional de Colombia - Sede Medellín"
)
__license__ = "MIT"
__version__ = "2.0.0.dev0"
__maintainer__ = "Ary Rivillas"
__email__ = "amrivillast@unal.edu.co"
__status__ = "Development"
