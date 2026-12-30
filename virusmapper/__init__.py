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

#: The licence status, in the author's words. ``__license__`` above is what the
#: source has declared since 2020; no LICENSE file exists yet, because whose
#: name goes on the copyright line is still being confirmed. These two
#: sentences are drawn as the caution picture at the top of the README
#: (``images/licence-caution.svg``) and are what any other place offering this
#: code should show. Remove them, and the picture, when the file is added.
LICENCE_STATUS = "Licence: intended MIT, not yet granted."
LICENCE_NOTICE = "Until the file lands: read the code, try it, and do not redistribute it."
