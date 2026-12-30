"""VirusMAPPER 2.0: reference-guided detection of plant viruses in sequencing reads.

The command line in :mod:`virusmapper.cli` is the native interface; the desktop
window in :mod:`virusmapper.gui` is an optional front end over the same engine.
Both drive :func:`virusmapper.core.pipeline.run`, which imports no UI toolkit.

The start files at the top of the folder open the window, and so does
``python -m virusmapper gui``. The thesis version's single file,
``VirusMAPPER.py``, is kept unchanged on the branch ``thesis-v1.0``.
"""

__author__ = "Ary Rivillas-Torres"
__copyright__ = (
    "Copyright 2020, Biotecnologia Microbiana Research Group, "
    "Universidad Nacional de Colombia - Sede Medellín"
)
__license__ = "MIT"
__version__ = "2.0.0"
__maintainer__ = "Ary Rivillas-Torres"
__email__ = "amrivillast@unal.edu.co"
__status__ = "Development"

#: The name, wherever it stands as a title or a label: the head of a report, the
#: title of the window, the title of a page. The thesis version of 2020 is
#: "VirusMAPPER"; this rework is "VirusMAPPER 2.0". Inside a sentence the plain
#: name is used. The command, the package, the repository, and every folder and
#: file keep the name ``virusmapper`` / ``VirusMAPPER``, so that no link and no
#: command changes.
DISPLAY_NAME = "VirusMAPPER 2.0"

#: The licence, as a short line and one sentence, for any place that shows it;
#: the window's About page reads these two. ``__license__`` above is what the
#: source has declared since 2020. The LICENSE file at the top of the
#: repository, added on 30 December 2026, is the licence itself, and NOTICE
#: says where each part of the code comes from.
LICENCE_STATUS = "Licence: MIT."
LICENCE_NOTICE = "Free to use, change and share. Keep the LICENSE file with every copy."
