#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Launch VirusMAPPER.

The pipeline classes live in the ``virusmapper`` package (I/O, alignment,
assembly, reporting, and the interface). This module stays the command
documented in the README:

    python VirusMAPPER.py
"""

__author__ = "Ary Rivillas"
__copyright__ = (
    "Copyright 2020, Biotecnologia Microbiana Research Group, "
    "Universidad Nacional de Colombia - Sede Medellín"
)
__credits__ = [
    "Pablo Gutierrez",
    "Mauricio Marin",
    "Yuliana Gallo",
    "Daniel Tejada",
    "Andrea Restrepo",
    "Susana Giraldo",
]
__license__ = "MIT"
__version__ = "1.0"
__maintainer__ = "Ary Rivillas"
__email__ = "amrivillast@unal.edu.co"
__status__ = "Development"
__date__ = "2020/06/19"

from virusmapper.app import main

if __name__ == "__main__":
    main()
