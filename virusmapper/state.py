"""Mutable flags shared by alignment, assembly, and the results window."""

import time


class PipelineState:
    """Run flags that used to be module-level globals.

    ``ver`` tracks Magic-BLAST (1 running, 3 finished, 4 reported).
    ``flag_sam_proc`` stops the SAM step from starting twice.
    ``pros`` is 3 once scaffold reporting has finished.
    """

    def __init__(self, started_at=None):
        self.flag_sam_proc = 0
        self.check_mb_proc = 0
        self.pros = 0
        self.ver = 0
        self.list_of_images = []
        self.checker_time = []
        self.start_time = time.time() if started_at is None else started_at
        self.name_main = ""
        self.path_to_sr = ""
        self.magicblast_process = None
