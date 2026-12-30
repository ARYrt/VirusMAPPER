"""Tk interface: choose a database and reads, run, read the report.

The window is an optional front end over the same engine as the command line.
It shows the same text report the command line prints, word for word, because
a second summary written for the window is a second place for the wording to
drift -- and the first one did: it reported "1 virus(es)" for a sample below
the species demarcation and showed neither the identity nor the flag.

Only tkinter is needed. Coverage figures appear when matplotlib is installed
and are skipped when it is not.
"""

import os
import tkinter as tk
from tkinter import (
    CENTER,
    DISABLED,
    INSIDE,
    NORMAL,
    SUNKEN,
    Toplevel,
    filedialog,
    messagebox,
    ttk,
)

from virusmapper.core import constraints, plots, report
from virusmapper.workflow import AnalysisWorkflow

#: The short form of the constraints, shown on the window at all times.
NOTICE = (
    "Screening and triage, not a diagnostic. A reported record means reads "
    "aligned to that reference, not that a plant is infected. Confirm every "
    "record with an independent targeted assay (EPPO PM 7/151)."
)


class TkProgress:
    """Status-bar updates.

    The legacy ``pump()`` called ``root.update()`` -- once per input line, from
    inside the Tk callback that was also doing the work. It is gone: the engine
    now runs on a worker thread and never touches a widget.
    """

    def __init__(self, root, statusbar):
        self.root = root
        self.statusbar = statusbar

    def status(self, text):
        self.statusbar.config(text=text)


class ResultsGallery:
    """Page through the coverage figures written for one run."""

    def __init__(self, ui, image_paths):
        self.ui = ui
        self.image_paths = list(image_paths)
        self.index = 0

    def show(self):
        self.top = Toplevel(self.ui.root)
        self.top.title("VirusMAPPER - Coverage")
        self.top["bg"] = "#ccc2bd"
        self.ui.top_level = self.top

        # Tk reads PNG itself, so Pillow is not needed for this.
        self.images = [tk.PhotoImage(file=path) for path in self.image_paths]
        self.img_lbl = ttk.Label(self.top, image=self.images[0])
        self.img_lbl.pack(padx=6, pady=6)
        self.ui.img_lbl = self.img_lbl

        bar = ttk.Frame(self.top)
        bar.pack(pady=(0, 8))
        self.btn_back = ttk.Button(bar, text="<<", command=lambda: self._go(-1))
        self.btn_back.pack(side="left", padx=4)
        self.position = ttk.Label(bar, text="")
        self.position.pack(side="left", padx=8)
        self.btn_next = ttk.Button(bar, text=">>", command=lambda: self._go(1))
        self.btn_next.pack(side="left", padx=4)
        self.ui.btn7_r = self.btn_back
        self.ui.btn8_r = self.btn_next
        self._go(0)

    def _go(self, step):
        self.index = max(0, min(len(self.images) - 1, self.index + step))
        self.img_lbl.config(image=self.images[self.index])
        self.position.config(text="%d of %d" % (self.index + 1, len(self.images)))
        self.btn_back.config(state=NORMAL if self.index > 0 else DISABLED)
        self.btn_next.config(
            state=NORMAL if self.index < len(self.images) - 1 else DISABLED)


class ReportWindow:
    """The text report, exactly as the command line prints it."""

    def __init__(self, ui, result, image_paths):
        self.ui = ui
        self.result = result
        self.image_paths = image_paths
        self.text = report.render_text_report(result.payload)

    def show(self):
        self.top = Toplevel(self.ui.root)
        self.top.title("VirusMAPPER - Report")
        self.top.geometry("1000x600")

        bar = ttk.Frame(self.top)
        bar.pack(side="bottom", fill="x", padx=8, pady=6)
        ttk.Label(
            bar, text="Results, the summary table and the run manifest are in: %s"
            % self.result.directory,
        ).pack(side="left")
        ttk.Button(bar, text="Close", command=self.top.destroy).pack(side="right")
        self.btn_plots = ttk.Button(
            bar, text="Coverage plots",
            state=NORMAL if self.image_paths else DISABLED,
            command=lambda: ResultsGallery(self.ui, self.image_paths).show(),
        )
        self.btn_plots.pack(side="right", padx=6)

        frame = ttk.Frame(self.top)
        frame.pack(side="top", fill="both", expand=True, padx=8, pady=(8, 0))
        vertical = ttk.Scrollbar(frame, orient="vertical")
        horizontal = ttk.Scrollbar(frame, orient="horizontal")
        self.widget = tk.Text(
            frame, wrap="none", font="TkFixedFont",
            yscrollcommand=vertical.set, xscrollcommand=horizontal.set,
        )
        vertical.config(command=self.widget.yview)
        horizontal.config(command=self.widget.xview)
        vertical.pack(side="right", fill="y")
        horizontal.pack(side="bottom", fill="x")
        self.widget.pack(side="left", fill="both", expand=True)
        self.widget.insert("1.0", self.text)
        # Read-only, but still selectable so a result can be copied out.
        self.widget.config(state=DISABLED)


class VirusMapperUI:
    """Home, RNA-seq aligner, and About tabs."""

    def __init__(self, root, config, state=None):
        style = ttk.Style()
        style.configure(".", font=("Book Antiqua", 11))
        style.configure("Notice.TLabel", font=("Book Antiqua", 9))
        self.root = root
        self.config = config
        self.state = state
        self.root.geometry("700x400")
        self.root.title("VirusMAPPER")
        self.root["bg"] = "#ccc2bd"
        self.root.resizable(False, False)
        try:
            self.root.iconbitmap(config.icon)
        except tk.TclError:
            # Windows uses the .ico in Databases/. Other Tk builds reject that
            # bitmap; the window still opens with the same controls.
            pass
        self.value = 0
        self.name_file1 = ""
        self.name_file2 = ""
        self.route_file1 = ""
        self.route_file2 = ""
        self.name_main = ""
        self.path_to_sr = ""
        self.report_window = None
        # Two lines high and wrapped: the status line carries the caveats
        # beside the calls, and a caveat cut off at the edge is a caveat hidden.
        self.statusbar = ttk.Label(
            root,
            text="Welcome",
            relief=SUNKEN,
            borderwidth=1,
            anchor=CENTER,
            justify="center",
            style="Notice.TLabel",
            wraplength=650,
        )
        self.statusbar.place(x=20, y=350, width=660, height=40)
        self.progress_pump = TkProgress(root, self.statusbar)
        self.workflow = AnalysisWorkflow(self, config)
        self._build_tabs()
        self._build_home()
        self._build_aligner()
        self._build_about()
        self._show_database()
        self.periodic_call()

    def periodic_call(self):
        """Drain the worker's queue. Only this thread touches a widget."""

        self._poll = self.root.after(self.workflow.POLL_MS, self.periodic_call)
        for kind, payload in self.workflow.drain():
            if kind == "progress":
                self.progress_pump.status(str(payload))
            elif kind == "error":
                self._on_error(str(payload))
            elif kind == "done":
                self._on_done(payload)

    def stop(self):
        """Cancel the timer, so the window can be destroyed cleanly."""

        try:
            self.root.after_cancel(self._poll)
        except (AttributeError, tk.TclError):
            pass

    def _on_error(self, message):
        self._reenable()
        self.progress_pump.status("Run failed")
        messagebox.showerror("VirusMAPPER", message[:1500])

    def _on_done(self, result):
        """Show the report the command line would have printed.

        The status bar carries the calls and the caveats together, and the
        report window carries everything else: the constraints, the database
        and its class, each record with its call, identity and score on one
        row, the note under any record below the species demarcation, and the
        QC flags. Nothing is summarised a second way here.
        """

        self._reenable()
        self.progress_pump.status(report.status_line(result.payload))
        images = plots.coverage_plots(result, result.directory)
        self.report_window = ReportWindow(self, result, images)
        self.btn_4.config(state=NORMAL, command=self.report_window.show)
        self.report_window.show()

    def _reenable(self):
        if getattr(self, "progress", None) is not None:
            try:
                self.progress.stop()
                self.progress.place_forget()
            except tk.TclError:
                pass
        for widget in (self.btn_1, self.btn_2, self.btn_3, self.btn_db,
                       self.radio_btn1, self.radio_btn2):
            try:
                widget.config(state=NORMAL)
            except tk.TclError:
                pass
        self.select_layout(self.value)

    def _build_tabs(self):
        self.tab_control = ttk.Notebook(self.root)
        self.tab = ttk.Frame(self.tab_control)
        self.tab_1 = ttk.Frame(self.tab_control)
        self.tab_2 = ttk.Frame(self.tab_control)
        self.tab_control.add(self.tab, text="Home")
        self.tab_control.add(self.tab_1, text="RNA-seq aligner")
        self.tab_control.add(self.tab_2, text="About us")
        self.tab_control.place(
            x=20, y=20, width=660, height=295, bordermode=INSIDE
        )

    def _build_home(self):
        self.information2 = ttk.Label(
            self.tab,
            wraplength=630,
            justify="left",
            text=(
                "VirusMAPPER aligns sequencing reads to a reference catalogue you "
                "choose, and reports which references the reads align to, how much "
                "of each is covered, at what identity, and a consensus sequence.\n\n"
                + constraints.SCOPE + " " + constraints.CONFIRMATION + "\n\n"
                "The result includes a text report, a summary table, a consensus "
                "FASTA, coverage figures and a run manifest recording the database "
                "and every threshold.\n\n"
                "The command line is the full interface: virusmapper run --help"
            ),
        )
        self.information2.place(x=10, y=10)

    def _build_aligner(self):
        self.read_count = tk.IntVar()
        self.read_count.set("0")

        self.information = ttk.Label(
            self.tab_1,
            text="""This program support single or paired-end reads from Illumina\
 sequencing technology \nin FASTQ format (or fastq.gz):""",
        )
        self.information.place(x=10, y=8)

        # The database is part of the result, so it is on the window before a
        # run and not buried in a settings file.
        self.lbl_db_title = ttk.Label(self.tab_1, text="Database:")
        self.lbl_db_title.place(x=10, y=58)
        self.lbl_db = ttk.Label(self.tab_1, text="none chosen")
        self.lbl_db.place(x=90, y=58, width=445)
        self.btn_db = ttk.Button(self.tab_1, text="Choose...", command=self.choose_database)
        self.btn_db.place(x=545, y=54)
        self.lbl_db_note = ttk.Label(
            self.tab_1, text="", style="Notice.TLabel", wraplength=540, justify="left")
        self.lbl_db_note.place(x=90, y=82)

        self.radio_btn1 = ttk.Radiobutton(
            self.tab_1,
            text="Single reads",
            variable=self.read_count,
            value=1,
            command=lambda: self.select_layout(self.read_count.get()),
        )
        self.radio_btn1.place(x=130, y=120)

        self.btn_1 = ttk.Button(
            self.tab_1,
            text="Open file 1",
            state="disabled",
            command=self.open_query,
        )
        self.btn_1.place(x=310, y=120)

        self.lbl1 = ttk.Label(self.tab_1, text="No file selected")
        self.lbl1.place(x=425, y=120)

        self.radio_btn2 = ttk.Radiobutton(
            self.tab_1,
            text="Paired-end reads",
            variable=self.read_count,
            value=2,
            command=lambda: self.select_layout(self.read_count.get()),
        )
        self.radio_btn2.place(x=130, y=150)

        self.btn_2 = ttk.Button(
            self.tab_1,
            text="Open file 2",
            state="disabled",
            command=self.open_mate,
        )
        self.btn_2.place(x=310, y=150)

        self.lbl2 = ttk.Label(self.tab_1, text="No file selected")
        self.lbl2.place(x=425, y=150)

        self.btn_3 = ttk.Button(
            self.tab_1,
            text="Process",
            state="disabled",
            command=self.process,
        )
        self.btn_3.place(x=210, y=188)

        self.btn_4 = ttk.Button(self.tab_1, text="Results", state="disabled")
        self.btn_4.place(x=350, y=188)

        self.lbl_notice = ttk.Label(
            self.tab_1, text=NOTICE, style="Notice.TLabel", wraplength=630,
            justify="left")
        self.lbl_notice.place(x=10, y=224)

    def _build_about(self):
        self.about = ttk.Label(
            self.tab_2,
            text="""Written by Ary Rivillas [amrivillast@unal.edu.co] [github.com/ARYrt]
Biotecnologia Microbiana Research Group (COL0001119)
Universidad Nacional de Colombia - Sede Medellín

                                                                                               Financed by
Secretaria de Agricultura y Desarrollo Rural de Antioquia. MinCiencias. CES and Universidad Nacional de Colombia
Sede Medellín. Convenio No. 4600007658-779. Project: "Desarrollo de una plataforma molecular y bioinformática para
el diagnóstico de virus en cultivos y material de siembra de papa (Solanum tuberosum y S. phureja) en Antioquia"
(Código 1101-805-62787).""",
            font=("Book Antiqua", 9),
        )
        self.about.place(x=10, y=10)

    def _show_database(self):
        """Put the chosen database, its size and its class on the window."""

        choice = self.config.choice
        if choice is None:
            self.lbl_db.config(text="none chosen")
            self.lbl_db_note.config(
                text="Choose a catalogue folder. To make one: virusmapper db build")
            return
        self.lbl_db.config(text=choice.label())
        self.lbl_db_note.config(text=choice.warning() or choice.path)

    def choose_database(self):
        folder = filedialog.askdirectory(
            title="Select a catalogue folder (the one holding catalogue.json)",
            mustexist=True,
        )
        if not folder:
            return
        try:
            self.config.choose(folder)
        except (OSError, ValueError, KeyError) as error:
            messagebox.showerror("VirusMAPPER", str(error)[:1500])
            return
        self._show_database()

    def select_layout(self, value):
        self.value = value
        if value == 1:
            self.btn_1.config(state="normal")
            self.btn_2.config(state="disabled")
        elif value == 2:
            self.btn_1.config(state="normal")
            self.btn_2.config(state="normal")
        else:
            self.btn_1.config(state="disabled")
            self.btn_2.config(state="disabled")
        self.btn_3.config(state=NORMAL if self.route_file1 else DISABLED)

    def open_query(self):
        filename = filedialog.askopenfilename(
            title="Select a file",
            filetypes=[("fastq files", "*.fastq *.fastq.gz *.fq *.fq.gz")],
        )
        if not filename:
            return
        self.route_file1 = filename
        self.name_file1 = _basename(filename)
        self.lbl1.config(text=self.name_file1)
        self.btn_3.config(state=NORMAL)

    def open_mate(self):
        filename = filedialog.askopenfilename(
            title="Select a file",
            filetypes=[("fastq files", "*.fastq *.fastq.gz *.fq *.fq.gz")],
        )
        if not filename:
            return
        self.route_file2 = filename
        self.name_file2 = _basename(filename)
        self.lbl2.config(text=self.name_file2)

    def process(self):
        if not self.route_file1:
            messagebox.showerror("Error", "No files")
            return
        if self.route_file2 == "" and self.value == 2:
            messagebox.showerror("Error", "Select both files")
            return
        if self.config.choice is None:
            messagebox.showerror(
                "VirusMAPPER",
                "Choose a reference database first, with the 'Choose...' button "
                "beside 'Database'.")
            return

        self.progress = ttk.Progressbar(self.root, mode="indeterminate")
        self.progress.place(x=20, y=322, width=660)
        self.progress.start()
        for widget in (self.btn_1, self.btn_2, self.btn_3, self.btn_db,
                       self.radio_btn1, self.radio_btn2):
            widget.config(state=DISABLED)
        mate = self.route_file2 if self.value == 2 else None
        if not self.workflow.start(self.route_file1, mate):
            self._reenable()


def _basename(filename):
    return os.path.basename(filename)
