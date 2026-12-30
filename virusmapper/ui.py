"""Tk interface: file selection, status, and the results gallery."""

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
    ttk,
)

from PIL import Image, ImageTk

from virusmapper.core import plots
from virusmapper.workflow import AnalysisWorkflow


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
    """Page through the coverage and summary images written for one sample."""

    def __init__(self, ui, image_paths):
        self.ui = ui
        self.image_paths = image_paths

    def show(self):
        self.top = Toplevel(self.ui.root)
        self.top.wait_visibility()
        self.top.geometry("900x540")
        self.top.title("VirusMAPPER - Results")
        self.top["bg"] = "#ccc2bd"
        self.top.resizable(False, False)
        self.ui.top_level = self.top

        self.images = []
        for path in self.image_paths:
            self.images.append(ImageTk.PhotoImage(Image.open(path)))
        self.stop_next = len(self.images)

        self.img_lbl = ttk.Label(self.top, image=self.images[0])
        self.img_lbl.place(x=0, y=0, width=900, height=540)
        self.ui.img_lbl = self.img_lbl

        self.btn_back = ttk.Button(self.top, text="<<", state="disabled")
        self.btn_back.place(x=360, y=510)
        self.btn_next = ttk.Button(
            self.top, text=">>", command=lambda: self._next(2)
        )
        self.btn_next.place(x=460, y=510)
        self.ui.btn7_r = self.btn_back
        self.ui.btn8_r = self.btn_next

    def _next(self, image_number):
        self.img_lbl.place_forget()
        self.img_lbl.config(image=self.images[image_number - 1])
        self.img_lbl.place(x=0, y=0, width=900, height=560)
        self.btn_back.config(command=lambda: self._back(image_number - 1))
        self.btn_next.config(command=lambda: self._next(image_number + 1))
        if image_number == self.stop_next:
            self.btn_next.config(state="disabled")
        if image_number != 1:
            self.btn_back.config(state="normal")
        if image_number == 1:
            self.btn_next.config(state="normal")

    def _back(self, image_number):
        self.img_lbl.place_forget()
        self.img_lbl.config(image=self.images[image_number - 1])
        self.img_lbl.place(x=0, y=0, width=900, height=560)
        self.btn_back.config(command=lambda: self._back(image_number - 1))
        self.btn_next.config(command=lambda: self._next(image_number + 1))
        if image_number == 1:
            self.btn_back.config(state="disabled")
        if image_number != self.stop_next:
            self.btn_next.config(state="normal")
        if image_number == self.stop_next:
            self.btn_back.config(state="normal")


class VirusMapperUI:
    """Home, RNA-seq aligner, and About tabs."""

    def __init__(self, root, config, state=None):
        style = ttk.Style()
        style.configure(".", font=("Book Antiqua", 11))
        self.root = root
        self.config = config
        self.state = state
        self.root.geometry("700x315")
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
        self.statusbar = ttk.Label(
            root,
            text="Welcome",
            relief=SUNKEN,
            borderwidth=1,
            anchor=CENTER,
        )
        self.statusbar.place(x=20, y=270, width=660)
        self.progress_pump = TkProgress(root, self.statusbar)
        self.workflow = AnalysisWorkflow(self, config)
        self._build_tabs()
        self._build_home()
        self._build_aligner()
        self._build_about()
        self.periodic_call()

    def periodic_call(self):
        """Drain the worker's queue. Only this thread touches a widget."""

        self.root.after(self.workflow.POLL_MS, self.periodic_call)
        for kind, payload in self.workflow.drain():
            if kind == "progress":
                self.progress_pump.status(str(payload))
            elif kind == "error":
                self._on_error(str(payload))
            elif kind == "done":
                self._on_done(payload)

    def _on_error(self, message):
        self._reenable()
        self.progress_pump.status("Run failed")
        tk.messagebox.showerror("VirusMAPPER", message[:1500])

    def _on_done(self, result):
        self._reenable()
        reported = [r for r in result.payload["viruses"] if r["call"] in ("detected", "weak")]
        if not reported:
            self.progress_pump.status("No virus cleared the reporting thresholds")
            tk.messagebox.showwarning(
                "Process finished",
                "No reference cleared the reporting thresholds.\n\n"
                "Results and the run manifest were written to:\n" + result.directory,
            )
            return
        images = plots.coverage_plots(result, result.directory)
        detected = sum(1 for r in reported if r["call"] == "detected")
        self.progress_pump.status(
            "%d detected, %d weak" % (detected, len(reported) - detected)
        )
        if images:
            self.enable_results(images)
        tk.messagebox.showinfo(
            title="Process finished",
            message=(
                "%d virus(es) reported.\n\nResults, the summary table and the run "
                "manifest were written to:\n%s\n\nHTS detection does not establish "
                "causality: confirm with an independent targeted assay."
                % (len(reported), result.directory)
            ),
        )

    def _reenable(self):
        if getattr(self, "progress", None) is not None:
            try:
                self.progress.stop()
                self.progress.place_forget()
            except tk.TclError:
                pass
        for widget in (self.btn_1, self.btn_2, self.btn_3,
                       self.radio_btn1, self.radio_btn2):
            try:
                widget.config(state=NORMAL)
            except tk.TclError:
                pass

    def enable_results(self, image_paths):
        gallery = ResultsGallery(self, image_paths)
        self.results_gallery = gallery
        self.btn_4.config(state=NORMAL, command=gallery.show)

    def _build_tabs(self):
        self.tab_control = ttk.Notebook(self.root)
        self.tab = ttk.Frame(self.tab_control)
        self.tab_1 = ttk.Frame(self.tab_control)
        self.tab_2 = ttk.Frame(self.tab_control)
        self.tab_control.add(self.tab, text="Home")
        self.tab_control.add(self.tab_1, text="RNA-seq aligner")
        self.tab_control.add(self.tab_2, text="About us")
        self.tab_control.place(
            x=20, y=20, width=660, height=210, bordermode=INSIDE
        )

    def _build_home(self):
        self.information2 = ttk.Label(
            self.tab,
            text="""\nVirusMAPPER is able to align reads to a database with genomes of reference.\n\n The result obtained includes a fasta file \
with the generated scaffolds, coverage images for the \n mapped references, non-redundant sequence file and a summary of what was found.\
    \n\n If you have any trouble please feel free to contact us.""",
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
        self.information.place(x=10, y=10)

        self.radio_btn1 = ttk.Radiobutton(
            self.tab_1,
            text="Single reads",
            variable=self.read_count,
            value=1,
            command=lambda: self.select_layout(self.read_count.get()),
        )
        self.radio_btn1.place(x=130, y=60)

        self.btn_1 = ttk.Button(
            self.tab_1,
            text="Open file 1",
            state="disabled",
            command=self.open_query,
        )
        self.btn_1.place(x=310, y=60)

        self.lbl1 = ttk.Label(self.tab_1, text="No file selected")
        self.lbl1.place(x=425, y=60)

        self.radio_btn2 = ttk.Radiobutton(
            self.tab_1,
            text="Paired-end reads",
            variable=self.read_count,
            value=2,
            command=lambda: self.select_layout(self.read_count.get()),
        )
        self.radio_btn2.place(x=130, y=90)

        self.btn_2 = ttk.Button(
            self.tab_1,
            text="Open file 2",
            state="disabled",
            command=self.open_mate,
        )
        self.btn_2.place(x=310, y=90)

        self.lbl2 = ttk.Label(self.tab_1, text="No file selected")
        self.lbl2.place(x=425, y=90)

        self.btn_3 = ttk.Button(
            self.tab_1,
            text="Process",
            state="disabled",
            command=self.process,
        )
        self.btn_3.place(x=210, y=140)

        self.btn_4 = ttk.Button(self.tab_1, text="Results", state="disabled")
        self.btn_4.place(x=350, y=140)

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

    def select_layout(self, value):
        self.value = value
        if value == 1:
            self.btn_1.config(state="normal")
            self.btn_2.config(state="disabled")
        if value == 2:
            self.btn_1.config(state="normal")
            self.btn_2.config(state="normal")

    def open_query(self):
        filename = filedialog.askopenfilename(
            title="Select a file",
            filetypes=[("fastq files", "*.fastq *.fastq.gz *.fq")],
        )
        self.route_file1 = filename
        self.name_file1 = _basename(filename)
        self.lbl1.config(text=self.name_file1)
        self.btn_3.config(state=NORMAL)

    def open_mate(self):
        filename = filedialog.askopenfilename(
            title="Select a file",
            filetypes=[("fastq files", "*.fastq *.fastq.gz *.fq")],
        )
        self.route_file2 = filename
        self.name_file2 = _basename(filename)
        self.lbl2.config(text=self.name_file2)

    def process(self):
        if len(self.lbl1.cget("text")) == 0:
            tk.messagebox.showerror("Error", "No files")
            return
        if self.route_file2 == "" and self.value == 2:
            tk.messagebox.showerror("Error", "Select both files")
            return

        self.progress = ttk.Progressbar(self.root, mode="indeterminate")
        self.progress.place(x=20, y=240, width=660)
        self.progress.start()
        self.btn_1.config(state=DISABLED)
        self.btn_2.config(state=DISABLED)
        self.btn_3.config(state=DISABLED)
        self.radio_btn1.config(state=DISABLED)
        self.radio_btn2.config(state=DISABLED)
        mate = self.route_file2 if self.value == 2 else None
        if not self.workflow.start(self.route_file1, mate):
            self._reenable()


def _basename(filename):
    return os.path.basename(filename)
