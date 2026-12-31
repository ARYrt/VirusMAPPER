"""Put the page in a window, using the best one this computer already has.

1. pywebview, when installed: a native window over the system's own web view.
2. Edge or Chrome in app mode: a plain window with no tabs or address bar.
3. A tab in the default browser.

All three show the same page. Only the first can open the system's own file
dialog; the other two use the picker built into the page.
"""

import os
import subprocess
import sys
import threading
import time
import webbrowser

from virusmapper import DISPLAY_NAME
from virusmapper.core import paths, tools
from virusmapper.gui import desktop
from virusmapper.gui.server import Application, Server

TITLE = DISPLAY_NAME
SIZE = (1200, 820)
MINIMUM = (900, 640)
#: A reload says goodbye too, then comes straight back.
GRACE_SECONDS = 6
#: Between Quit and the end, so that the page gets its answer.
GOODBYE_SECONDS = 0.3

FILTERS = {
    "reads": ("Sequencing reads (*.fastq;*.fq;*.fastq.gz;*.fq.gz;*.gz)", "All files (*.*)"),
    "sequences": ("GenBank and FASTA files (*.gb;*.gbk;*.gbff;*.genbank;*.fasta;*.fa;*.fna)",
                  "All files (*.*)"),
    "database": ("Databases (*.json;*.tsv;*.nin;*.nal)", "All files (*.*)"),
    "host": ("BLAST databases (*.nin;*.nal)", "All files (*.*)"),
    "table": ("Tables (*.csv;*.tsv;*.txt)", "All files (*.*)"),
}


def _say(text):
    """Write a line in the terminal, if there is one."""

    # A windowed bundle on Windows has no console, and sys.stderr is None.
    if sys.stderr is not None:
        sys.stderr.write(text + "\n")
        sys.stderr.flush()


def open_window(mode="auto", port=0):
    """Open the window and stay until it is closed."""

    application = Application()
    server = Server(application, port=port).start()
    try:
        if mode == "serve":
            _say("VirusMAPPER is at %s\nPress Ctrl+C to stop it." % server.url)
            # In short waits, because Windows hears Ctrl+C only between them.
            while not application.quitting.wait(1):
                pass
            return 0
        if mode != "browser" and (_native(application, server.url)
                                  or _app_mode(application, server.url)):
            return 0
        if mode == "window":
            _say("Not done. No window could be opened.\nWhat to do: %s"
                 % tools.as_typed_here("run `virusmapper gui --mode browser`."))
            return 1
        _browser_tab(application, server.url)
    except KeyboardInterrupt:
        pass
    finally:
        application.runner.stop()
        _wait_for_stop(application)
        server.shutdown()
    return 0


def _wait_for_stop(application, seconds=5):
    """Give a running search time to be killed, so none outlives the window."""

    deadline = time.monotonic() + seconds
    while application.runner.busy and time.monotonic() < deadline:
        time.sleep(0.05)


def _native(application, url):
    """Show the page in a window of its own, if pywebview is installed."""

    try:
        import webview
    except ImportError:
        return False

    try:
        window = webview.create_window(
            TITLE, url, width=SIZE[0], height=SIZE[1], min_size=MINIMUM,
            background_color="#151A25", text_select=True)
        application.dialogs = _dialogs(webview, window)
        _ask_before_closing(application, window)
        desktop.own_taskbar_button()
        _keep_icon(os.getpid())
        webview.start()
        return True
    except Exception as error:  # a missing system web view is not fatal
        application.dialogs = None
        _say("the native window is not available (%s); using a browser window" % error)
        return False


def _ask_before_closing(application, window):
    """Let Quit close the window, and hold the X back while a job is running."""

    def closing():
        """Allow the window to close, or show the question on the page instead."""

        if application.quitting.is_set() or not application.runner.busy:
            return True
        # Asked from another thread: the window waits for this answer first.
        threading.Thread(target=window.evaluate_js, args=("askToQuit()",), daemon=True).start()
        return False

    def quit_pressed():
        """Close the window once Quit was confirmed on the page."""

        application.quitting.wait()
        time.sleep(GOODBYE_SECONDS)
        window.destroy()

    window.events.closing += closing
    threading.Thread(target=quit_pressed, daemon=True).start()


def _dialogs(webview, window):
    """The system's own dialogs for choosing files and folders."""

    kinds = getattr(webview, "FileDialog", None)
    folder = kinds.FOLDER if kinds else webview.FOLDER_DIALOG
    single = kinds.OPEN if kinds else webview.OPEN_DIALOG

    def show(kind, _title):
        """Ask for files or a folder, and return the paths chosen."""

        if kind == "folder":
            chosen = window.create_file_dialog(folder)
        else:
            chosen = window.create_file_dialog(
                single, allow_multiple=kind == "sequences",
                file_types=FILTERS.get(kind, ("All files (*.*)",)))
        if not chosen:
            return []
        return [chosen] if isinstance(chosen, str) else list(chosen)

    return show


def _app_mode(application, url):
    """Show the page in Edge or Chrome without tabs, as if it were a program."""

    browser = desktop.app_browser()
    if browser is None:
        return False
    # Its own profile, so the process lives exactly as long as the window and
    # the user's own tabs and extensions are left out of it.
    profile = os.path.join(paths.data_home(), "window")
    started = time.monotonic()
    try:
        process = subprocess.Popen(
            [browser, "--app=" + url, "--user-data-dir=" + profile, "--no-first-run",
             "--no-default-browser-check", "--disable-background-networking",
             "--disable-component-update", "--disable-sync", "--force-dark-mode",
             "--window-size=%d,%d" % SIZE],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except OSError:
        return False
    _keep_icon(process.pid)
    status = _until_it_ends(application, process)
    if application.quitting.is_set() or time.monotonic() - started > 3:
        return True
    if status != 0:
        return False
    # It handed the page to a window that was already open, and left.
    _until_the_page_leaves(application)
    return True


def _keep_icon(pid):
    """Put VirusMAPPER's icon on the window, beside the rest of the work."""

    threading.Thread(target=desktop.keep_icon, args=(pid,), daemon=True).start()


def _until_it_ends(application, process):
    """Wait for the window's own browser, and close it after Quit."""

    try:
        while process.poll() is None:
            if application.quitting.wait(0.2):
                # The page closes itself. This is for a browser that did not let it.
                try:
                    process.wait(3)
                except subprocess.TimeoutExpired:
                    process.terminate()
                break
    except BaseException:
        process.kill()
        raise
    return process.poll()


def _browser_tab(application, url):
    """Show the page in the usual browser."""

    _say("VirusMAPPER is open in your browser. To end it, press Quit on the page, close\n"
         "the tab, or press Ctrl+C.\n"
         "If nothing opened, go to %s" % url)
    webbrowser.open(url)
    _until_the_page_leaves(application)


def _until_the_page_leaves(application):
    """Wait until the page is closed."""

    while not application.quitting.wait(0.5):
        left = application.left_at
        if (left is not None and not application.runner.busy
                and time.monotonic() - left > GRACE_SECONDS):
            return
