"""The few things that differ between Windows, macOS and Linux."""

import os
import pathlib
import platform
import shutil
import string
import subprocess
import threading
import time

from virusmapper import DISPLAY_NAME

ICON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "web", "icon.ico")


def reveal(folder):
    """Open a folder in Explorer, Finder or the Linux file manager, in front.

    The window belongs to the browser and this program runs behind it, so
    Windows and Linux both treat the new folder window as one the person did not
    ask for and leave it at the back. Each needs telling in its own way.
    """

    system = platform.system()
    if system == "Windows":
        before = set(_explorer_windows())
        os.startfile(folder)  # noqa: S606 - a folder this program created
        threading.Thread(target=_raise_explorer, args=(folder, before), daemon=True).start()
    elif system == "Darwin":
        # Without -g, `open` brings Finder forward itself.
        subprocess.Popen(["open", folder])
    else:
        _show_on_linux(folder)


def open_file(path):
    """Open a file this program wrote in whatever the person reads it with."""

    system = platform.system()
    if system == "Windows":
        os.startfile(path)  # noqa: S606 - a file this program created
        return
    opener = "open" if system == "Darwin" else shutil.which("xdg-open")
    if opener is None:
        raise RuntimeError("nothing here opens a PDF. The file is " + path)
    subprocess.Popen([opener, path], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def _show_on_linux(folder):
    """Open a folder in the file manager of a Linux desktop, in front of the window."""

    # The time in this name is what a window manager compares with the last
    # click to decide whether a new window was asked for. X counts it in
    # milliseconds on the monotonic clock.
    moment = int(time.monotonic() * 1000) & 0xFFFFFFFF
    asked = "virusmapper-%d_TIME%d" % (os.getpid(), moment)
    if shutil.which("dbus-send"):
        # The desktop's own way to show a folder, and the only one that carries
        # that time through: xdg-open drops it.
        try:
            done = subprocess.run(
                ["dbus-send", "--session", "--print-reply", "--reply-timeout=8000",
                 "--dest=org.freedesktop.FileManager1", "/org/freedesktop/FileManager1",
                 "org.freedesktop.FileManager1.ShowFolders",
                 "array:string:" + pathlib.Path(folder).as_uri(), "string:" + asked],
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=10, check=False)
            if done.returncode == 0:
                return
        except (OSError, subprocess.TimeoutExpired):
            pass
    opener = shutil.which("xdg-open")
    if opener is None:
        raise RuntimeError("no file manager was found. The folder is " + folder)
    subprocess.Popen([opener, folder], env=dict(os.environ, DESKTOP_STARTUP_ID=asked),
                     stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def _user32():
    """The Windows functions that find a folder window and bring it to the front."""

    import ctypes
    from ctypes import wintypes

    user32 = ctypes.WinDLL("user32", use_last_error=True)
    user32.FindWindowExW.argtypes = [wintypes.HWND, wintypes.HWND, wintypes.LPCWSTR,
                                     wintypes.LPCWSTR]
    user32.FindWindowExW.restype = wintypes.HWND
    user32.GetWindowTextW.argtypes = [wintypes.HWND, wintypes.LPWSTR, ctypes.c_int]
    user32.SetWindowPos.argtypes = [wintypes.HWND, wintypes.HWND, ctypes.c_int, ctypes.c_int,
                                    ctypes.c_int, ctypes.c_int, wintypes.UINT]
    for name in ("SetForegroundWindow", "IsIconic"):
        getattr(user32, name).argtypes = [wintypes.HWND]
    user32.ShowWindow.argtypes = [wintypes.HWND, ctypes.c_int]
    return user32


def _explorer_windows():
    """The open folder windows on Windows, as ``{handle: title}``."""

    import ctypes

    user32 = _user32()
    found, handle = {}, None
    while True:
        handle = user32.FindWindowExW(None, handle, "CabinetWClass", None)
        if not handle or handle in found:
            return found
        title = ctypes.create_unicode_buffer(512)
        user32.GetWindowTextW(handle, title, 512)
        found[handle] = title.value


def _raise_explorer(folder, before, seconds=6):
    """Put the folder's window on top once it exists.

    Windows refuses to let a program in the background take the focus, but any
    program may change the stacking order: made topmost for a moment, the window
    stays in front afterwards.
    """

    user32 = _user32()
    name = os.path.basename(os.path.normpath(folder))
    deadline = time.monotonic() + seconds
    while time.monotonic() < deadline:
        windows = _explorer_windows()
        ours = [h for h in windows if h not in before] or [
            h for h, title in windows.items() if title.startswith(name)]
        if ours:
            handle = ours[0]
            if user32.IsIconic(handle):
                user32.ShowWindow(handle, 9)  # SW_RESTORE
            for level in (-1, -2):  # HWND_TOPMOST, then HWND_NOTOPMOST
                user32.SetWindowPos(handle, level, 0, 0, 0, 0, 0x0001 | 0x0002 | 0x0040)
            user32.SetForegroundWindow(handle)
            return True
        time.sleep(0.1)
    return False


def _icon_functions():
    """The Windows functions that read and change the icon of a window."""

    import ctypes
    from ctypes import wintypes

    user32 = ctypes.WinDLL("user32", use_last_error=True)
    user32.FindWindowExW.argtypes = [wintypes.HWND, wintypes.HWND, wintypes.LPCWSTR,
                                     wintypes.LPCWSTR]
    user32.FindWindowExW.restype = wintypes.HWND
    user32.IsWindowVisible.argtypes = [wintypes.HWND]
    user32.GetWindowTextW.argtypes = [wintypes.HWND, wintypes.LPWSTR, ctypes.c_int]
    user32.GetClassNameW.argtypes = [wintypes.HWND, wintypes.LPWSTR, ctypes.c_int]
    user32.GetWindowThreadProcessId.argtypes = [wintypes.HWND,
                                                ctypes.POINTER(wintypes.DWORD)]
    user32.LoadImageW.argtypes = [wintypes.HINSTANCE, wintypes.LPCWSTR, wintypes.UINT,
                                  ctypes.c_int, ctypes.c_int, wintypes.UINT]
    user32.LoadImageW.restype = wintypes.HANDLE
    user32.SendMessageTimeoutW.argtypes = [
        wintypes.HWND, wintypes.UINT, wintypes.WPARAM, wintypes.LPARAM, wintypes.UINT,
        wintypes.UINT, ctypes.POINTER(ctypes.c_size_t)]
    return user32


def our_windows(pid, user32=None):
    """The visible windows of VirusMAPPER on Windows.

    Those of the program ``pid``, and those a browser that was already running
    opened for it. The latter have our name alone as their title, while a usual
    tab adds the name of the browser.
    """

    import ctypes
    from ctypes import wintypes

    user32 = user32 or _icon_functions()
    found, seen, handle = [], set(), None
    while True:
        handle = user32.FindWindowExW(None, handle, None, None)
        if not handle or handle in seen:
            return found
        seen.add(handle)
        owner = wintypes.DWORD()
        user32.GetWindowThreadProcessId(handle, ctypes.byref(owner))
        title, kind = ctypes.create_unicode_buffer(64), ctypes.create_unicode_buffer(64)
        user32.GetWindowTextW(handle, title, 64)
        user32.GetClassNameW(handle, kind, 64)
        handed_over = (title.value == DISPLAY_NAME
                       and kind.value.startswith("Chrome_WidgetWin"))
        if (owner.value == pid or handed_over) and user32.IsWindowVisible(handle):
            found.append(handle)


def window_icon(handle, which, user32=None):
    """The icon a window shows on Windows: 1 for the taskbar, 0 for its title."""

    import ctypes

    user32 = user32 or _icon_functions()
    answer = ctypes.c_size_t()
    # WM_GETICON, and no more than a second for a window that does not answer.
    user32.SendMessageTimeoutW(handle, 0x007F, which, 0, 0x0002, 1000, ctypes.byref(answer))
    return answer.value


def own_taskbar_button():
    """Give this program a taskbar button of its own on Windows, not Python's."""

    if platform.system() == "Windows":
        import ctypes

        ctypes.WinDLL("shell32").SetCurrentProcessExplicitAppUserModelID("ARYrt.VirusMAPPER")


def keep_icon(pid, pause=1):
    """Show VirusMAPPER's icon on its window and on the taskbar, on Windows.

    The window belongs to Edge, Chrome or Python, which put an icon of their
    own, a globe or a snake, on the taskbar and in its preview. They may do it
    again later, so this looks until the windows are gone.
    """

    if platform.system() != "Windows":
        return
    import ctypes

    user32 = _icon_functions()
    # From a file (0x10), as an icon (1). They live as long as this program.
    icons = {which: user32.LoadImageW(None, ICON, 1, size, size, 0x0010)
             for which, size in ((0, 16), (1, 48))}
    found, started = False, time.monotonic()
    while True:
        handles = our_windows(pid, user32)
        if found and not handles:
            return
        for handle in handles:
            found = True
            for which, icon in icons.items():
                if icon and window_icon(handle, which, user32) != icon:
                    user32.SendMessageTimeoutW(handle, 0x0080, which, icon, 0x0002, 1000,
                                               ctypes.byref(ctypes.c_size_t()))
        time.sleep(pause if found or time.monotonic() - started > 10 else 0.1)


def places():
    """Shortcuts for the page's own file picker."""

    home = os.path.expanduser("~")
    found = [{"name": "Home", "path": home}]
    for name in ("Desktop", "Documents", "Downloads"):
        path = os.path.join(home, name)
        if os.path.isdir(path):
            found.append({"name": name, "path": path})
    if platform.system() == "Windows":
        for letter in string.ascii_uppercase:
            if os.path.isdir(letter + ":\\"):
                found.append({"name": letter + ":", "path": letter + ":\\"})
    else:
        for path in ("/Volumes", "/media/" + os.path.basename(home), "/mnt"):
            if os.path.isdir(path):
                found.append({"name": os.path.basename(path), "path": path})
    return found


def app_browser():
    """A browser that can show a page as a plain window, with no tabs or address bar."""

    system = platform.system()
    if system == "Windows":
        candidates = [
            os.path.join(os.environ.get(root, ""), *parts)
            for root in ("PROGRAMFILES", "PROGRAMFILES(X86)", "LOCALAPPDATA")
            for parts in (("Microsoft", "Edge", "Application", "msedge.exe"),
                          ("Google", "Chrome", "Application", "chrome.exe"))
        ]
    elif system == "Darwin":
        candidates = [
            "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
            "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
        ]
    else:
        candidates = [
            shutil.which(name) or "" for name in (
                "google-chrome", "google-chrome-stable", "chromium", "chromium-browser",
                "microsoft-edge", "brave-browser")
        ]
    return next((path for path in candidates if path and os.path.isfile(path)), None)
