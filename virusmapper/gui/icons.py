"""VirusMAPPER's own icon where the system shows the icon of a window.

The window belongs to Edge, Chrome or Python, and each shows an icon of its own
on the taskbar, in the Dock and where windows are switched. Every system has its
own way to change that, and none of them needs anything installed.
"""

import array
import os
import platform
import plistlib
import shlex
import struct
import subprocess
import time
import zlib

from virusmapper import DISPLAY_NAME, __version__
from virusmapper.core import paths

ICON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "web", "icon.ico")


def keep_icon(pid, pause=1):
    """Show our icon on the window of one program until that window is gone."""

    if platform.system() == "Windows":
        _keep_on_windows(pid, pause)
    elif platform.system() == "Linux":
        _keep_on_x11(pid, pause)


def pictures():
    """The pictures in the icon file, as ``{size: PNG}``."""

    with open(ICON, "rb") as handle:
        data = handle.read()
    found = {}
    for i in range(struct.unpack_from("<H", data, 4)[0]):
        length, start = struct.unpack_from("<II", data, 6 + 16 * i + 8)
        found[data[6 + 16 * i] or 256] = data[start:start + length]
    return found


def _pixels(png):
    """The points of a picture of ours, a row after a row, as ARGB numbers."""

    width, height = struct.unpack_from(">II", png, 16)
    packed, at = b"", 8
    while at < len(png):
        length, kind = struct.unpack_from(">I4s", png, at)
        if kind == b"IDAT":
            packed += png[at + 8:at + 8 + length]
        at += length + 12
    raw, stride = zlib.decompress(packed), width * 4
    before, points = bytearray(stride), []
    for row in range(height):
        start = row * (stride + 1)
        way, line = raw[start], bytearray(raw[start + 1:start + 1 + stride])
        # PNG stores each byte as a difference from its neighbours.
        for i in range(stride):
            left = line[i - 4] if i > 3 else 0
            corner = before[i - 4] if i > 3 else 0
            up = before[i]
            if way == 1:
                guess = left
            elif way == 2:
                guess = up
            elif way == 3:
                guess = (left + up) // 2
            elif way == 4:
                middle = left + up - corner
                guess = min((left, up, corner), key=lambda one: abs(middle - one))
            else:
                guess = 0
            line[i] = (line[i] + guess) & 255
        points += [(line[i + 3] << 24) | (line[i] << 16) | (line[i + 1] << 8) | line[i + 2]
                   for i in range(0, stride, 4)]
        before = line
    return points


def _x11():
    """The functions of X, which shows the windows of most Linux desktops."""

    import ctypes

    try:
        x11 = ctypes.CDLL("libX11.so.6")
    except OSError:
        return None
    pointer, number, word = ctypes.c_void_p, ctypes.c_ulong, ctypes.c_int
    x11.XOpenDisplay.argtypes, x11.XOpenDisplay.restype = [ctypes.c_char_p], pointer
    x11.XDefaultRootWindow.argtypes, x11.XDefaultRootWindow.restype = [pointer], number
    x11.XInternAtom.argtypes = [pointer, ctypes.c_char_p, word]
    x11.XInternAtom.restype = number
    x11.XGetWindowProperty.argtypes = [
        pointer, number, number, ctypes.c_long, ctypes.c_long, word, number,
        ctypes.POINTER(number), ctypes.POINTER(word), ctypes.POINTER(number),
        ctypes.POINTER(number), ctypes.POINTER(pointer)]
    x11.XChangeProperty.argtypes = [pointer, number, number, number, word, word, pointer, word]
    for name in ("XFree", "XFlush", "XCloseDisplay"):
        getattr(x11, name).argtypes = [pointer]
    return x11


def _property(x11, display, window, name, most=1024):
    """What a window says about itself under one name, and its whole length."""

    import ctypes

    kind, size, count = ctypes.c_ulong(), ctypes.c_int(), ctypes.c_ulong()
    left, data = ctypes.c_ulong(), ctypes.c_void_p()
    refused = x11.XGetWindowProperty(
        display, window, x11.XInternAtom(display, name, 0), 0, most, 0, 0, ctypes.byref(kind),
        ctypes.byref(size), ctypes.byref(count), ctypes.byref(left), ctypes.byref(data))
    if refused or not data.value:
        return [], 0
    if size.value == 32:
        found = list((ctypes.c_ulong * count.value).from_address(data.value))
    else:
        found = ctypes.string_at(data, count.value)
    x11.XFree(data)
    return found, count.value + left.value // 4


def _keep_on_x11(pid, pause):
    """Show the icon on a Linux desktop, in every size, sharp.

    The browser gives its window only a picture of 16 points. On a desktop that
    does not use X for this window there is nothing to find, and nothing is done.
    """

    import ctypes

    x11 = _x11()
    display = x11 and x11.XOpenDisplay(None)
    if not display:
        return
    # A window may close between two questions. X would end the program for it.
    ignore = ctypes.CFUNCTYPE(ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p)(lambda *_: 0)
    x11.XSetErrorHandler(ignore)
    icon = array.array("L")
    for size, png in sorted(pictures().items()):
        if size <= 128:
            icon.extend([size, size] + _pixels(png))
    points = (ctypes.c_ulong * len(icon)).from_buffer(icon)
    root, found, started = x11.XDefaultRootWindow(display), False, time.monotonic()
    while True:
        ours = [window for window in _property(x11, display, root, b"_NET_CLIENT_LIST")[0]
                if _property(x11, display, window, b"_NET_WM_PID")[0] == [pid]
                or (_property(x11, display, window, b"_NET_WM_NAME")[0]
                    == DISPLAY_NAME.encode("utf-8")
                    and _property(x11, display, window, b"WM_CLASS")[0][:9] == b"127.0.0.1")]
        if found and not ours:
            x11.XCloseDisplay(display)
            return
        for window in ours:
            found = True
            if _property(x11, display, window, b"_NET_WM_ICON", 2)[1] != len(icon):
                x11.XChangeProperty(display, window, x11.XInternAtom(display, b"_NET_WM_ICON", 0),
                                    6, 32, 0, points, len(icon))  # 6: numbers, 0: replace
                x11.XFlush(display)
        time.sleep(pause if found or time.monotonic() - started > 10 else 0.1)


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


def _keep_on_windows(pid, pause):
    """Show VirusMAPPER's icon on its window and on the taskbar, on Windows.

    The window belongs to Edge, Chrome or Python, which put an icon of their
    own, a globe or a snake, on the taskbar and in its preview. They may do it
    again later, so this looks until the windows are gone.
    """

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


class DockProgram(subprocess.Popen):
    """The browser, started on a Mac so that the Dock shows our name and icon.

    The Dock takes both from the program that was opened. So a small program of
    ours is opened, and it becomes the browser.
    """

    def __init__(self, command, **others):
        """Write the small program, and open it with the browser's options."""

        self.note = os.path.join(paths.data_home(), "dock", "running")
        folder = dock_program(command[0], self.note)
        if os.path.exists(self.note):
            os.remove(self.note)
        super().__init__(["/usr/bin/open", "-n", "-W", "-a", folder, "--args"] + command[1:],
                         **others)

    def send_signal(self, sig):
        """Reach the browser itself. What opened it ends by itself afterwards."""

        try:
            with open(self.note, encoding="ascii") as handle:
                browser = int(handle.read())
            if self.poll() is None:
                os.kill(browser, sig)
        except (OSError, ValueError):
            super().send_signal(sig)


def dock_program(browser, note):
    """Write the small program for the Dock, and return its folder."""

    folder = os.path.join(os.path.dirname(note), DISPLAY_NAME + ".app")
    contents = os.path.join(folder, "Contents")
    kinds = {16: b"icp4", 32: b"icp5", 64: b"icp6", 128: b"ic07", 256: b"ic08"}
    icon = b"".join(kinds[size] + struct.pack(">I", len(png) + 8) + png
                    for size, png in sorted(pictures().items()) if size in kinds)
    files = {
        ("Resources", "icon.icns"): b"icns" + struct.pack(">I", len(icon) + 8) + icon,
        ("Info.plist",): plistlib.dumps({
            "CFBundleName": DISPLAY_NAME, "CFBundleDisplayName": DISPLAY_NAME,
            "CFBundleIdentifier": "io.github.aryrt.virusmapper", "CFBundlePackageType": "APPL",
            "CFBundleShortVersionString": __version__, "CFBundleExecutable": "VirusMAPPER",
            "CFBundleIconFile": "icon.icns", "NSHighResolutionCapable": True,
            "LSRequiresNativeExecution": True,
            "LSArchitecturePriority": ["arm64", "x86_64"]}),
        # `exec` keeps the number of the program, so the note holds the browser's.
        # A Mac takes a program that is a script for an old Intel one, and would
        # translate the whole browser. `arch` starts it as what it is.
        ("MacOS", "VirusMAPPER"): (
            "#!/bin/sh\necho $$ > {note}\n"
            "if [ \"$(/usr/sbin/sysctl -n hw.optional.arm64 2>/dev/null)\" = 1 ]; then\n"
            "  exec /usr/bin/arch -arm64 -x86_64 {browser} \"$@\"\nfi\n"
            "exec {browser} \"$@\"\n").format(
                note=shlex.quote(note), browser=shlex.quote(browser)).encode("utf-8"),
    }
    for place, data in files.items():
        path = os.path.join(contents, *place)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "wb") as handle:
            handle.write(data)
    os.chmod(os.path.join(contents, "MacOS", "VirusMAPPER"), 0o755)
    return folder
