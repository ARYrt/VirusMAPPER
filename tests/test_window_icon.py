"""VirusMAPPER's own icon, on a real window where the system lets a test open one."""

import os
import plistlib
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from unittest import mock

from virusmapper import DISPLAY_NAME
from virusmapper.gui import icons


class IconTests(unittest.TestCase):
    """VirusMAPPER's own icon on the taskbar."""

    def test_the_icon_holds_the_sizes_windows_asks_for(self):
        with open(icons.ICON, "rb") as handle:
            data = handle.read()
        self.assertEqual(data[:4], b"\0\0\1\0")
        sizes = {data[6 + 16 * i] or 256 for i in range(data[4])}
        self.assertLessEqual({16, 32, 48, 256}, sizes)

    def test_the_pictures_are_read_point_by_point(self):
        for size, png in icons.pictures().items():
            if size > 128:
                continue
            points = icons._pixels(png)
            self.assertEqual(len(points), size * size)
            self.assertLess(points[0] >> 24, 40, "the corner is round, so nearly clear")
            # A quarter down the left side there is only the green of the ground.
            point = points[size * (size // 4) + size // 6]
            alpha, red, green, blue = (point >> 24, point >> 16 & 255, point >> 8 & 255,
                                       point & 255)
            self.assertEqual(alpha, 255)
            self.assertTrue(green > red > blue, (size, red, green, blue))

    @unittest.skipUnless(sys.platform.startswith("linux"), "only Linux has X")
    def test_without_a_display_nothing_happens(self):
        with mock.patch.dict(os.environ):
            os.environ.pop("DISPLAY", None)
            self.assertIsNone(icons.keep_icon(os.getpid()))

    @unittest.skipUnless(sys.platform.startswith("linux") and os.environ.get("DISPLAY"),
                         "needs a Linux desktop")
    def test_a_window_on_linux_gets_every_size(self):
        import ctypes

        x11 = icons._x11()
        number = ctypes.c_ulong
        x11.XCreateSimpleWindow.restype = number
        x11.XCreateSimpleWindow.argtypes = [
            ctypes.c_void_p, number, ctypes.c_int, ctypes.c_int, ctypes.c_uint, ctypes.c_uint,
            ctypes.c_uint, number, number]
        x11.XSync.argtypes = [ctypes.c_void_p, ctypes.c_int]
        display = x11.XOpenDisplay(None)
        root = x11.XDefaultRootWindow(display)
        window = x11.XCreateSimpleWindow(display, root, 0, 0, 90, 90, 0, 0, 0)

        def say(where, name, kind, *values):
            """Write what a window manager or a browser would write."""

            x11.XChangeProperty(display, where, x11.XInternAtom(display, name, 0), kind, 32, 0,
                                (number * len(values))(*values), len(values))
            x11.XSync(display, 0)

        say(window, b"_NET_WM_PID", 6, 4242)
        say(window, b"_NET_WM_ICON", 6, 1, 1, 0)
        say(root, b"_NET_CLIENT_LIST", 33, window)
        worker = threading.Thread(target=icons.keep_icon, args=(4242, 0.05), daemon=True)
        worker.start()
        wanted = sum(2 + size * size for size in icons.pictures() if size <= 128)

        def until(done):
            """Wait until something holds, at most 10 seconds."""

            deadline = time.monotonic() + 10
            while not done() and time.monotonic() < deadline:
                time.sleep(0.02)
            return done()

        def shown():
            """How much the window's icon holds, all sizes together."""

            return icons._property(x11, display, window, b"_NET_WM_ICON")[1]

        self.assertTrue(until(lambda: shown() == wanted))
        say(window, b"_NET_WM_ICON", 6, 1, 1, 0)
        self.assertTrue(until(lambda: shown() == wanted), "the browser's icon came back")
        say(root, b"_NET_CLIENT_LIST", 33)
        self.assertTrue(until(lambda: not worker.is_alive()), "it goes on without a window")
        x11.XCloseDisplay(display)

    @unittest.skipIf(sys.platform == "win32", "a Mac's program is a script Windows cannot run")
    def test_the_program_for_the_dock_becomes_the_browser(self):
        with tempfile.TemporaryDirectory() as folder:
            note = os.path.join(folder, "it's here", "running")
            app = icons.dock_program("/bin/echo", note)
            with open(os.path.join(app, "Contents", "Info.plist"), "rb") as handle:
                about = plistlib.load(handle)
            self.assertEqual(about["CFBundleName"], DISPLAY_NAME)
            with open(os.path.join(app, "Contents", "Resources", "icon.icns"), "rb") as handle:
                icon = handle.read()
            self.assertEqual((icon[:4], int.from_bytes(icon[4:8], "big")), (b"icns", len(icon)))
            program = subprocess.Popen(
                [os.path.join(app, "Contents", "MacOS", about["CFBundleExecutable"]), "--app=a b"],
                stdout=subprocess.PIPE, text=True)
            said, _ = program.communicate(timeout=30)
            self.assertEqual(said, "--app=a b\n")
            with open(note, encoding="ascii") as handle:
                self.assertEqual(int(handle.read()), program.pid)

    @unittest.skipUnless(sys.platform == "win32", "only Windows shows a window's icon this way")
    def test_the_window_gets_the_icon_and_keeps_it(self):
        import ctypes
        from ctypes import wintypes

        user32 = icons._icon_functions()
        user32.CreateWindowExW.argtypes = [
            wintypes.DWORD, wintypes.LPCWSTR, wintypes.LPCWSTR, wintypes.DWORD, ctypes.c_int,
            ctypes.c_int, ctypes.c_int, ctypes.c_int, wintypes.HWND, wintypes.HMENU,
            wintypes.HINSTANCE, wintypes.LPVOID]
        user32.CreateWindowExW.restype = wintypes.HWND
        user32.DestroyWindow.argtypes = [wintypes.HWND]
        user32.PeekMessageW.argtypes = [ctypes.POINTER(wintypes.MSG), wintypes.HWND,
                                        wintypes.UINT, wintypes.UINT, wintypes.UINT]
        # A visible window with a title bar (WS_VISIBLE and WS_OVERLAPPEDWINDOW).
        window = user32.CreateWindowExW(0, "STATIC", DISPLAY_NAME, 0x10CF0000, 0, 0, 300, 200,
                                        None, None, None, None)
        self.assertTrue(window)
        self.assertIn(window, icons.our_windows(os.getpid()))
        worker = threading.Thread(target=icons.keep_icon, args=(os.getpid(), 0.05), daemon=True)

        def until(done):
            """Answer the window's messages until something holds, at most 10 seconds."""

            message, deadline = wintypes.MSG(), time.monotonic() + 10
            while not done() and time.monotonic() < deadline:
                user32.PeekMessageW(ctypes.byref(message), None, 0, 0, 1)
                time.sleep(0.01)
            return done()

        def shown():
            """The two icons of the window: the title's and the taskbar's."""

            return [icons.window_icon(window, which) for which in (0, 1)]

        try:
            self.assertEqual(shown(), [0, 0])
            worker.start()
            self.assertTrue(until(lambda: all(shown())))
            ours = shown()
            # The browser puts its own back, here none at all.
            user32.SendMessageTimeoutW(window, 0x0080, 1, 0, 2, 1000,
                                       ctypes.byref(ctypes.c_size_t()))
            self.assertTrue(until(lambda: shown() == ours))
        finally:
            user32.DestroyWindow(window)
        self.assertTrue(until(lambda: not worker.is_alive()), "it goes on without a window")


if __name__ == "__main__":
    unittest.main()
