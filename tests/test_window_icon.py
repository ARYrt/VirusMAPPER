"""The window's icon on Windows, on a real window of this program."""

import os
import sys
import threading
import time
import unittest

from virusmapper import DISPLAY_NAME
from virusmapper.gui import desktop


class IconTests(unittest.TestCase):
    """VirusMAPPER's own icon on the taskbar."""

    def test_the_icon_holds_the_sizes_windows_asks_for(self):
        with open(desktop.ICON, "rb") as handle:
            data = handle.read()
        self.assertEqual(data[:4], b"\0\0\1\0")
        sizes = {data[6 + 16 * i] or 256 for i in range(data[4])}
        self.assertLessEqual({16, 32, 48, 256}, sizes)

    @unittest.skipIf(sys.platform == "win32", "on Windows it does its work")
    def test_elsewhere_it_does_nothing(self):
        self.assertIsNone(desktop.keep_icon(os.getpid()))

    @unittest.skipUnless(sys.platform == "win32", "only Windows shows a window's icon this way")
    def test_the_window_gets_the_icon_and_keeps_it(self):
        import ctypes
        from ctypes import wintypes

        user32 = desktop._icon_functions()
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
        self.assertIn(window, desktop.our_windows(os.getpid()))
        worker = threading.Thread(target=desktop.keep_icon, args=(os.getpid(), 0.05), daemon=True)

        def until(done):
            """Answer the window's messages until something holds, at most 10 seconds."""

            message, deadline = wintypes.MSG(), time.monotonic() + 10
            while not done() and time.monotonic() < deadline:
                user32.PeekMessageW(ctypes.byref(message), None, 0, 0, 1)
                time.sleep(0.01)
            return done()

        def icons():
            """The two icons of the window: the title's and the taskbar's."""

            return [desktop.window_icon(window, which) for which in (0, 1)]

        try:
            self.assertEqual(icons(), [0, 0])
            worker.start()
            self.assertTrue(until(lambda: all(icons())))
            ours = icons()
            # The browser puts its own back, here none at all.
            user32.SendMessageTimeoutW(window, 0x0080, 1, 0, 2, 1000,
                                       ctypes.byref(ctypes.c_size_t()))
            self.assertTrue(until(lambda: icons() == ours))
        finally:
            user32.DestroyWindow(window)
        self.assertTrue(until(lambda: not worker.is_alive()), "it goes on without a window")


if __name__ == "__main__":
    unittest.main()
