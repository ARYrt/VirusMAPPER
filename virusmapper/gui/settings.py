"""What a person chose about the window. The page cannot keep it, because its
address changes on every start."""

import json
import os

#: Every setting and its value before anything is chosen.
DEFAULTS = {"welcomed": False, "drag_rocket": True, "drag_database": True}


class Settings:
    def __init__(self, home):
        self.file = os.path.join(home, "window.json")

    def read(self):
        try:
            with open(self.file, encoding="utf-8") as handle:
                stored = json.load(handle)
        except (OSError, ValueError):
            stored = {}
        if not isinstance(stored, dict):
            stored = {}
        return {name: stored[name] if isinstance(stored.get(name), bool) else value
                for name, value in DEFAULTS.items()}

    def change(self, chosen):
        values = self.read()
        values.update({name: bool(value) for name, value in chosen.items() if name in DEFAULTS})
        os.makedirs(os.path.dirname(self.file), exist_ok=True)
        beside = self.file + ".tmp"
        with open(beside, "w", encoding="utf-8") as handle:
            json.dump(values, handle, indent=2)
        os.replace(beside, self.file)
        return values
