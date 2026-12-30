"""The optional desktop window.

A small HTTP server bound to 127.0.0.1 serves the page in ``web/`` and calls
:func:`virusmapper.core.pipeline.run` for it. Standard library only: the window
itself is whatever the computer already has. See ADR-030 in docs/project/DECISIONS.md.
"""
