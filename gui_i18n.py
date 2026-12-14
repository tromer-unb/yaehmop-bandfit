"""Interface languages of band_fit_gui.py.

The GUI text is written in English in the code. Each language is a JSON file
assets/i18n/<code>.json mapping the English text to its translation; a text without an entry stays
in English. The translation is applied to the widget tree (labels, buttons, tooltips, tabs,
menus, titles, headers) and to every window when it is shown, so it can be changed while the
program runs. Command-line help texts (tooltips of the options read from argparse) and the
log of the runs stay in English.

BANDFIT_I18N_DUMP=file.json writes every English text seen (developer tool: python band_fit_gui.py
with BANDFIT_GUI_SELFTEST=dir visits all the tabs).
"""
from __future__ import annotations

import json
import os
from pathlib import Path

DIR = Path(__file__).resolve().parent / "assets" / "i18n"
LANGUAGES = {"en": "English", "pt": "Português", "es": "Español", "de": "Deutsch", "fr": "Français",
             "ru": "Русский"}
_table: dict[str, str] = {}
_lang = "en"
SEEN: set[str] = set()
_ORIG = "_en_text"          # dynamic property / item role holding the English original


def default_language(saved: str | None = None) -> str:
    if saved in LANGUAGES:
        return saved
    from PySide6.QtCore import QLocale
    code = QLocale.system().name()[:2]
    return code if code in LANGUAGES else "en"


def set_language(code: str) -> None:
    global _table, _lang
    _lang = code if code in LANGUAGES else "en"
    f = DIR / f"{_lang}.json"
    _table = json.loads(f.read_text(encoding="utf-8")) if _lang != "en" and f.is_file() else {}


def language() -> str:
    return _lang


def tr(text: str) -> str:
    SEEN.add(text)
    return _table.get(text, text)


def _set(obj, getter, setter, record=True):
    """Translate one text of obj from its English original (kept the first time it is seen)."""
    cur = getter()
    if not cur:
        return
    orig = obj.property(_ORIG + setter.__name__) if hasattr(obj, "property") else None
    if orig is None or (cur != orig and cur != _table.get(orig)):   # text changed by the program: new original
        orig = cur
        if hasattr(obj, "setProperty"):
            obj.setProperty(_ORIG + setter.__name__, orig)
    new = tr(orig)
    if new != cur:
        setter(new)


def apply(root) -> None:
    """Translate root and every widget / action below it."""
    from PySide6 import QtGui, QtWidgets
    W = QtWidgets
    objs = [root] + root.findChildren(W.QWidget)
    for w in objs:
        if isinstance(w, W.QLabel) and not w.pixmap():
            _set(w, w.text, w.setText)
        elif isinstance(w, W.QAbstractButton):
            _set(w, w.text, w.setText)
        elif isinstance(w, W.QGroupBox):
            _set(w, w.title, w.setTitle)
        elif isinstance(w, W.QLineEdit):
            _set(w, w.placeholderText, w.setPlaceholderText)
        elif isinstance(w, W.QMenu):
            _set(w, w.title, w.setTitle)
        elif isinstance(w, W.QListWidget):      # side navigation of SideTabs (items only; values are not shown)
            for i in range(w.count()):
                it = w.item(i)
                orig = it.data(0x0100 + 99) or it.text()
                it.setData(0x0100 + 99, orig)
                it.setText(tr(orig))
        elif isinstance(w, W.QTableWidget):
            for i in range(w.columnCount()):
                it = w.horizontalHeaderItem(i)
                if it:
                    orig = it.data(0x0100 + 99) or it.text()
                    it.setData(0x0100 + 99, orig)
                    it.setText(tr(orig))
        elif isinstance(w, W.QTabWidget):
            for i in range(w.count()):
                orig = w.tabBar().tabData(i) or w.tabText(i)
                w.tabBar().setTabData(i, orig)
                w.setTabText(i, tr(orig))
        if w.windowTitle() and w.isWindow():
            _set(w, w.windowTitle, w.setWindowTitle)
        _set(w, w.toolTip, w.setToolTip)
    for a in root.findChildren(QtGui.QAction):
        _set(a, a.text, a.setText)
        _set(a, a.toolTip, a.setToolTip)


class Retranslator:
    """Application event filter: translate each window the first time it is shown (dialogs created later)."""

    def __init__(self, app):
        from PySide6.QtCore import QObject, QEvent

        outer = self

        class F(QObject):
            def eventFilter(self, obj, ev):
                if ev.type() == QEvent.Show and getattr(obj, "isWidgetType", lambda: False)() and obj.isWindow():
                    apply(obj)
                return False

        self.f = F(app)
        app.installEventFilter(self.f)


def dump_seen():
    path = os.environ.get("BANDFIT_I18N_DUMP")
    if path:
        Path(path).write_text(json.dumps(sorted(SEEN), ensure_ascii=False, indent=0), encoding="utf-8")
