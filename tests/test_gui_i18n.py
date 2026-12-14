"""Language files of band_fit_gui.py: every language covers every key, with the HTML tags and flags intact."""
import json
import re
from pathlib import Path

import pytest

D = Path(__file__).resolve().parents[1] / "assets" / "i18n"
KEYS = json.loads((D / "keys.json").read_text(encoding="utf-8"))
LANGS = ["pt", "es", "de", "fr", "ru"]


@pytest.mark.parametrize("lang", LANGS)
def test_language_complete(lang):
    t = json.loads((D / f"{lang}.json").read_text(encoding="utf-8"))
    assert set(KEYS) <= set(t)
    for k in KEYS:
        assert t[k].strip()
        assert sorted(re.findall(r"</?\w+[^>]*>|&lt;|--[\w-]+", k)) == sorted(re.findall(r"</?\w+[^>]*>|&lt;|--[\w-]+", t[k])), k
