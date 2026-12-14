"""Language files of band_fit_gui.py: every language covers every key, with the HTML tags and flags intact."""
import json
import re
import unittest
from pathlib import Path

D = Path(__file__).resolve().parents[1] / "assets" / "i18n"
KEYS = json.loads((D / "keys.json").read_text(encoding="utf-8"))
LANGS = ["pt", "es", "de", "fr", "ru"]
MARKS = r"</?\w+[^>]*>|&lt;|--[\w-]+"


class LanguageFiles(unittest.TestCase):
    def test_language_complete(self):
        for lang in LANGS:
            with self.subTest(lang=lang):
                t = json.loads((D / f"{lang}.json").read_text(encoding="utf-8"))
                self.assertLessEqual(set(KEYS), set(t))
                for k in KEYS:
                    self.assertTrue(t[k].strip(), k)
                    self.assertEqual(sorted(re.findall(MARKS, k)), sorted(re.findall(MARKS, t[k])), k)


if __name__ == "__main__":
    unittest.main()
