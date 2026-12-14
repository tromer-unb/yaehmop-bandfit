#!/usr/bin/env bash
# Builds the web version of the manual (docs/manual/index.html) from manual/manual.tex with make4ht.
# GitHub Pages serves the docs/ folder of main. Needs TeX Live with make4ht (tex4ht).
#   scripts/build_site.sh
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
W="$(mktemp -d)"; trap 'rm -rf "$W"' EXIT
mkdir -p "$W/manual"
cp -r "$ROOT/assets" "$W/assets"
cp -r "$ROOT/manual/gui_figs" "$ROOT/manual/validation_figs" "$W/manual/"
# web copy of the manual: tcolorbox and the TikZ title diagram do not convert to HTML
python3 - "$ROOT/manual/manual.tex" "$W/manual/manual.tex" <<'PY'
import re, sys
s = open(sys.argv[1], encoding="utf-8").read()
s = s.replace("bandfit_logo_dark.pdf", "bandfit_logo_dark.png").replace("bandfit_icon.pdf", "bandfit_icon_64.png")
s = re.sub(r"\\usepackage\[most\]\{tcolorbox\}\n", "", s)
s = re.sub(r"\\usepackage\{tikz\}\n\\usetikzlibrary\{[^}]*\}\n", "", s)
s = re.sub(r"\\begin\{tikzpicture\}.*?\\end\{tikzpicture\}", "", s, flags=re.S)
s = re.sub(r"\\newtcolorbox\{(nota|aviso)\}\[1\]\[(\w+)\]\{[^\n]*\}",
           lambda m: r"\newenvironment{%s}[1][%s]{\HCode{<div class=\"box %s\">}\textbf{#1.}\par}{\HCode{</div>}}"
           % (m.group(1), m.group(2), m.group(1)), s)
open(sys.argv[2], "w", encoding="utf-8").write(s)
PY
cat > "$W/manual/site.cfg" <<'CFG'
\Preamble{html5,mathjax,charset=utf-8}
\Configure{@HEAD}{\HCode{<style>body{max-width:60em;margin:auto;padding:1em}.box{border:1px solid #888;border-radius:4px;padding:.4em .8em;margin:1em 0}.nota{background:#eef3fa}.aviso{background:#fbeeee}img{max-width:100\%}pre,.lstlisting{overflow-x:auto}</style>}}
\begin{document}
\EndPreamble
CFG
(cd "$W/manual" && make4ht -u -c site.cfg manual.tex >make4ht.log 2>&1) || { tail -20 "$W/manual/make4ht.log"; exit 1; }
OUT="$ROOT/docs/manual"
rm -rf "$OUT"; mkdir -p "$OUT"
cd "$W/manual"
sed 's|<title></title>|<title>YAeHMOP BandFit: user manual</title>|' manual.html > "$OUT/index.html"; cp manual.css "$OUT/" ; cp -r gui_figs validation_figs "$OUT/"
cp manual*.png manual*.svg "$OUT/" 2>/dev/null || true
# images found through \graphicspath (assets/...) are referenced relative to the HTML: copy what it uses
python3 - "$OUT" <<'PY'
import re, shutil, sys
from pathlib import Path
out = Path(sys.argv[1]); h = Path("manual.html").read_text(encoding="utf-8")
for f in set(re.findall(r'<img\s[^>]*?src="([^"]+)"', h, flags=re.S)):
    g = f[3:] if f.startswith("../") else f          # ../assets/x.png -> assets/x.png inside the site folder
    if not (out / g).exists():
        if not Path(f).is_file():
            print("missing image:", f); continue
        (out / g).parent.mkdir(parents=True, exist_ok=True); shutil.copy(f, out / g)
(out / "index.html").write_text((out / "index.html").read_text(encoding="utf-8").replace('src="../assets/', 'src="assets/'), encoding="utf-8")
PY
touch "$ROOT/docs/.nojekyll"
echo "wrote $OUT/index.html"
