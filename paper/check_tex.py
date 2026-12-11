"""LaTeX kaynağı için bağımlılıksız yapısal denetçi (TeX kurulu değilken asgari güvence).

Denetimler: süslü parantez ve `$` dengesi, \\begin/\\end eşleşmesi, tanımsız \\ref/\\cref
etiketleri, eksik \\input/\\includegraphics dosyaları, tanımsız \\cite anahtarları, matematik
dışı `^`/`_` ve pdflatex'in (inputenc utf8 + T1) dizgileyemeyeceği unicode karakterler.

    python paper/check_tex.py            # main_tr.tex ve main_en.tex
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

PAPER = Path(__file__).resolve().parent
ALLOWED_NON_ASCII = set("ğĞıİşŞçÇöÖüÜâÂîÎûÛéÉ–—’‘“”…")


def expand(path: Path, seen: set[Path] | None = None) -> str:
    """\\input'ları özyinelemeli aç (yorumları at)."""
    seen = seen or set()
    if path.suffix != ".tex":
        path = path.with_suffix(".tex")
    if path in seen:
        return ""
    seen.add(path)
    out = []
    for line in path.read_text().splitlines():
        line = re.sub(r"(?<!\\)%.*$", "", line)
        m = re.search(r"\\input\{([^}]+)\}", line)
        if m:
            target = PAPER / m.group(1)
            if not target.with_suffix(".tex").exists() and not target.exists():
                out.append(f"%%MISSING_INPUT {m.group(1)}")
            else:
                line = line.replace(m.group(0), expand(target, seen))
        out.append(line)
    return "\n".join(out)


def strip_verbatim_math(text: str) -> list[tuple[str, bool]]:
    """Metni (parça, matematik_mi) parçalarına böl: $...$, \\[...\\], equation/align ortamları."""
    pieces: list[tuple[str, bool]] = []
    pattern = re.compile(
        r"(\\\[.*?\\\]|\$[^$]*\$|\\begin\{(equation|align|align\*|equation\*)\}.*?\\end\{\2\})",
        re.S,
    )
    pos = 0
    for m in pattern.finditer(text):
        pieces.append((text[pos : m.start()], False))
        pieces.append((m.group(0), True))
        pos = m.end()
    pieces.append((text[pos:], False))
    return pieces


def check(main: str) -> list[str]:
    errors: list[str] = []
    text = expand(PAPER / main)
    if "%%MISSING_INPUT" in text:
        errors += [f"eksik \\input: {m}" for m in re.findall(r"%%MISSING_INPUT (\S+)", text)]
    # süslü parantez dengesi
    depth = 0
    for i, ch in enumerate(text):
        if ch in "{}" and i > 0 and text[i - 1] == "\\":
            continue
        depth += {"{": 1, "}": -1}.get(ch, 0)
        if depth < 0:
            errors.append(f"fazla '}}' (konum {i}): …{text[max(0, i - 40) : i + 1]!r}")
            depth = 0
    if depth:
        errors.append(f"{depth} kapanmamış '{{'")
    # $ dengesi (\\$ hariç)
    dollars = len(re.findall(r"(?<!\\)\$", text))
    if dollars % 2:
        errors.append("tek sayıda '$' (kapanmamış matematik kipi)")
    # ortamlar
    stack: list[str] = []
    for m in re.finditer(r"\\(begin|end)\{([^}]+)\}", text):
        kind, env = m.groups()
        if kind == "begin":
            stack.append(env)
        elif not stack or stack.pop() != env:
            errors.append(f"\\end{{{env}}} eşleşmiyor")
    errors += [f"kapanmamış ortam: {e}" for e in stack]
    # etiketler ve atıflar
    labels = set(re.findall(r"\\label\{([^}]+)\}", text))
    for m in re.finditer(r"\\(?:ref|cref|Cref|eqref|autoref)\{([^}]+)\}", text):
        for key in m.group(1).split(","):
            if key.strip() not in labels:
                errors.append(f"tanımsız etiket: {key.strip()}")
    bib = set(re.findall(r"\\bibitem\{([^}]+)\}", text))
    for m in re.finditer(r"\\cite\{([^}]+)\}", text):
        for key in m.group(1).split(","):
            if key.strip() not in bib:
                errors.append(f"tanımsız kaynak: {key.strip()}")
    # görseller
    for m in re.finditer(r"\\includegraphics(?:\[[^]]*\])?\{([^}]+)\}", text):
        if not (PAPER / "figures" / m.group(1)).exists():
            errors.append(f"eksik görsel: figures/{m.group(1)}")
    # matematik dışı ^ _ ve unicode
    for chunk, is_math in strip_verbatim_math(text):
        if is_math:
            # \\text{...} metin kipidir: Türkçe harfler orada utf8 + T1 ile dizgilenir
            chunk = re.sub(r"\\text\{[^}]*\}", "", chunk)
            for ch in set(chunk):
                if ord(ch) > 127:
                    errors.append(f"matematik içinde ASCII dışı karakter: {ch!r}")
            continue
        cleaned = re.sub(
            r"\\(?:includegraphics(?:\[[^]]*\])?|input|label|ref|cref|Cref|eqref|cite|lean|texttt|"
            r"graphicspath|usepackage)\{[^}]*\}",
            "",
            chunk,
        )
        cleaned = re.sub(r"\\(?:newcommand|renewcommand|DeclarePairedDelimiter)[^\n]*", "", cleaned)
        cleaned = re.sub(r"\\[a-zA-Z@]+", "", cleaned)
        for m in re.finditer(r"(?<!\\)[\^_]", cleaned):
            ctx = cleaned[max(0, m.start() - 30) : m.start() + 10]
            if "\\lean" not in ctx and "texttt" not in ctx:
                errors.append(f"matematik dışı '{m.group(0)}': …{ctx!r}")
        for ch in set(chunk):
            if ord(ch) > 127 and ch not in ALLOWED_NON_ASCII:
                errors.append(f"pdflatex için sorunlu karakter: {ch!r}")
    return sorted(set(errors))


def main() -> int:
    total = 0
    for main in ("main_tr.tex", "main_en.tex"):
        errs = check(main)
        total += len(errs)
        print(f"{main}: {'temiz' if not errs else f'{len(errs)} sorun'}")
        for e in errs:
            print("   -", e)
    return 1 if total else 0


if __name__ == "__main__":
    sys.exit(main())
