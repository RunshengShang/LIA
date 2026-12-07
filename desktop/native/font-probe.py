"""Development-only font preflight. This is not Chromium fallback QA."""

import json, subprocess, unicodedata
from PIL import ImageFont, features
from fontTools.ttLib import TTFont

PROBES = {
    "bn": ("ফলাফল খুলুন", "ltr"),
    "gu": ("પરિણામ ખોલો", "ltr"),
    "my": ("ရလဒ်ကို ဖွင့်ပါ", "ltr"),
    "pa": ("ਨਤੀਜਾ ਖੋਲ੍ਹੋ", "ltr"),
    "ar": ("افتح النتيجة", "rtl"),
    "ur": ("نتیجہ کھولیں", "rtl"),
    "ja": ("結果を開く", "ltr"),
}
assert features.check("raqm"), "Pillow needs libraqm for shaping tests"
result = []
for tag, (phrase, direction) in PROBES.items():
    needed = {ord(c) for c in unicodedata.normalize("NFC", phrase) if not c.isspace()}
    lines = subprocess.check_output(
        ["fc-match", "-s", "-f", "%{file}\t%{index}\t%{family}\n", "sans-serif:lang=" + tag],
        text=True,
    ).splitlines()
    for line in lines:
        name, index, family = line.split("\t", 2)
        if not name.lower().endswith((".ttf", ".otf", ".ttc", ".otc")):
            continue
        index = int(index or "0") & 0xFFFF
        font = TTFont(name, fontNumber=index, lazy=True)
        try:
            cmap = font.getBestCmap() or {}
            if not needed.issubset(cmap):
                continue
        finally:
            font.close()
        face = ImageFont.truetype(name, 24, index=index, layout_engine=ImageFont.Layout.RAQM)
        mask = face.getmask(phrase, direction=direction, language=tag)
        assert mask.getbbox() and face.getlength(phrase, direction=direction, language=tag) > 0
        result.append(dict(locale=tag, direction=direction, face=family, script_probe=phrase))
        break
    else:
        result.append(dict(locale=tag, direction=direction, face=None, script_probe=phrase))
print(json.dumps(result, ensure_ascii=False, indent=2))
if any(row["face"] is None for row in result):
    raise SystemExit(1)
