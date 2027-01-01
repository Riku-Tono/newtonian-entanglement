"""Make two offline, script-free trail pages from the bilingual field notes."""

import html
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "trails"
SECTIONS = ("overview", "blue", "green", "red", "summit")
LABELS = {
    "ja": ("全体図", "青の道", "緑の道", "赤の道", "天文台と島"),
    "en": ("Trail map", "Blue", "Green", "Red", "Observatory & island"),
}
STYLE = """
*{box-sizing:border-box}
body{margin:0;background:#faf8ef;color:#233b35;font:17px/1.8 system-ui,'Yu Gothic',sans-serif}
main{max-width:1000px;margin:auto;padding:0 4% 50px}a{color:#126358;text-underline-offset:4px}
nav{position:sticky;top:0;z-index:2;display:flex;align-items:center;justify-content:center;gap:clamp(5px,2vw,22px);padding:12px 5px;background:#fffdf6f7;border-bottom:1px solid #dad9ca;font-weight:700;font-size:clamp(12px,2vw,16px)}
nav a{white-space:nowrap;text-decoration:none;border-bottom:3px solid var(--ink,#215643)}
.blue,#blue{--ink:#1d5a91}.green,#green{--ink:#25692c}.red,#red{--ink:#a93426}.summit,#summit{--ink:#795419}
section{scroll-margin-top:68px;padding:1em 0 1.1em}section+section{border-top:1px solid #d6d8ca}
h1,h2{margin:.2em 0 .45em;color:var(--ink,#184f35);line-height:1.35;text-wrap:balance}
h1{font-size:clamp(27px,4vw,41px)}h2{font-size:clamp(23px,3vw,31px)}
p{max-width:79ch;margin:.85em auto}h1+p{font-size:.9em;margin-left:0}strong{color:var(--ink,#184f35)}
figure{position:relative;margin:1em auto}img{display:block;width:100%;height:auto;border-radius:14px}
.spot{position:absolute;display:block;border-radius:12px}.spot:hover,.spot:focus-visible{outline:4px solid #fff;box-shadow:0 0 0 8px var(--ink,#86600c)}
small{display:block;color:#486452;font-weight:650;text-align:center}
@media(max-width:540px){nav{flex-wrap:wrap}main{padding:0 14px 40px}body{font-size:16px}}
@media print{nav,small{display:none}section{break-before:page}section:first-child{break-before:auto}img{max-height:46vh;width:auto;max-width:100%;margin:auto}body{font:11pt/1.4 sans-serif}}
"""


def inline(line):
    # The two guides use only links, emphasis and numeric exponents.
    line = html.escape(line)
    line = re.sub(r"&lt;sup&gt;([.\d]+)&lt;/sup&gt;", r"<sup>\1</sup>", line)
    line = re.sub(r"\*\*(.*?)\*\*", r"<strong>\1</strong>", line)
    line = line.replace("(README.md)", "(index.html)").replace("(README_ja.md)", "(index_ja.html)")
    return re.sub(r"\[([^]]+)\]\(([^)]+)\)", r'<a href="\2">\1</a>', line)


def page(lang):
    ja = lang == "ja"
    names = LABELS[lang]
    md = (ROOT / ("README_ja.md" if ja else "README.md")).read_text(encoding="utf-8")
    blocks = re.split(r"(?m)^##? ", md)[1:]
    if len(blocks) != len(SECTIONS):
        raise ValueError("Expected a map, three trails and the observatory")
    title = html.escape(blocks[0].splitlines()[0])
    parts = [f'<!doctype html><html lang="{lang}"><meta charset="utf-8">',
             '<meta name="viewport" content="width=device-width, initial-scale=1">',
             f'<title>{title}</title><style>{STYLE}</style><body><nav>']
    for key, name in zip(SECTIONS, names):
        parts.append(f'<a class="{key}" href="#{key}">{name}</a>')
    parts.append('<a href="index.html" lang="en">EN</a>' if ja else
                 '<a href="index_ja.html" lang="ja">日本語</a>')
    parts.append("</nav><main>")
    for key, block in zip(SECTIONS, blocks):
        heading, *lines = block.strip().splitlines()
        level = 1 if key == "overview" else 2
        parts.append(f'<section id="{key}"><h{level}>{inline(heading)}</h{level}>')
        for line in filter(None, lines):
            image = re.fullmatch(r"!\[(.*?)\]\((.*?)\)", line)
            if not image:
                parts.append(f'<p>{inline(line.removeprefix("- "))}</p>')
                continue
            alt, path = map(html.escape, image.groups())
            tip = ("全体図の看板を選んで散歩道へ。画像はクリックで原寸表示。" if ja else
                   "Choose a sign to visit a trail. Click the picture to see it full size.")
            if key == "overview":
                parts.append(f"<small>{tip}</small>")
            parts.append(f'<figure><a href="{path}"><img alt="{alt}" src="{path}"></a>')
            if key == "overview":
                # Percentage positions on the two matching overview paintings.
                for idx, x, y, w, h in [(1, 8, 35, 25, 15), (2, 36, 35, 27, 15),
                                        (3, 66, 35, 30, 15), (4, 11, 79, 40, 15),
                                        (4, 69, 79, 27, 15)]:
                    tag = SECTIONS[idx]
                    parts.append(f'<a class="spot {tag}" href="#{tag}" aria-label="{names[idx]}" '
                                 f'style="left:{x}%;top:{y}%;width:{w}%;height:{h}%"></a>')
            parts.append("</figure>")
        parts.append("</section>")
    parts.append("</main></body></html>\n")
    return "\n".join(parts).encode()


if __name__ == "__main__":
    for language, filename in (("en", "index.html"), ("ja", "index_ja.html")):
        (ROOT / filename).write_bytes(page(language))
