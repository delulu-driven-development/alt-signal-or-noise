"""Build a self-contained, script-free reading edition from executed notebooks."""

import base64
from html import escape
from pathlib import Path
import re

import mistune
import nbformat

ROOT = Path(__file__).resolve().parents[2]
STYLE = """
*{box-sizing:border-box}
body{margin:0;background:#f4f7f8;color:#173249;font:17px/1.55 system-ui,sans-serif}
header{background:#173249;color:white;padding:40px max(6%,(100vw - 980px)/2)}
header p{color:#bfe2d9}nav{display:flex;flex-wrap:wrap;gap:8px 22px}
a{color:inherit;text-decoration-thickness:1px;text-underline-offset:4px}
main{margin:auto;max-width:1040px;padding:0 18px}
article{background:white;margin:28px 0;padding:clamp(16px,4vw,48px)}
h1{font-size:clamp(25px,4vw,36px);line-height:1.18}
h2{font-size:23px;margin:40px 0 12px;border-top:1px solid #d6e3e6;padding-top:22px}
img{display:block;width:100%;height:auto}
figure{margin:0;break-inside:avoid}
figcaption{border-left:4px solid #00796f;background:#eff8f6;padding:1px 18px}
div{overflow:auto}table{border-collapse:collapse;border:none;font-size:13px}
th,td{padding:6px;border:1px solid #d7e3e8;text-align:left}
th{background:#f3f7f8}article>a{color:#00796f}
@media print{article{break-before:page;padding:0}body{background:white;font-size:11pt}nav,article>a{display:none}h2{break-after:avoid}}
"""


def render():
    output = [
        '<!doctype html><html lang="ru"><meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width,initial-scale=1">',
        "<title>ALT · Signal or Noise?</title>",
        f"<style>{STYLE}</style>",
        '<header id="top"><p>ALT × KSE · Winter Omics Hackathon</p>',
        "<h1>Где длина гомополимера требует проверки?</h1>",
        "<p>Панель hg19 · Измерения, приоритеты проверки и границы интерпретации</p><nav>",
    ]
    chapters = ["Каталог", "Прочтения", "Модель", "Выводы ALT", "Сравнение ML"]
    for i, title in enumerate(chapters, 1):
        output.append(f'<a href="#c{i}">0{i} {title}</a>')
    output.append("</nav></header><main>")
    paths = sorted((ROOT / "notebooks").glob("0*.ipynb"))
    if len(paths) != len(chapters):
        raise ValueError("Missing notebook")

    def prose(s):
        return mistune.html(re.sub(r"\[([^\]]+)\]\(\.\./[^)]+\)", r"\1", s))

    for i, path in enumerate(paths, 1):
        output.append(f'<article id="c{i}">')
        count = 0
        for cell in nbformat.read(path, 4).cells:
            if cell.cell_type == "markdown":
                output.append(prose(cell.source))
                continue
            if cell.cell_type != "code":
                continue
            if cell.execution_count is None:
                raise ValueError(f"Not executed: {path}")
            pending = False
            for o in cell.outputs:
                if o.output_type in ("error", "stream"):
                    raise ValueError(f"Unexpected notebook output: {path}")
                data = o.data
                if "image/png" in data:
                    encoded = data["image/png"].replace("\n", "")
                    base64.b64decode(encoded, validate=True)
                    output.append(
                        f'<figure><img alt="{escape(chapters[i - 1])}" src="data:image/png;base64,{encoded}">'
                    )
                    pending = True
                    count += 1
                elif "text/markdown" in data:
                    text = prose(data["text/markdown"])
                    output.append(
                        f"<figcaption>{text}</figcaption></figure>" if pending else text
                    )
                    pending = False
                elif "text/html" in data:
                    output.append(
                        "<div>"
                        + re.sub(
                            r"<style.*?</style>", "", data["text/html"], flags=re.S
                        )
                        + "</div>"
                    )
            if pending:
                raise ValueError(f"Missing chart interpretation: {path}")
        if not count:
            raise ValueError(path)
        output.append('<a href="#top">К содержанию ↑</a></article>')
    output.append("</main></html>")
    contents = "\n".join(output)
    if any(
        s in contents
        for s in ("<script", "IonXpress_", "/Users/", "/home/", 'src="http')
    ):
        raise ValueError("Check embedded content")
    (ROOT / "results/ALT.html").write_text(contents, encoding="utf-8")


if __name__ == "__main__":
    render()
