"""Create a portable, offline copy of the L8 report from local text and figures."""
from base64 import b64encode
from html.parser import HTMLParser
from markdown_it import MarkdownIt
from .reconstruct import ROOT, OUT

style = """
body{margin:3rem auto;max-width:940px;padding:0 5%;font:17px/1.55 system-ui;color:#193246}
h1,h2{line-height:1.18;letter-spacing:-.025em;color:#103347}
h1{font-size:2.45em}h2{margin-top:2em;border-top:2px solid #147971;padding-top:.55em}
a{color:#05665e}strong{color:#084c50}code{background:#ecf4f4;padding:.08em .2em}
img{width:100%;height:auto;display:block}em{font-size:.91em;color:#41576b}
table{border-collapse:collapse;width:100%;font-size:.9em;font-variant-numeric:tabular-nums}
td,th{padding:.44em .5em;border-bottom:1px solid #cfdbdf}th{background:#143447;color:white}
tbody tr:nth-child(even){background:#f3f7f8}tbody tr:nth-child(3),tbody tr:nth-child(8){background:#dff3ed}
li{margin:.6em 0} @media(max-width:680px){table{display:block;overflow:auto}body{font-size:15px}}
@media print{body{font-size:10pt;margin:0;max-width:none}table,img,tr{break-inside:avoid}h2{break-after:avoid}}
"""
body = MarkdownIt().enable("table").render((ROOT / "REPORT.md").read_text(encoding="utf8"))


class Assets(HTMLParser):
    def handle_starttag(self, tag, attrs):
        global body
        if tag == "img":
            path = dict(attrs)["src"]
            file = (ROOT / path).resolve()
            assert file.parent == OUT and file.suffix == ".png"
            encoded = b64encode(file.read_bytes()).decode()
            body = body.replace('src="'+path+'"', 'src="data:image/png;base64,'+encoded+'"')


Assets().feed(body)
assert body.count("data:image/png") == 5 and body.count("<tbody>") == 1
page = ('<!doctype html><html lang="en"><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        '<title>L8 | Newt-eye OCT angiography</title><style>'+style+'</style><body>'+body+'</body></html>')
(ROOT / "L8_report.html").write_text(page, encoding="utf8")
