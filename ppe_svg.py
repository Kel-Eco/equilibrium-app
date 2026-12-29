"""Protective-equipment signs: white symbol on a blue disc (the usual look of a mandatory-action sign), drawn for this app.

ppe_html(assessment) -> HTML. Hovering, tapping or tabbing to a sign opens its details; no script is needed.
"""
import html

W = 'stroke="#fff" stroke-width="3" stroke-linecap="round" stroke-linejoin="round"'
ART = {
    "goggles": f'<path d="M12 30 Q12 24 18 24 H46 Q52 24 52 30 V36 Q52 42 46 42 H40 Q36 42 34 38 Q32 35 30 38 Q28 42 24 42 H18 Q12 42 12 36 Z" fill="none" {W}/>'
               f'<path d="M12 31 L6 28 M52 31 L58 28" {W}/><path d="M19 30 L23 30 M39 30 L43 30" {W} stroke-opacity=".8"/>',
    "shield": f'<path d="M17 24 Q18 11 32 11 Q46 11 47 24" fill="none" {W}/><path d="M14 23 H50" {W}/>'
              f'<path d="M17 26 V40 Q19 53 32 54 Q45 53 47 40 V26 Z" fill="#fff" fill-opacity=".28" {W}/><path d="M25 33 V41" {W} stroke-opacity=".9"/>',
    "gloves": '<path d="M23 54 V41 L14 32 Q12 29 14.500 27.500 Q17 26 19.500 28.500 L24 33 V16 Q24 13 26.500 13 Q29 13 29 16 V27 H30.500 V12.500 Q30.500 9.500 33 9.500 '
              'Q35.500 9.500 35.500 12.500 V27 H37 V15 Q37 12 39.500 12 Q42 12 42 15 V28 H43.500 V20 Q43.500 17 46 17 Q48.500 17 48.500 20 V38 Q48.500 42 45 45 V54 Z" fill="#fff"/>'
              '<path d="M22 49 H46" stroke="#1258a8" stroke-width="2.500"/>',
    "coat": '<path d="M25 11 L32 20 L39 11 L48 15 L55 36 L48 39 L45 31 V54 H19 V31 L16 39 L9 36 L16 15 Z" fill="#fff"/>'
            '<path d="M32 20 V54" stroke="#1258a8" stroke-width="2"/><path d="M25 11 L23 21 L32 29 L41 21 L39 11" fill="none" stroke="#1258a8" stroke-width="2"/>'
            '<path d="M37 38 H43 M37 38 V44 H43 V38" fill="none" stroke="#1258a8" stroke-width="1.800"/><circle cx="29" cy="35" r="1.300" fill="#1258a8"/><circle cx="29" cy="43" r="1.300" fill="#1258a8"/>',
    "hood": f'<path d="M12 52 V20 L22 11 H42 L52 20 V52 Z" fill="none" {W}/><path d="M12 27 H52" {W}/>'
            '<path d="M27 52 V46 L22 52 Z M28.500 38 H35.500 M30 38 V43 L24.500 51 H39.500 L34 43 V38" fill="#fff" stroke="#fff" stroke-width="2" stroke-linejoin="round"/>'
            f'<path d="M32 34 V31 M32 22 V15 M28.500 18.500 L32 15 L35.500 18.500" fill="none" {W}/>',
    "heat": '<path d="M20 54 V38 Q13 33 13 28 Q13 24 16.500 24 Q19 24 21 28 V17 Q21 10 31 10 Q41 10 41 18 V40 L39 45 V54 Z" fill="#fff"/><path d="M20 47 H39" stroke="#1258a8" stroke-width="2.500"/>'
            f'<path d="M47 40 Q44 36 47 32 Q50 28 47 24 M53.500 38 Q50.500 34 53.500 30 Q56 26.500 53.500 23" fill="none" {W} />',
}
CSS = """<style>
.bk{position:relative;display:flex;align-items:flex-start;gap:4px}
.bk>svg{flex:1 1 0;min-width:0;height:auto}
.ppe{flex:0 0 66px;display:flex;flex-direction:column;gap:2px}
.ppe-h{font-size:12px;font-weight:700;text-align:center;line-height:1.2;margin-bottom:2px}
.ppe-i{width:66px;text-align:center;font-size:12px;line-height:1.15;cursor:help;outline:none;border-radius:8px;padding:3px 0}
.ppe-i svg{width:50px;height:50px;display:block;margin:0 auto 2px}
.ppe-i:hover,.ppe-i:focus{background:rgba(18,88,168,.12)}
.ppe-i:focus-visible{box-shadow:0 0 0 2px #1258a8}
.ppe-b{display:none;position:absolute;left:66px;right:0;top:0;z-index:60;text-align:left;background:#fff;color:#1c1c1c;border:1px solid #8aa9cc;
 border-radius:8px;padding:10px 12px;font-size:14px;line-height:1.4;box-shadow:0 6px 20px rgba(0,0,0,.22);cursor:auto;max-height:360px;overflow:auto}
.ppe:not(:hover) .ppe-i:focus .ppe-b,.ppe-i:hover .ppe-b{display:block}
.ppe-b p{margin:0 0 6px!important}.ppe-b .d{color:#b3261e;font-weight:600}.ppe-b .c{color:#8a5200;font-weight:600}.ppe-b .s{color:#555;font-size:12.5px;margin:0!important}
</style>"""


def ppe_html(a):
    """The column of signs that stands to the left of the beaker."""
    e = html.escape
    out = []
    for p in a["ppe"]:
        danger = p["level"] == "danger"
        ring = ('<circle cx="32" cy="32" r="33.5" fill="none" stroke="#c62828" stroke-width="4"/>' if danger else "")
        why = "".join(f'<p><span class="{"d" if i["level"] == "danger" else "c"}">{e(i["title"])}.</span> {e(i["text"])}</p>' for i in p["why"])
        out.append(f'<div class="ppe-i" tabindex="0" role="button" aria-label="{e(p["name"])}: details">'
                   f'<svg viewBox="-4 -4 72 72" xmlns="http://www.w3.org/2000/svg"><circle cx="32" cy="32" r="31" fill="#1258a8"/>{ring}'
                   f'<g transform="translate(5.8 5.8) scale(.82)">{ART[p["id"]]}</g></svg>{e(p["name"])}'
                   f'<div class="ppe-b"><p><b>{e(p["name"])}.</b> {e(p["about"])}</p>{why}<p class="s">{e(a["disclaimer"])}</p></div></div>')
    head = '<div class="ppe-h">Wear or use</div>' if out else ""
    return '<div class="ppe">' + head + "".join(out) + "</div>"


def beside(signs, svg):
    """Signs and beaker in one block. The column keeps its width when it is empty, so the beaker never jumps."""
    # one single line: Markdown ends an HTML block at a line holding </style>, and the animated beaker brings its own style sheet
    return " ".join((CSS + '<div class="bk">' + (signs or '<div class="ppe"></div>') + svg + "</div>").split("\n"))
