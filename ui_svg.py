"""Sketch graphics: 1500 mL beaker on a stir plate, thermometer, and the add-and-mix animation.

beaker_svg(...) returns one inline SVG string. With anim=None it draws the settled state. With an anim
record (from Beaker.last_add) the same picture is drawn with a short CSS animation:
  0.0-1.5 s  a scoop (solids) or small graduated cylinder (liquids) pours into the beaker
  1.5-3.4 s  crystals dissolve / the plume spreads, streaks swirl in the stir-bar current, the level rises and
             the thermometer column moves to its new value
The animation plays once, when the SVG is first inserted. Colours are neutral until colour modelling exists.
"""
import math
import random

D = 3.4                                    # animation length, seconds
X0, X1, YTOP, YBOT, CX = 60, 240, 30, 330, 150
TUBE_TOP, TUBE_BOT, TX = 50, 320, 335


def thermo_scale(T, T0):
    lo = math.floor((min(T, T0) - 4) / 5.0) * 5
    hi = math.ceil((max(T, T0) + 4) / 5.0) * 5
    if hi - lo < 20:
        hi = lo + 20
    return lo, hi


def _ty(T, lo, hi):
    return TUBE_BOT - max(0.0, min(1.0, (T - lo) / (hi - lo))) * (TUBE_BOT - TUBE_TOP)


def _size_solid(g):
    return ("pinch", 0.75, 6) if g < 0.5 else (("scoop", 1.0, 14) if g <= 10 else ("spatula-full", 1.35, 26))


def beaker_svg(volume_mL, salinity, T, T0, capacity=1500.0, anim=None, stirring=True):
    frac = min(volume_mL / capacity, 1.0)
    ylev = YBOT - frac * (YBOT - YTOP)
    shade = int(235 - min(salinity, 40) * 1.2)
    liquid = f"rgb({shade - 60},{shade - 20},{min(255, shade + 15)})" if volume_mL > 0 else "none"
    lo, hi = thermo_scale(T, T0)
    yT = _ty(T, lo, hi)

    # ---------------- static parts: ticks, thermometer scale
    ticks = ""
    for v in range(50, int(capacity) + 1, 50):
        y = YBOT - (v / capacity) * (YBOT - YTOP)
        major = v % 250 == 0
        ticks += f'<line x1="{X0}" y1="{y:.1f}" x2="{X0 + (16 if major else 8)}" y2="{y:.1f}" stroke="#444" stroke-width="1"/>'
        if major:
            ticks += f'<text x="{X0 + 20}" y="{y + 3.5:.1f}" font-size="10" fill="#444">{v}</text>'
    step = 5 if hi - lo <= 30 else 10
    tticks = ""
    for t in range(int(lo), int(hi) + 1, step):
        y = _ty(t, lo, hi)
        tticks += f'<line x1="{TX - 9}" y1="{y:.1f}" x2="{TX - 6}" y2="{y:.1f}" stroke="#444"/>' \
                  f'<text x="{TX + 10}" y="{y + 3.5:.1f}" font-size="9" fill="#444">{t}</text>'
    # while the animation plays, the printed numbers still show the state before the addition
    T_txt = anim["T_before"] if anim else T
    V_txt = anim["v_before"] if anim else volume_mL
    delta = T_txt - T0
    dcol = "#b3261e" if delta > 0.005 else ("#1c5fb0" if delta < -0.005 else "#555")

    css = ""
    extra = ""             # animated overlay elements
    liq_cls = col_cls = bar_cls = ""
    if anim and volume_mL > 0:
        rnd = random.Random(anim["id"])
        r0 = max(0.04, min(1.0, anim["v_before"] / max(anim["v_after"], 1e-9)))
        # the level rises from the old volume to the new one
        liq_cls = ' class="ba-liq"'
        h_old = max(2.0, 326 - _ty(anim["T_before"], lo, hi))
        h_new = max(2.0, 326 - yT)
        col_cls = ' class="ba-col"'
        css = f"""<style>
.ba-liq{{transform-box:fill-box;transform-origin:50% 100%;animation:ba-rise {D}s ease-in-out both}}
@keyframes ba-rise{{0%,40%{{transform:scaleY({r0:.4f})}}85%,100%{{transform:scaleY(1)}}}}
.ba-col{{transform-box:fill-box;transform-origin:50% 100%;animation:ba-th {D}s ease-in-out both}}
@keyframes ba-th{{0%,55%{{transform:scaleY({h_old / h_new:.4f})}}95%,100%{{transform:scaleY(1)}}}}
.ba-scoop{{animation:ba-scoopmove {D}s ease-in-out both}}
@keyframes ba-scoopmove{{0%{{transform:translate(440px,40px) rotate(0deg)}}18%{{transform:translate(165px,14px) rotate(0deg)}}
 32%{{transform:translate(165px,14px) rotate(-62deg)}}50%{{transform:translate(165px,14px) rotate(-62deg)}}
 68%{{transform:translate(440px,40px) rotate(0deg)}}100%{{transform:translate(440px,40px) rotate(0deg)}}}}
.ba-pile{{animation:ba-pile {D}s linear both}}@keyframes ba-pile{{0%,32%{{opacity:1}}36%,100%{{opacity:0}}}}
.ba-cr{{animation:ba-fall {D}s ease-in both;animation-delay:var(--dl)}}
@keyframes ba-fall{{0%,31%{{transform:translate(var(--x0),38px);opacity:0}}33%{{opacity:1}}
 50%{{transform:translate(var(--x1),var(--ys));opacity:1}}78%{{transform:translate(var(--x1),var(--ye)) scale(.5);opacity:.7}}
 100%{{transform:translate(var(--x1),var(--ye)) scale(0);opacity:0}}}}
.ba-pos{{animation:ba-cylmove {D}s ease-in-out both}}
@keyframes ba-cylmove{{0%{{transform:translate(440px,60px)}}18%,60%{{transform:translate(140px,12px)}}78%,100%{{transform:translate(440px,60px)}}}}
.ba-tilt{{animation:ba-tilt {D}s ease-in-out both}}
@keyframes ba-tilt{{0%,22%{{transform:rotate(0deg)}}38%,58%{{transform:rotate(-75deg)}}72%,100%{{transform:rotate(0deg)}}}}
.ba-lvl{{transform-box:fill-box;transform-origin:50% 100%;animation:ba-drain {D}s ease-in both}}
@keyframes ba-drain{{0%,36%{{transform:scaleY(1)}}58%,100%{{transform:scaleY(0.02)}}}}
.ba-stream{{transform-box:fill-box;transform-origin:50% 0%;animation:ba-str {D}s ease-in both}}
@keyframes ba-str{{0%,36%{{transform:scaleY(0);opacity:0}}42%{{transform:scaleY(1);opacity:.8}}58%{{transform:scaleY(1);opacity:.8}}66%,100%{{transform:scaleY(1);opacity:0}}}}
.ba-lab{{animation:ba-lab {D}s linear both}}@keyframes ba-lab{{0%,16%{{opacity:0}}22%,56%{{opacity:1}}66%,100%{{opacity:0}}}}
.ba-plume{{transform-box:fill-box;transform-origin:50% 50%;animation:ba-plume {D}s ease-out both}}
@keyframes ba-plume{{0%,46%{{transform:scale(.2);opacity:0}}54%{{opacity:.55}}100%{{transform:scale(3.6);opacity:0}}}}
.ba-flow{{animation:ba-op {D}s linear both,ba-fl 1.1s linear infinite}}
@keyframes ba-op{{0%,50%{{opacity:0}}65%{{opacity:.7}}100%{{opacity:0}}}}@keyframes ba-fl{{to{{stroke-dashoffset:-60}}}}
</style>"""
        kind, amt = anim["kind"], anim["amount"]
        ymid = (ylev + YBOT) / 2
        if kind == "solid":
            _, k, n = _size_solid(amt)
            pile = "".join(f'<circle cx="{rnd.uniform(-14, 14):.1f}" cy="{rnd.uniform(-6, -1):.1f}" r="{rnd.uniform(2.5, 4):.1f}" '
                           f'fill="#fff" stroke="#999"/>' for _ in range(max(4, n // 2)))
            extra += (f'<g class="ba-scoop"><g transform="scale({k})"><path d="M-22,0 L22,0 Q22,17 0,17 Q-22,17 -22,0 Z" '
                      f'fill="#cfd3d6" stroke="#333" stroke-width="1.5"/><path d="M22,-1 L80,-22" stroke="#555" stroke-width="5" '
                      f'stroke-linecap="round"/><g class="ba-pile">{pile}</g></g></g>')
            for _ in range(n):
                x0 = 146 + rnd.uniform(-5, 5)
                x1 = CX + rnd.uniform(-22, 22)
                ys = ylev - 6
                ye = min(YBOT - 12, ylev + rnd.uniform(25, 70))
                sz = rnd.uniform(2.2, 4.2) * (0.8 if kind == "solid" and amt < 0.5 else 1)
                extra += (f'<rect class="ba-cr" x="-{sz / 2:.1f}" y="-{sz / 2:.1f}" width="{sz:.1f}" height="{sz:.1f}" fill="#fff" '
                          f'stroke="#888" style="--x0:{x0:.0f}px;--x1:{x1:.0f}px;--ys:{ys:.0f}px;--ye:{ye:.0f}px;--dl:{rnd.uniform(0, .25):.2f}s"/>')
            extra += (f'<circle class="ba-plume" cx="{CX}" cy="{min(ylev + 30, YBOT - 20):.0f}" r="9" fill="#fff" opacity="0"/>')
        else:
            cap = 10 if amt <= 10 else (25 if amt <= 25 else 100)
            w, h = {10: (12, 62), 25: (16, 82), 100: (24, 120)}[cap]
            f = min(1.0, amt / cap)
            gr = "".join(f'<line x1="{w - (6 if i % 5 == 0 else 3)}" y1="{h - i * h / 10:.1f}" x2="{w}" y2="{h - i * h / 10:.1f}" '
                         f'stroke="#555" stroke-width=".8"/>' for i in range(1, 10))
            extra += (f'<g class="ba-pos"><g class="ba-tilt">'
                      f'<rect x="0" y="0" width="{w}" height="{h}" rx="2" fill="#fff" fill-opacity=".35" stroke="#333" stroke-width="1.5"/>'
                      f'<rect class="ba-lvl" x="1" y="{h * (1 - f):.1f}" width="{w - 2}" height="{h * f:.1f}" fill="#9db7d1" fill-opacity=".85"/>'
                      f'{gr}</g>'
                      f'<rect class="ba-stream" x="-1.5" y="0" width="3" height="{max(4, ylev - 12):.0f}" fill="#9db7d1"/>'
                      f'<text class="ba-lab" x="{w / 2:.0f}" y="-6" font-size="11" text-anchor="middle" fill="#222">{amt:.4g} mL</text></g>')
            extra += (f'<circle class="ba-plume" cx="140" cy="{ylev + 8:.0f}" r="6" fill="#7aa3c9" opacity="0"/>')
        # streaks in the stir-bar current, drawn inside the liquid
        extra += (f'<clipPath id="ba-clip"><rect x="{X0 + 2}" y="{ylev:.1f}" width="{X1 - X0 - 4}" height="{YBOT - 2 - ylev:.1f}"/></clipPath>'
                  f'<g clip-path="url(#ba-clip)">' + "".join(
                      f'<ellipse class="ba-flow" cx="{CX}" cy="{ymid:.0f}" rx="{rx}" ry="{ry}" fill="none" stroke="#fff" '
                      f'stroke-width="3" stroke-dasharray="14 46" style="animation-delay:0s,{dl}s"/>'
                      for rx, ry, dl in ((60, 18, 0), (42, 12, .3), (26, 8, .6))) + '</g>')

    bar = ""
    if volume_mL > 0:
        spin = f'<animateTransform attributeName="transform" type="rotate" from="0 {CX} 318" to="360 {CX} 318" dur="0.8s" repeatCount="indefinite"/>' if stirring else ""
        bar = f'<g><rect x="132" y="314" width="36" height="8" rx="4" fill="#fafafa" stroke="#333"/>{spin}</g>'
    water = (f'<rect{liq_cls} x="{X0 + 2}" y="{ylev:.1f}" width="{X1 - X0 - 4}" height="{YBOT - 2 - ylev:.1f}" fill="{liquid}" opacity="0.85"/>'
             if volume_mL > 0 else "")
    label = f'<text x="{CX}" y="{max(ylev - 7, 22):.1f}" text-anchor="middle" font-size="12" fill="#222">{V_txt:.0f} mL</text>'

    return f"""{css}<svg viewBox="0 -40 380 480" width="100%" style="max-width:420px" xmlns="http://www.w3.org/2000/svg">
  <rect x="25" y="338" width="250" height="60" rx="8" fill="#9aa0a6" stroke="#333"/>
  <circle cx="250" cy="368" r="9" fill="#555"/><rect x="45" y="358" width="60" height="20" rx="3" fill="#d0d3d6" stroke="#333"/>
  <text x="75" y="372" font-size="10" text-anchor="middle" fill="#222">STIR</text>
  {water}
  <path d="M{X0},{YTOP} L{X0},{YBOT} Q{X0},{YBOT + 6} {X0 + 8},{YBOT + 6} L{X1 - 8},{YBOT + 6} Q{X1},{YBOT + 6} {X1},{YBOT} L{X1},{YTOP}"
        fill="none" stroke="#222" stroke-width="3"/>
  <line x1="{X0 - 8}" y1="{YTOP}" x2="{X0}" y2="{YTOP}" stroke="#222" stroke-width="3"/>
  <text x="{CX}" y="418" text-anchor="middle" font-size="11" fill="#444">{capacity:.0f} mL beaker</text>
  {ticks}{bar}{label}
  <!-- thermometer: solution temperature (approximate, adiabatic) -->
  <rect x="{TX - 6}" y="{TUBE_TOP - 4}" width="12" height="{TUBE_BOT - TUBE_TOP + 12}" rx="6" fill="#fff" fill-opacity=".6" stroke="#333" stroke-width="1.5"/>
  <circle cx="{TX}" cy="{TUBE_BOT + 16}" r="11" fill="#d33" stroke="#333" stroke-width="1.5"/>
  <rect{col_cls} x="{TX - 2.5}" y="{yT:.1f}" width="5" height="{326 - yT:.1f}" fill="#d33"/>
  {tticks}
  <text x="{TX}" y="378" text-anchor="middle" font-size="12" font-weight="600" fill="#222">{T:.1f} °C</text>
  <text x="{TX}" y="392" text-anchor="middle" font-size="10" fill="{dcol}">{delta:+.2f} K</text>
  {extra}
</svg>"""
