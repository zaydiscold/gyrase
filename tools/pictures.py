"""Draw the pictures in docs/images, each for a light and a dark page.

usage: python pictures.py GYRASE

The numbers of the charts are the ones in docs/benchmarks.md. The terminal shows what GYRASE prints now.
"""
import html, math, os, subprocess, sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SANS = "-apple-system,BlinkMacSystemFont,'Segoe UI',Helvetica,Arial,sans-serif"
MONO = "ui-monospace,SFMono-Regular,Menlo,Consolas,'Liberation Mono',monospace"
THEMES = {
    "light": dict(ink="#1b1214", soft="#6d6064", bar="#b7a9ad", ours="#d9122f", ground="#ffffff"),
    "dark": dict(ink="#f6eeee", soft="#a99ea1", bar="#64545a", ours="#ff2f4a", ground="#0d1117"),
}


def save(name, theme, width, height, body):
    with open(f"{HERE}/docs/images/{name}-{theme}.svg", "w") as f:
        f.write(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}">{body}</svg>\n')


def seconds(x): return f"{x:.2f} s" if x < 10 else f"{x:,.0f} s"


def times(x):
    """Two digits, which is as much as a race can tell."""
    if x < 9.5: return f"{x:.1f}x".replace(".0x", "x")
    unit = 10 ** (math.floor(math.log10(x)) - 1)
    return f"{round(x / unit) * unit:,}x"


def bars(name, title, rows, show=seconds, word="as long"):
    """One bar for each (label, value); the first is ours. Bars start at the same place and share one scale."""
    left, right, step, top = 220, 1200, 62, 92
    most = max(v for _, v in rows)
    for theme, c in THEMES.items():
        out = [f'<text x="0" y="44" font-family="{SANS}" font-size="40" font-weight="700" letter-spacing="-.8" fill="{c["ink"]}">{html.escape(title)}</text>']
        for i, (label, value) in enumerate(rows):
            y, long, mine = top + i * step, max(3, (right - left) * value / most), i == 0
            fill, ink = (c["ours"], c["ours"]) if mine else (c["bar"], c["ink"])
            curve = min(4, long / 2)
            out.append(f'<text x="0" y="{y + 32}" font-family="{SANS}" font-size="28" font-weight="{700 if mine else 500}" fill="{ink}">{label}</text>')
            out.append(f'<path fill="{fill}" d="M{left} {y}h{long - curve:.1f}a{curve} {curve} 0 0 1 {curve} {curve}v{44 - 2 * curve}a{curve} {curve} 0 0 1 -{curve} {curve}h-{long - curve:.1f}z"/>')
            note = "" if mine else f'<tspan font-weight="400" fill="INK" dx="12">{times(value / rows[0][1])} {word}</tspan>'
            inside = long > 420 and not mine
            shade = ("#1b1214" if theme == "light" else "#ffffff") if inside else c["ink"]
            soft = shade if inside else c["soft"]
            place = f'x="{left + long - 18:.0f}" text-anchor="end"' if inside else f'x="{left + long + 14:.0f}"'
            out.append(f'<text {place} y="{y + 32}" font-family="{SANS}" font-size="28" font-weight="700" fill="{c["ours"] if mine else shade}">{show(value)}{note.replace("INK", soft)}</text>')
        save(name, theme, 1200, top + len(rows) * step, "".join(out))


def terminal(name, command, text):
    lines = text.rstrip("\n").split("\n")
    size, step, pad = 20, 30, 34
    wide = max(map(len, lines)) * size * .6021 + 2 * pad
    high = (len(lines) + 2) * step + pad + 40
    shades = {"light": ("#fbf7f7", "#e6dbdd", "#1b1214", "#8c7d81", "#d9122f"), "dark": ("#160f11", "#3a2c30", "#f0e6e7", "#968a8d", "#ff4059")}
    for theme, (ground, edge, ink, soft, red) in shades.items():
        out = [f'<rect x="1" y="1" width="{wide - 2:.0f}" height="{high - 2}" rx="14" fill="{ground}" stroke="{edge}" stroke-width="2"/>']
        out += [f'<circle cx="{pad + i * 24}" cy="30" r="7" fill="{edge}"/>' for i in range(3)]
        def row(y, parts):
            spans = "".join(f'<tspan fill="{fill}"{" font-weight=" + chr(34) + "700" + chr(34) if fill == red else ""}>{html.escape(t)}</tspan>' for t, fill in parts if t)
            out.append(f'<text xml:space="preserve" x="{pad}" y="{y}" font-family="{MONO}" font-size="{size}">{spans}</text>')
        y = pad + 46
        row(y, [("$ ", soft), (command, ink)])
        for i, line in enumerate(lines):
            y += step
            if i == 0: y += step // 2
            here = line.lstrip()[:1].isdigit() and len(line.split()) == 3
            other = next((near for near in lines[i + 1:i + 2] + lines[i - 1:i] if near and set(near) <= set("|+ ")), "")
            if here and other:
                parts = []
                for k, ch in enumerate(line):
                    fill = red if k < len(other) and other[k] == "|" else soft if k < 8 or k >= len(line.rstrip("0123456789").rstrip()) else ink
                    if parts and parts[-1][1] == fill: parts[-1] = (parts[-1][0] + ch, fill)
                    else: parts.append((ch, fill))
                row(y, parts)
            else: row(y, [(line, soft if set(line) <= set("|+ ") or line.startswith("score") else ink)])
        save(name, theme, round(wide), high, "".join(out))


def drop(size, x=0, y=0):
    """The logo: a drop of blood with two strands of DNA crossing inside it."""
    k = size / 100
    strands = []
    for turn in (0, math.pi):
        points = [(50 + 15 * math.sin(t / 60 * 2 * math.pi * 1.25 + turn), 28 + t) for t in range(0, 61, 2)]
        strands.append("M" + "L".join(f"{a:.1f} {b:.1f}" for a, b in points))
    rungs = "".join(f"M{50 - w:.1f} {28 + t}H{50 + w:.1f}" for t in range(4, 60, 7) if (w := abs(15 * math.sin(t / 60 * 2 * math.pi * 1.25))) > 5)
    return (f'<g transform="translate({x} {y}) scale({k})"><path fill="#e8142f" d="M50 3C50 3 15 42 15 64a35 33 0 0 0 70 0C85 42 50 3 50 3z"/>'
            f'<g fill="none" stroke="#fff" stroke-linecap="round" stroke-linejoin="round"><path stroke-width="2.6" opacity=".6" d="{rungs}"/><path stroke-width="4.6" d="{strands[0]}{strands[1]}"/></g></g>')


gyrase = os.path.abspath(sys.argv[1])
with open(f"{HERE}/docs/images/logo.svg", "w") as f: f.write(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 100" width="100" height="100">{drop(100)}</svg>\n')
bars("search", "Searching 576,073 proteins for hemoglobin", [("gyrase", .029), ("SWIPE", .151), ("BLAST", .179)])
bars("long", "The same for a protein nine times as long, EGFR", [("gyrase", .108), ("BLAST", .611), ("SWIPE", 1.153)])
bars("work", "Processor time for the same search, EGFR", [("gyrase", 1.00), ("BLAST", 5.16), ("SWIPE", 14.42)], word="as much")
bars("clean", "Finding the misfits among 4,000 aligned sequences", [("gyrase", .019), ("pytrimal", 12.1), ("trimAl", 193)])
command = "search --view -n 1 examples/hba_human.fa examples/globins.fa"
terminal("terminal", "gyrase " + command, subprocess.run([gyrase, *command.split()], cwd=HERE, check=True, capture_output=True, text=True).stdout)
