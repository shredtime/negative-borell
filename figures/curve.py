"""Draw the projection values in the README using only the standard library.

The truncation estimate controls the series tail in exact arithmetic. The plot
uses ordinary floating point and has no role in the proof. See GUIDE.md.
"""

from math import fsum, gamma
from pathlib import Path


def projection(k, s):
    """Positive-correlation stability of the normalized k-coordinate map."""
    if k not in (5, 10, 20) or not 0 <= s <= 1:
        raise ValueError("Expected k in {5, 10, 20} and s in [0, 1].")
    if s in (0, 1):
        return s
    factor = 2 * (gamma((k + 1) / 2) / gamma(k / 2)) ** 2 / k
    z = s * s
    terms = [1.0]
    while True:
        n = len(terms) - 1
        nxt = terms[-1] * z * (n + 0.5) ** 2 / ((n + 1) * (n + 1 + k / 2))
        if nxt <= 1e-14 * (1 - z):
            break
        terms.append(nxt)
    return factor * s * fsum(terms)


def draw():
    left, right, top, bottom = 91, 1055, 109, 392
    teal, blue, ochre = "#00776d", "#365cb0", "#ad551c"
    ink, muted = "#142f43", "#465f71"

    def x(s):
        return left + (right - left) * s

    def y(value):
        return bottom - value * (bottom - top) / 0.05

    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="485" '
        'viewBox="0 0 1100 485" role="img" aria-labelledby="title description">',
        '<title id="title">The gap above the Hermite lower bound</title>',
        '<desc id="description">For negative input correlation of magnitude s, '
        "the difference s minus f sub k of s is zero at both endpoints. "
        "The highest curve has five outputs, the middle ten and the lowest twenty. "
        "The region beyond three fifths is shaded.</desc>",
        '<rect width="1100" height="485" rx="18" fill="#f7fafb"/>',
        '<g font-family="Arial, Helvetica, sans-serif">',
    ]

    def label(a, b, text, size=19, color=muted, anchor="start", weight=400):
        out.append(
            f'<text x="{a:.2f}" y="{b:.2f}" font-size="{size}" font-weight="{weight}" '
            f'text-anchor="{anchor}" fill="{color}">{text}</text>'
        )

    def line(a, b, c, d, stroke, width, dash=""):
        attr = f' stroke-dasharray="{dash}"' if dash else ""
        out.append(
            f'<line x1="{a:.2f}" y1="{b:.2f}" x2="{c:.2f}" y2="{d:.2f}" '
            f'stroke="{stroke}" stroke-width="{width}"{attr}/>'
        )

    label(40, 48, "The gap above the Hermite bound", 30, ink, weight=700)
    label(41, 80, "Minimum noise stability at correlation −s, measured relative to −s", 19)
    out.append(
        f'<rect x="{x(0.6):.2f}" y="{top}" width="{right-x(0.6):.2f}" '
        f'height="{bottom-top}" fill="#e2f1ee"/>'
    )
    for n in range(6):
        b = y(n / 100)
        label(left - 14, b + 6, f"{n / 100:.2f}", anchor="end")
        line(left, b, right, b, "#c4d4d9" if n else "#8ca5af", 1.2 if n else 1.8)
        a = x(n / 5)
        line(a, bottom, a, bottom + 6, "#8ca5af", 1.5)
        label(a, bottom + 31, f"{n / 5:.1f}", anchor="middle")
    line(x(0.6), top, x(0.6), bottom, "#69978e", 1.8, "5 5")
    label(right - 17, top + 30, "s &gt; 3/5", 20, "#276c60", "end", 700)
    label((left + right) / 2, 463, "Magnitude of the input correlation, s", 21, ink, "middle")

    for i, (k, color, dash) in enumerate(
        ((5, teal, ""), (10, blue, "13 7"), (20, ochre, "3 7"))
    ):
        a = 713 + i * 122
        line(a, 42, a + 39, 42, color, 4.5, dash)
        label(a + 48, 49, f"k = {k}", 19, ink, weight=700)
        points = []
        for j in range(501):
            s = j / 500
            points.append(f"{x(s):.2f},{y(s - projection(k, s)):.2f}")
        attr = f' stroke-dasharray="{dash}"' if dash else ""
        out.append(
            f'<polyline points="{" ".join(points)}" fill="none" stroke="{color}" '
            f'stroke-width="4.5" stroke-linejoin="round" stroke-linecap="round"{attr}/>'
        )

    dot_x, dot_y = x(0.8), y(0.8 - projection(5, 0.8))
    out.append(
        f'<circle cx="{dot_x:.2f}" cy="{dot_y:.2f}" r="6.5" fill="{teal}" '
        'stroke="white" stroke-width="2"/>'
    )
    label(dot_x + 12, dot_y - 9, "0.03536", 19, teal, weight=700)
    out.extend(["</g>", "</svg>"])
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    Path(__file__).with_name("correlation-gap.svg").write_text(
        draw(), encoding="utf-8", newline="\n"
    )
