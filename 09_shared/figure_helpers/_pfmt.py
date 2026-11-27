"""p-value labels for panels, in the manuscript's style (terms.md: two significant digits,
exponent form below 0.001): p=0.032, p=0.0023, p=1.5×10⁻⁴.

Arial has no superscript digits above ³ and no superscript minus, so the exponent form cannot
be literal Unicode without tofu. It is drawn with matplotlib mathtext instead, with the custom
fontset mapped to Arial (regular/italic/bold), so the only embedded font stays Arial and the
digits, the minus and the × come from Arial itself. ``arial_mathtext()`` sets that once; call it
after ``figprov.apply_arial()`` or the script's own rcParams (it touches only mathtext.*).

    from _pfmt import pfmt, arial_mathtext
    arial_mathtext()
    ax.text(x, y, pfmt(3.5e-12))          # 'p=' + '$3.5\\times10^{-12}$'
    ax.text(x, y, pfmt(0.0023, prefix=""))  # '0.0023'

Author decision 2026-09-25 (figure to-do #18): every panel that prints a p value uses this.
"""
import math

import matplotlib


def arial_mathtext():
    matplotlib.rcParams.update({
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "mathtext.default": "regular",   # digits upright, as in the legends
    })
    # The exponent is drawn at the label size, not at mathtext's default 70%: a 6 pt label would
    # otherwise carry a 4.2 pt exponent, below the 6 pt floor of the journal targets (figcomp --strict).
    try:
        import matplotlib._mathtext as _mt
        _mt.SHRINK_FACTOR = 1.0
    except Exception:
        pass


def pfmt(p, prefix="p=", sig=2):
    """Format a p value: two significant digits; below 0.001 as m×10^e in mathtext."""
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return prefix + "n.a."
    p = float(p)
    if p <= 0:
        return prefix + r"$<10^{-300}$"
    if p >= 0.001:
        return prefix + f"{p:.{sig}g}"
    m, e = f"{p:.{sig - 1}e}".split("e")
    return prefix + rf"${m}\times10^{{{int(e)}}}$"


if __name__ == "__main__":
    for v in (0.032, 0.0023, 0.00099, 1.5e-4, 3.5e-12, 8.2e-4, 5.76e-7, 0.5, 0.0):
        print(v, "->", pfmt(v))
