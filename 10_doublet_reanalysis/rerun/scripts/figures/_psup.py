"""R22 (2026-12-09, R-L2-76): p labels whose exponent stays attached to its mantissa in rotated labels.

_pfmt.pfmt draws m×10^e with mathtext; in a label rotated by 90 degrees the full-size exponent is raised so far that,
between neighbouring bars, it reads as belonging to the next label. Arial has no superscript digits above 3 and no
superscript minus, so the exponent cannot be literal Unicode without a second font. Here the mantissa ("p=2.3×10") is one
Arial text and the exponent ("−10", U+2212) a second Arial text placed against the end of the mantissa, raised by a third
of the font size. Same rounding as _pfmt.pfmt (two significant digits; exponent form below 0.001).

    from _psup import ptext
    ptext(ax, x, y, 2.3e-10, rotation=90, ha="center", va="bottom", fontsize=6)
"""
import math


def split_p(p, prefix="p=", sig=2):
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return prefix + "n.a.", None
    p = float(p)
    if p >= 0.001:
        return prefix + f"{p:.{sig}g}", None
    m, e = f"{p:.{sig - 1}e}".split("e")
    return prefix + f"{m}×10", str(int(e)).replace("-", "−")


def ptext(ax, x, y, p, prefix="p=", rotation=0, fontsize=6, exp_fontsize=None, sig=2, **kw):
    m, e = split_p(p, prefix=prefix, sig=sig)
    t = ax.text(x, y, m, rotation=rotation, fontsize=fontsize, **kw)
    if e is not None:
        efs = exp_fontsize or fontsize
        if rotation == 90:
            ax.annotate(e, xy=(1, 1), xycoords=t, xytext=(-0.36 * fontsize, 0.05 * fontsize), textcoords="offset points",
                        rotation=90, ha="right", va="bottom", fontsize=efs, annotation_clip=False)
        else:
            ax.annotate(e, xy=(1, 0), xycoords=t, xytext=(0.05 * fontsize, 0.36 * fontsize), textcoords="offset points",
                        ha="left", va="bottom", fontsize=efs, annotation_clip=False)
    return t
