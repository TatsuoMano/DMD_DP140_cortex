"""Panel cell geometry, derived from the figcomp target the composites use.

Every panel script hard-coded its figsize as a literal (2.26, 2.26) / (4.63, 2.26)
/ (7.01, 2.26). Those numbers are the 3-column grid of a 178 mm artboard. When the
target was corrected to Cell Press's published 174 mm the literals silently became
wrong: each panel then placed at 98% and every 6 pt label landed at 5.9 pt, below
the journal floor. The numbers live here now, so a target change propagates.

    from _cell import cell
    FS = cell(2, 1)          # a 2x1 cell, in inches
"""
import os, re, subprocess, sys

FIGCOMP = os.environ.get("FIGCOMP", "figcomp.py")  # composite layout tool (figure-composite); set FIGCOMP to its path
TARGET = "journal:cell-reports"
COLS = 3
GUTTER_MM = 3.0
LABEL_PT = 9.0            # spec label_pt; the vertical gutter reserves label_pt * 1.5


def _target_width_mm(target=TARGET):
    out = subprocess.run([sys.executable, FIGCOMP, "targets"],
                         capture_output=True, text=True).stdout
    for line in out.splitlines():
        if line.startswith(target + " "):
            m = re.search(r"([\d.]+) mm", line)
            if m:
                return float(m.group(1))
    raise SystemExit(f"_cell: could not read the width of {target} from figcomp targets")


WIDTH_MM = _target_width_mm()
UNIT_MM = (WIDTH_MM - (COLS - 1) * GUTTER_MM) / COLS
UNIT = UNIT_MM / 25.4
GUT = GUTTER_MM / 25.4
VGAP = GUT + LABEL_PT * 1.5 / 72.0


def cell(a=1, b=1, cols=COLS):
    """Size in inches of an a-wide, b-tall cell of the composite grid.

    `cols` is the column count of the spec the panel is placed in. It defaults to
    the usual 3. A figure that needs half-column panels (two equal panels on a row
    of three, say) sets cols=6 in both the spec and the panel's --figsize, and the
    unit shrinks accordingly.
    """
    unit = (WIDTH_MM - (cols - 1) * GUTTER_MM) / cols / 25.4
    return (round(a * unit + (a - 1) * GUT, 3),
            round(b * unit + (b - 1) * VGAP, 3))


if __name__ == "__main__":
    print(f"target {TARGET}  width {WIDTH_MM:.0f} mm  unit {UNIT_MM:.2f} mm ({UNIT:.3f} in)")
    for a, b in ((1, 1), (2, 1), (3, 1), (1, 2), (2, 2), (3, 2)):
        print(f"  {a}x{b}: {cell(a,b)}")
