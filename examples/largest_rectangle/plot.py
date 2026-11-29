#!/usr/bin/env python3
"""Optional plot of the example's last solved polygon and rectangle (issue #79).

Usage: python plot.py [data-file] [output.png]

The example writes the data file (largest_rectangle_plot.txt by default) as plain floats:

    polygon x y        one line per polygon vertex
    rectangle x y      one line per rectangle corner

The coordinates are the double approximations the example prints; the solver's true values
are exact real algebraic numbers, so the figure is for display, not for checking.
Requires matplotlib (pip install matplotlib).
"""
import sys


def main() -> int:
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("plot.py needs matplotlib: pip install matplotlib", file=sys.stderr)
        return 1

    data = sys.argv[1] if len(sys.argv) > 1 else "largest_rectangle_plot.txt"
    out = sys.argv[2] if len(sys.argv) > 2 else "largest_rectangle.png"
    polygon, rectangle = [], []
    with open(data) as f:
        for line in f:
            parts = line.split()
            if len(parts) != 3 or parts[0] not in ("polygon", "rectangle"):
                continue
            x, y = float(parts[1]), float(parts[2])
            (polygon if parts[0] == "polygon" else rectangle).append((x, y))
    if not polygon or not rectangle:
        print(f"{data}: no polygon or rectangle lines", file=sys.stderr)
        return 1

    px = [p[0] for p in polygon] + [polygon[0][0]]
    py = [p[1] for p in polygon] + [polygon[0][1]]
    rx = [c[0] for c in rectangle] + [rectangle[0][0]]
    ry = [c[1] for c in rectangle] + [rectangle[0][1]]

    plt.plot(px, py, "k-", label="polygon")
    plt.plot(rx, ry, "r-", linewidth=2, label="largest rectangle")
    plt.gca().set_aspect("equal", adjustable="box")  # equal axes
    plt.legend()
    plt.savefig(out, dpi=150)
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())