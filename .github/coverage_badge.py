"""Write an SVG badge that shows the total code coverage.

Usage: python coverage_badge.py PERCENTAGE OUTPUT_FILE

PERCENTAGE is the total as printed by ``coverage report --format=total``.
"""

import sys

TEMPLATE = """\
<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="20" \
role="img" aria-label="coverage: {value}">
  <title>coverage: {value}</title>
  <linearGradient id="s" x2="0" y2="100%">
    <stop offset="0" stop-color="#bbb" stop-opacity=".1"/>
    <stop offset="1" stop-opacity=".1"/>
  </linearGradient>
  <clipPath id="r">
    <rect width="{width}" height="20" rx="3" fill="#fff"/>
  </clipPath>
  <g clip-path="url(#r)">
    <rect width="{label_width}" height="20" fill="#555"/>
    <rect x="{label_width}" width="{value_width}" height="20" fill="{color}"/>
    <rect width="{width}" height="20" fill="url(#s)"/>
  </g>
  <g fill="#fff" text-anchor="middle" \
font-family="Verdana,Geneva,DejaVu Sans,sans-serif" font-size="11">
    <text x="{label_x}" y="15" fill="#010101" fill-opacity=".3">coverage</text>
    <text x="{label_x}" y="14">coverage</text>
    <text x="{value_x}" y="15" fill="#010101" fill-opacity=".3">{value}</text>
    <text x="{value_x}" y="14">{value}</text>
  </g>
</svg>
"""

# Lower bounds of the coverage percentage for each color, highest first
COLORS = [
    (90, "#4c1"),  # bright green
    (75, "#97ca00"),  # green
    (60, "#dfb317"),  # yellow
    (40, "#fe7d37"),  # orange
    (0, "#e05d44"),  # red
]

LABEL_WIDTH = 61  # fits "coverage"
VALUE_WIDTH = 43  # fits "100%"


def make_badge(percentage):
    """Return the SVG of a badge for the given coverage percentage."""
    color = next(color for bound, color in COLORS if percentage >= bound)
    return TEMPLATE.format(
        width=LABEL_WIDTH + VALUE_WIDTH,
        label_width=LABEL_WIDTH,
        value_width=VALUE_WIDTH,
        label_x=LABEL_WIDTH / 2,
        value_x=LABEL_WIDTH + VALUE_WIDTH / 2,
        color=color,
        value=f"{percentage:g}%",
    )


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    percentage = float(sys.argv[1])
    with open(sys.argv[2], "w") as f:
        f.write(make_badge(percentage))


if __name__ == "__main__":
    main()
