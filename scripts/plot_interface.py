"""Interface figure: four ElectroCore Analyzer windows (light theme), each with an enlarged boxed region.
Layout per row: [panel letter + enlarged region] | [full window].
Input : figures/interface/*.png (unaltered screenshots)
Output: figures/interface_overview.png (17.4 cm wide, 600 dpi)
Run   : python scripts/plot_interface.py
"""
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[1]
src = ROOT / "figures" / "interface"
out = ROOT / "figures" / "interface_overview.png"
DPI = 600
CM = DPI / 2.54
W = int(17.4 * CM)                      # double-column page width
OVW = int(9.2 * CM)                     # width of the full-window view
GAP = int(0.45 * CM)
ZW = W - OVW - GAP                      # width available for the enlarged region
ACC = (214, 110, 0)


def font(names, size):
    """Liberation Sans (metric-compatible with Arial) if installed, else matplotlib's DejaVu Sans."""
    for n in names:
        try:
            return ImageFont.truetype(n, size)
        except OSError:
            pass
    from matplotlib import font_manager
    return ImageFont.truetype(font_manager.findfont("DejaVu Serif"), size)


f_lab = font(["/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf", "Arial Bold.ttf", "arialbd.ttf"], int(9.5 / 72 * DPI))
f_tit = font(["/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf", "Arial Bold.ttf", "arialbd.ttf"], int(9 / 72 * DPI))
LW = max(3, int(0.028 * CM))
TH = int(0.55 * CM)

# (label, title, file, zoom box in source pixels)
panels = [
    ("a", "Measurement", "measurement.png", (25, 134, 927, 655)),
    ("b", "Kramers–Kronig validation", "kk_validation.png", (25, 983, 927, 1588)),
    ("c", "Automatic fitting", "automatic_fitting.png", (25, 1226, 927, 1865)),
    ("d", "Custom-circuit builder", "custom_circuit_builder.png", (36, 225, 800, 850)),
]


def row(lab, title, fn, box):
    im = Image.open(src / fn).convert("RGB")
    s = OVW / im.width
    ov = im.resize((OVW, round(im.height * s)), Image.LANCZOS)
    z = im.crop(box)
    zs = min((ZW - LW) / z.width, (ov.height - TH - LW) / z.height)
    z = z.resize((round(z.width * zs), round(z.height * zs)), Image.LANCZOS)
    H = max(ov.height, TH + z.height + LW)
    b = Image.new("RGB", (W, H), "white")
    d = ImageDraw.Draw(b)
    d.text((0, 0), lab, font=f_tit, fill="black")      # panel letter only; titles belong in the caption
    zx, zy = 0, TH
    b.paste(z, (zx, zy))
    d.rectangle([zx, zy, zx + z.width, zy + z.height], outline=ACC, width=LW)
    ox, oy = W - OVW, 0
    b.paste(ov, (ox, oy))
    d.rectangle([ox, oy, ox + ov.width - 1, oy + ov.height - 1], outline=(160, 160, 160), width=2)
    r = [ox + box[0] * s, oy + box[1] * s, ox + box[2] * s, oy + box[3] * s]
    d.rectangle(r, outline=ACC, width=LW)
    thin = max(2, LW // 2)
    d.line([zx + z.width, zy, r[0], r[1]], fill=ACC, width=thin)
    d.line([zx + z.width, zy + z.height, r[0], r[3]], fill=ACC, width=thin)
    return b


rows = [row(*p) for p in panels]
rg = int(0.35 * CM)
canvas = Image.new("RGB", (W, sum(r.height for r in rows) + rg * (len(rows) - 1)), "white")
y = 0
for r in rows:
    canvas.paste(r, (0, y))
    y += r.height + rg
canvas.save(out, dpi=(DPI, DPI))
print("wrote", out.relative_to(ROOT), canvas.size, "height %.1f cm" % (canvas.height / CM))
