#!/usr/bin/env python3
"""Assemble a figure from its panel PDFs, as vector, at 100% scale.

Each figure has a layout file, layouts/<name>.json, that says where every panel
goes on the page and where the panel letters sit. Panels are the PDFs the
figure scripts write (resolved through config/panel_map.json) or outside PDFs
kept in the repo (BioRender art, panels made elsewhere). Nothing is scaled or
rasterised: a 6 pt label in a panel is 6 pt on the page.

    python figures/landscape/assemble/assemble.py figure_3
    python figures/landscape/assemble/assemble.py figure_1 --asset data_access=path/to/file.pdf

Writes outputs/assembled/<output> and reports, every run:
  - panels whose PDF has not been built (stops)
  - panels whose PDF size differs from their manifest size (stops)
  - panels that run off the page (stops) or overlap each other (warns)
  - text smaller than --min-pt and fonts that are not embedded (warns;
    --strict makes these stop too)

Needs pypdf (pip install pypdf).

Layout file
-----------
{
  "output": "Figure3_RE_vs_EE.pdf",
  "page_in": [6.5, 7.87],
  "label_pt": 8,                                   optional, default 8
  "panels": [
    {"id": "a", "panel": "FIG3A", "x": 0, "top": 0},
    {"id": "A", "file": "figure_1/assets/biorender/panelA.pdf",
     "x": 0, "top": -0.08, "bleed_ok": true,
     "omit": [0.06, 0.12, 0.175, 0.25]},          omit, bleed_ok optional
    ...
  ],
  "labels": [{"text": "a", "x": 0.02, "top": 0.03}, ...],
  "arrows": [                                      optional
    {"points": [[3.58, 2.27], [3.58, 2.32], [4.35, 2.32]],
     "color": "#d95f02", "width_pt": 0.75, "head_pt": 3.5}
  ]
}

An arrow is a polyline through its points (inches from the page's top-left)
with a filled head at the last point. Arrows sit over the panels, under the
letters. Their points are page coordinates, so an arrow that points at
something inside a panel has to be moved if that panel's layout changes.

x and top are inches from the page's top-left to the panel's top-left. A panel
is its PDF's crop box, drawn clipped to that box. "omit" leaves out a rectangle
of the panel (inches from the panel's top-left: x0, top, x1, bottom) - for
art that carries its own panel letter. "file" paths are relative to
figures/landscape/; --asset ID=PATH points one panel at a different file.
"""

import argparse
import collections
import json
import math
import sys
import warnings
from pathlib import Path

try:
    from pypdf import PageObject, PdfReader, PdfWriter, Transformation
    from pypdf.generic import (ArrayObject, DictionaryObject, FloatObject,
                               NameObject, StreamObject)
except ImportError:
    sys.exit("assemble.py needs pypdf: pip install pypdf")

PT = 72.0
ROOT = Path(__file__).resolve().parents[1]          # figures/landscape
SIZE_TOLERANCE_IN = 0.02


def fail(msg):
    print(f"[FAIL] {msg}")
    sys.exit(1)


def load_layout(name):
    path = Path(name)
    if not path.suffix:
        path = ROOT / "assemble" / "layouts" / f"{name}.json"
    if not path.exists():
        known = sorted(p.stem for p in (ROOT / "assemble" / "layouts").glob("*.json"))
        fail(f"no layout {path}. Known: {', '.join(known)}")
    return path, json.loads(path.read_text(encoding="utf-8"))


def panel_specs():
    doc = json.loads((ROOT / "config" / "panel_map.json").read_text(encoding="utf-8"))
    return {p["panel"]: p for p in doc["panels"]}


def resolve(entry, specs, assets):
    """Path to a layout entry's PDF, and the size the manifest declares (or None)."""
    if entry["id"] in assets:
        return Path(assets[entry["id"]]), None
    if "panel" in entry:
        spec = specs.get(entry["panel"])
        if spec is None:
            fail(f"{entry['id']}: {entry['panel']} is not in config/panel_map.json")
        return ROOT / spec["output"], (spec["width_in"], spec["height_in"])
    return ROOT / entry["file"], None


def clipped(path, omit):
    """The first page of `path`, its content wrapped in a clip to its crop box,
    minus `omit`.

    A reader's page, its content replaced in place. pypdf 6 marks replacing a
    reader page's content as deprecated in favour of a writer clone, but a
    writer clone both reports cairo PDFs' content as empty and drops it when
    merged onto another page; the reader page merges correctly."""
    page = PdfReader(str(path)).pages[0]
    original = page.get_contents()
    data = original.get_data() if original is not None else b""
    x0, y0, x1, y1 = (float(v) for v in page.cropbox)
    clip = f"q {x0} {y0} {x1 - x0} {y1 - y0} re "
    if omit:
        ox0, otop, ox1, obot = (v * PT for v in omit)
        clip += f"{x0 + ox0} {y1 - obot} {ox1 - ox0} {obot - otop} re W* n\n"
    else:
        clip += "W n\n"
    stream = StreamObject()
    stream.set_data(clip.encode() + data + b"\nQ\n")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        page.replace_contents(stream)
    return page


def hex_rgb(col):
    col = col.lstrip("#")
    return tuple(int(col[i:i + 2], 16) / 255 for i in (0, 2, 4))


def arrow_ops(arrow, height):
    """PDF drawing operators for one arrow: a polyline through `points`
    (inches, from the page's top-left) with a filled head at the last point."""
    pts = [(x * PT, height - top * PT) for x, top in arrow["points"]]
    if len(pts) < 2:
        fail(f"arrow needs at least two points: {arrow}")
    r, g, b = hex_rgb(arrow.get("color", "#000000"))
    w = arrow.get("width_pt", 0.75)
    head = arrow.get("head_pt", 3.5)
    (xa, ya), (xb, yb) = pts[-2], pts[-1]
    seg = math.hypot(xb - xa, yb - ya)
    ux, uy = (xb - xa) / seg, (yb - ya) / seg
    # the line stops at the base of the head, so its end does not poke through
    line = pts[:-1] + [(xb - ux * head * 0.9, yb - uy * head * 0.9)]
    bx, by = xb - ux * head, yb - uy * head
    px, py = -uy * head * 0.45, ux * head * 0.45
    ops = [f"q {r:.3f} {g:.3f} {b:.3f} RG {r:.3f} {g:.3f} {b:.3f} rg {w} w 0 J 0 j"]
    ops.append(" ".join([f"{line[0][0]:.2f} {line[0][1]:.2f} m"] +
                        [f"{x:.2f} {y:.2f} l" for x, y in line[1:]]) + " S")
    ops.append(f"{xb:.2f} {yb:.2f} m {bx + px:.2f} {by + py:.2f} l "
               f"{bx - px:.2f} {by - py:.2f} l h f Q")
    return ops


def label_page(width, height, labels, size, arrows=()):
    """A transparent page carrying the panel letters, in Helvetica-Bold, and
    any arrows."""
    page = PageObject.create_blank_page(width=width, height=height)
    font = DictionaryObject({
        NameObject("/Type"): NameObject("/Font"),
        NameObject("/Subtype"): NameObject("/Type1"),
        NameObject("/BaseFont"): NameObject("/Helvetica-Bold"),
        NameObject("/Encoding"): NameObject("/WinAnsiEncoding"),
    })
    page[NameObject("/Resources")] = DictionaryObject({
        NameObject("/Font"): DictionaryObject({NameObject("/F1"): font})
    })
    ops = []
    for arrow in arrows:
        ops.extend(arrow_ops(arrow, height))
    for lab in labels:
        s = lab.get("pt", size)
        # top of the letter at `top`: baseline one cap height (~0.72 em) below
        x = lab["x"] * PT
        y = height - lab["top"] * PT - 0.72 * s
        text = lab["text"].replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")
        ops.append(f"BT /F1 {s} Tf {x:.2f} {y:.2f} Td ({text}) Tj ET")
    stream = StreamObject()
    stream.set_data("\n".join(ops).encode("latin-1"))
    page[NameObject("/Contents")] = stream
    return page


def text_report(pdf_path, min_pt):
    """Every text run's printed size, and the fonts that are not embedded."""
    reader = PdfReader(str(pdf_path))
    page = reader.pages[0]
    height = float(page.mediabox[3])
    runs = []

    def visit(text, cm, tm, font, size):
        t = text.strip()
        if not t:
            return
        a = tm[0] * cm[0] + tm[1] * cm[2]; b = tm[0] * cm[1] + tm[1] * cm[3]
        c = tm[2] * cm[0] + tm[3] * cm[2]; d = tm[2] * cm[1] + tm[3] * cm[3]
        pt = round(size * math.sqrt(abs(a * d - b * c)), 1)
        x = tm[4] * cm[0] + tm[5] * cm[2] + cm[4]
        y = tm[4] * cm[1] + tm[5] * cm[3] + cm[5]
        runs.append((pt, t, x / PT, (height - y) / PT))

    page.extract_text(visitor_text=visit)
    on_page = [r for r in runs if -0.05 <= r[2] <= float(page.mediabox[2]) / PT
               and -0.05 <= r[3] <= height / PT]

    fonts = {}

    def walk(res):
        if not res:
            return
        res = res.get_object()
        for _, f in (res.get("/Font") or {}).items():
            f = f.get_object()
            desc = f.get("/FontDescriptor")
            if desc is None and "/DescendantFonts" in f:
                desc = f["/DescendantFonts"][0].get_object().get("/FontDescriptor")
            embedded = desc is not None and any(
                k in desc.get_object() for k in ("/FontFile", "/FontFile2", "/FontFile3"))
            name = str(f.get("/BaseFont"))
            fonts[name] = fonts.get(name, False) or embedded
        for _, xo in (res.get("/XObject") or {}).items():
            xo = xo.get_object()
            if xo.get("/Subtype") == "/Form":
                walk(xo.get("/Resources"))

    walk(page.get("/Resources"))
    small = sorted(r for r in on_page if r[0] < min_pt)
    sizes = collections.Counter(r[0] for r in on_page)
    return sizes, small, sorted(k for k, v in fonts.items() if not v)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("layout", help="layout name (layouts/<name>.json) or a path")
    ap.add_argument("--asset", action="append", default=[], metavar="ID=PATH",
                    help="use PATH for the layout entry with this id")
    ap.add_argument("--out", help="output path (default outputs/assembled/<output>)")
    ap.add_argument("--min-pt", type=float, default=5.0,
                    help="report text smaller than this (default 5)")
    ap.add_argument("--strict", action="store_true",
                    help="stop on small text or unembedded fonts as well")
    args = ap.parse_args()

    layout_path, layout = load_layout(args.layout)
    assets = dict(a.split("=", 1) for a in args.asset)
    specs = panel_specs()
    width, height = (v * PT for v in layout["page_in"])
    page_w_in, page_h_in = layout["page_in"]
    print(f"[{layout_path.stem}] {page_w_in} x {page_h_in} in -> {layout['output']}")

    page = PageObject.create_blank_page(width=width, height=height)
    boxes = []
    for entry in layout["panels"]:
        path, declared = resolve(entry, specs, assets)
        if not path.exists():
            hint = " (build it with its figure script)" if "panel" in entry else ""
            fail(f"{entry['id']}: {path} not found{hint}")
        src = PdfReader(str(path)).pages[0]
        x0, y0, x1, y1 = (float(v) for v in src.cropbox)
        w_in, h_in = (x1 - x0) / PT, (y1 - y0) / PT
        if declared and (abs(w_in - declared[0]) > SIZE_TOLERANCE_IN or
                         abs(h_in - declared[1]) > SIZE_TOLERANCE_IN):
            fail(f"{entry['id']}: {path.name} is {w_in:.2f} x {h_in:.2f} in, but the "
                 f"manifest says {declared[0]} x {declared[1]}. Rebuild the panel.")
        x, top = entry["x"], entry["top"]
        omit = entry.get("omit")
        # the visible box, for the page and overlap checks (an omit area is
        # assumed to be inside it)
        boxes.append((entry["id"], x, top, x + w_in, top + h_in))
        # "bleed_ok": the entry's crop box has blank margin that may hang off
        # the page (outside art whose box is larger than its drawing).
        off = (x < -0.01 or top < -0.01 or x + w_in > page_w_in + 0.01
               or top + h_in > page_h_in + 0.01)
        if off and not entry.get("bleed_ok"):
            fail(f"{entry['id']}: {w_in:.2f} x {h_in:.2f} in at ({x}, {top}) runs off "
                 f"the {page_w_in} x {page_h_in} in page")
        src = clipped(path, omit)
        page.merge_transformed_page(
            src, Transformation().translate(x * PT - x0, height - top * PT - y1))
        print(f"  {entry['id']:>4}  {w_in:.2f} x {h_in:.2f} in  at x={x}, top={top}  "
              f"{path.relative_to(ROOT) if path.is_relative_to(ROOT) else path}")

    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            a, b = boxes[i], boxes[j]
            ox = min(a[3], b[3]) - max(a[1], b[1])
            oy = min(a[4], b[4]) - max(a[2], b[2])
            if ox > 0.01 and oy > 0.01:
                print(f"  [WARN] {a[0]} and {b[0]} overlap by {ox:.2f} x {oy:.2f} in "
                      "(fine if the overlap is empty margin)")

    if layout.get("labels") or layout.get("arrows"):
        page.merge_page(label_page(width, height, layout.get("labels", []),
                                   layout.get("label_pt", 8),
                                   layout.get("arrows", [])))

    out = Path(args.out) if args.out else ROOT / "outputs" / "assembled" / layout["output"]
    out.parent.mkdir(parents=True, exist_ok=True)
    writer = PdfWriter()
    writer.add_page(page)
    writer.add_metadata({"/Title": Path(layout["output"]).stem,
                         "/Creator": "figures/landscape/assemble/assemble.py"})
    with open(out, "wb") as fh:
        writer.write(fh)

    sizes, small, unembedded = text_report(out, args.min_pt)
    print("  text sizes (pt: runs): " +
          ", ".join(f"{k}: {v}" for k, v in sorted(sizes.items())))
    problems = 0
    if small:
        problems += 1
        print(f"  [WARN] {len(small)} text run(s) below {args.min_pt} pt, e.g.:")
        for r in small[:8]:
            print(f"           {r[0]} pt  {r[1][:40]!r}  at ({r[2]:.2f}, {r[3]:.2f}) in")
    if unembedded:
        problems += 1
        print("  [WARN] fonts not embedded: " + ", ".join(unembedded))
    if problems and args.strict:
        fail("--strict: see the warnings above")
    print(f"[ OK ] wrote {out}")


if __name__ == "__main__":
    main()
