import argparse
import csv
import json
import math
from pathlib import Path
import re

import ROOT


# Histogram key, JSON column for a lower bound, JSON column for an upper bound.
D0_CUTS = [
    ("m",            None,                      "m"),
    ("DCA",          None,                      "DCA"),
    ("cosThetaStar", None,                      "cos theta*"),
    ("ptK",          "pT K",                    None),
    ("ptPi",         "pT Pi",                   None),
    ("d0K",          None,                      "d0K"),
    ("d0pi",         None,                      "d0pi"),
    ("d0d0",         None,                      "d0d0"),
    ("cpa",          "cos pointing angle",      None),
    ("cpaXY",        "cos pointing angle xy",   None),
    ("normDecLenXY", "min norm decay length XY", None),
    ("decLen",       "min decay length",        "max decay length"),
    ("decLenXY",     None,                      "max decay length XY"),
    ("normDauIPXY",  "norm dauImpPar XY",       None),
]

# The Dstar selector checks the two normalized impact parameters separately.
D0_FROM_DSTAR_CUTS = [cut for cut in D0_CUTS if cut[0] != "normDauIPXY"]

D0_FROM_DSTAR_USES_DSTAR_PT = {
    "m", "cosThetaStar", "ptK", "ptPi", "d0K", "d0pi"
}

FOUR_CUT_KEYS = {"cosThetaStar", "DCA", "cpa", "cpaXY"}

DSTAR_CUTS = [
    ("deltaM",             None,          "deltaMInvDstar"),
    ("ptSoftPi",           "ptSoftPiMin", "ptSoftPiMax"),
    ("d0SoftPi",           None,          "d0SoftPi"),
    ("d0SoftPiNormalised", None,          "d0SoftPiNormalised"),
]


def axis_edges(axis):
    return [axis.GetBinLowEdge(i) for i in range(1, axis.GetNbins() + 2)]


def same_edges(first, second):
    return len(first) == len(second) and all(
        math.isclose(a, b, rel_tol=1e-8, abs_tol=1e-9)
        for a, b in zip(first, second)
    )


def configured_edges(section, key, defaults):
    values = section.get(key, defaults)
    if isinstance(values, dict):
        values = values["values"]
    return [float(x) for x in values]


def format_cut(value):
    return format(value, ".10g")

def format_config(config):
    """Keep labelled cut tables readable with one line per cut row."""
    def render(value, depth):
        padding = "  " * depth
        if not isinstance(value, dict) or not value:
            return json.dumps(value, indent=2).replace("\n", "\n" + padding)

        child_padding = padding + "  "
        is_cut_table = {"labels_rows", "labels_cols", "values"} <= value.keys()
        fields = []

        for key, item in value.items():
            if is_cut_table and key in ("labels_rows", "labels_cols"):
                formatted = json.dumps(item, separators=(",", ":"))
            elif is_cut_table and key == "values" and item:
                rows = ",\n".join(
                    child_padding + "  " + json.dumps(row, separators=(",", ":"))
                    for row in item
                )
                formatted = f"[\n{rows}\n{child_padding}]"
            else:
                formatted = render(item, depth + 1)

            fields.append(f"{child_padding}{json.dumps(key)}: {formatted}")

        return "{\n" + ",\n".join(fields) + "\n" + padding + "}"

    return render(config, 0) + "\n"


def find_root_object(parent, path):
    if not parent:
        return None

    def get(name):
        if parent.InheritsFrom("TDirectory"):
            obj = parent.GetList().FindObject(name)
            if obj:
                return obj
            key = parent.GetKey(name)
            if key:
                return key.ReadObj()
        elif parent.InheritsFrom("TCollection"):
            return parent.FindObject(name)
        return None

    # Handles both literal keys containing "/" and nested directories.
    obj = get(path)
    if obj:
        return obj

    parts = path.split("/")
    for split in range(len(parts) - 1, 0, -1):
        child = get("/".join(parts[:split]))
        if child:
            obj = find_root_object(child, "/".join(parts[split:]))
            if obj:
                return obj
    return None


def selector_block(header_text, namespace):
    start = re.search(
        r"\bnamespace\s+" + re.escape(namespace) + r"\s*\{",
        header_text,
    )
    if not start:
        raise ValueError(f"Cannot find namespace {namespace} in SelectorCuts.h")

    end = re.search(
        r"\}\s*//\s*namespace\s+" + re.escape(namespace) + r"\b",
        header_text[start.end():],
    )
    if not end:
        raise ValueError(f"Cannot find the end of namespace {namespace}")

    block = header_text[start.end():start.end() + end.start()]
    return re.sub(r"/\*.*?\*/|//[^\n]*", "", block, flags=re.S)


def initializer(block, name):
    match = re.search(
        r"\b" + re.escape(name) + r"\s*(?:\[[^\]]*\]\s*)*=\s*(\{.*?\})\s*;",
        block,
        flags=re.S,
    )
    if not match:
        raise ValueError(f"Cannot read initializer for {name} in SelectorCuts.h")
    return match.group(1)


def numbers(text):
    return [
        math.prod(float(factor) for factor in token.split("*"))
        for token in text.strip().strip("{}").split(",")
        if token.strip()
    ]


def default_cut_table(block):
    rows = re.findall(r'"([^"]+)"', initializer(block, "labelsPt"))
    cols = re.findall(r'"([^"]+)"', initializer(block, "labelsCutVar"))
    row_texts = re.findall(r"\{([^{}]+)\}", initializer(block, "Cuts"))
    values = [[format_cut(x) for x in numbers(row)] for row in row_texts]

    if not rows or not cols or len(values) != len(rows) or any(
        len(row) != len(cols) for row in values
    ):
        raise ValueError("Could not read the full default cut table from SelectorCuts.h")

    return {"labels_rows": rows, "labels_cols": cols, "values": values}


def crossings(sig, bkg, edges):
    """Return (position, direction, height, segment) for each shape crossing."""
    ns = sum(sig)
    nb = sum(bkg)
    result = []
    previous = None
    segment = 0

    for i, (s, b) in enumerate(zip(sig, bkg)):
        if s == 0 and b == 0:
            previous = None
            segment += 1
            continue

        # Same sign as s/ns - b/nb, without dividing for the comparison.
        difference = s * nb - b * ns
        if difference == 0:
            continue

        sign = 1 if difference > 0 else -1
        height = s / ns + b / nb

        if previous is not None:
            old_i, old_sign, old_height = previous
            if sign != old_sign:
                x = 0.5 * (edges[old_i + 1] + edges[i])
                direction = "lower" if sign > 0 else "upper"
                result.append(
                    (x, direction, 0.5 * (old_height + height), segment)
                )

        previous = (i, sign, height)

    return result


def choose_bounds(points, lower, upper):
    if lower and upper:
        # Find two crossings enclosing a single signal-enriched interval.
        windows = [
            (left, right)
            for left, right in zip(points, points[1:])
            if left[1] == "lower" and right[1] == "upper"
            and left[3] == right[3] and left[0] < right[0]
        ]
        if not windows:
            return {}
        left, right = max(windows, key=lambda w: min(w[0][2], w[1][2]))
        return {lower: left[0], upper: right[0]}

    direction = "lower" if lower else "upper"
    candidates = [p for p in points if p[1] == direction]
    if not candidates:
        return {}
    best = max(candidates, key=lambda p: p[2])
    return {lower or upper: best[0]}


def update_table(species, cuts, table, pt_edges, registry, min_entries, report,
                 pt_edges_by_cut=None, *, tighten_only=False):
    labels = table["labels_cols"]
    rows = table["values"]

    widths = sorted({len(row) for row in rows})
    print(
        f"{species}: {len(rows)} JSON rows, {len(labels)} column labels, "
        f"row widths {widths}, {len(pt_edges) - 1} selector pT bins",
        flush=True,
    )

    if len(rows) != len(pt_edges) - 1 or widths != [len(labels)]:
        raise ValueError(f"{species}: check the dimensions printed above")

    pt_edges_by_cut = pt_edges_by_cut or {}
    for key, lower, upper in cuts:
        cut_pt_edges = pt_edges_by_cut.get(key, pt_edges)
        if len(rows) != len(cut_pt_edges) - 1:
            raise ValueError(
                f"{species}/{key}: JSON rows differ from selector pT bin count"
            )

        columns = [c for c in (lower, upper) if c]
        indices = {c: labels.index(c) for c in columns}

        hists = []
        for sample in ("Sig", "Bkg"):
            path = f"QA/{species}/{sample}/{key}"
            h = find_root_object(registry, path)
            if not h or not h.InheritsFrom("TH2"):
                raise RuntimeError(f"Missing 2D histogram: {path}")
            if not same_edges(axis_edges(h.GetYaxis()), cut_pt_edges):
                raise ValueError(f"{path}: QA pT edges differ from selector pT edges")
            hists.append(h)

        hs, hb = hists
        edges = axis_edges(hs.GetXaxis())
        if not same_edges(edges, axis_edges(hb.GetXaxis())):
            raise ValueError(f"{species}/{key}: signal and background x axes differ")

        for i, row in enumerate(rows):
            iy = i + 1
            sig = [hs.GetBinContent(ix, iy) for ix in range(1, hs.GetNbinsX() + 1)]
            bkg = [hb.GetBinContent(ix, iy) for ix in range(1, hb.GetNbinsX() + 1)]
            ns, nb = sum(sig), sum(bkg)
            old = {c: row[j] for c, j in indices.items()}

            if min(ns, nb) < min_entries:
                status = "kept: low statistics"
            else:
                proposed = choose_bounds(crossings(sig, bkg, edges), lower, upper)
                if proposed:
                    for col, value in proposed.items():
                        cut = format_cut(value)
                        if tighten_only:
                            previous = float(old[col])
                            tightens = float(cut) > previous if col == lower else float(cut) < previous
                            if not tightens:
                                continue
                        row[indices[col]] = cut
                    status = "crossing found"
                    if tighten_only and all(row[j] == old[col] for col, j in indices.items()):
                        status = "kept: crossing does not tighten baseline"
                else:
                    status = "kept: no suitable crossing or window"

            for col, j in indices.items():
                report.append([
                    species, key, i, cut_pt_edges[i], cut_pt_edges[i + 1],
                    col, old[col], row[j], int(ns), int(nb), status,
                ])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("root_file", type=Path)
    parser.add_argument("config", type=Path)
    parser.add_argument("--min-entries", type=int, default=30)
    parser.add_argument(
        "--four-cuts", action="store_true",
        help="Only tighten cosThetaStar, DCA, CPA and CPAxy from the input JSON",
    )
    args = parser.parse_args()
    if args.min_entries < 1:
        parser.error("--min-entries must be at least 1")

    here = Path(__file__).resolve().parent
    header = here.parent / "alice" / "O2Physics" / "PWGHF" / "Core" / "SelectorCuts.h"
    header_text = header.read_text()
    d0_defaults = selector_block(header_text, "hf_cuts_d0_to_pi_k")
    ds_defaults = selector_block(header_text, "hf_cuts_dstar_to_d0_pi")

    config = json.loads(args.config.read_text())
    d0 = config["hf-candidate-selector-d0"]
    ds = config["hf-candidate-selector-dstar-to-d0-pi"]

    if not args.four_cuts and "cutsDstar" not in ds:
        ds["cutsDstar"] = default_cut_table(ds_defaults)

    default_d0_edges = numbers(initializer(d0_defaults, "BinsPt"))
    d0_edges = configured_edges(d0, "binsPt", default_d0_edges)
    ds_edges = configured_edges(
        ds, "binsPtDstar", numbers(initializer(ds_defaults, "BinsPt"))
    )

    ROOT.gROOT.SetBatch(True)
    infile = ROOT.TFile.Open(str(args.root_file), "READ")
    if not infile or infile.IsZombie():
        raise RuntimeError(f"Cannot open {args.root_file}")

    task = infile.Get("hf-task-d0-dstar")
    if not task:
        raise RuntimeError("Missing hf-task-d0-dstar in input file")

    registry = find_root_object(task, "registry")
    qa_probe = "DCA" if args.four_cuts else "m"
    if not find_root_object(registry, f"QA/D0/Sig/{qa_probe}"):
        registry = task
    if not find_root_object(registry, f"QA/D0/Sig/{qa_probe}"):
        raise RuntimeError(f"Cannot find QA/D0/Sig/{qa_probe} in {args.root_file}")

    report = []
    d0_cuts = [cut for cut in D0_CUTS if cut[0] in FOUR_CUT_KEYS] if args.four_cuts else D0_CUTS
    update_table(
        "D0", d0_cuts, d0["cuts"], d0_edges, registry, args.min_entries, report,
        tighten_only=args.four_cuts,
    )
    if not args.four_cuts:
        update_table(
            "Dstar", DSTAR_CUTS, ds["cutsDstar"], ds_edges,
            registry, args.min_entries, report,
        )

    if find_root_object(registry, f"QA/D0FromDstar/Sig/{qa_probe}"):
        if "cutsD0" not in ds:
            ds["cutsD0"] = default_cut_table(d0_defaults)

        daughter_edges = configured_edges(ds, "binsPtD0", default_d0_edges)
        daughter_cuts = d0_cuts if args.four_cuts else D0_FROM_DSTAR_CUTS
        update_table(
            "D0FromDstar", daughter_cuts, ds["cutsD0"], daughter_edges,
            registry, args.min_entries, report,
            pt_edges_by_cut={key: ds_edges for key in D0_FROM_DSTAR_USES_DSTAR_PT},
            tighten_only=args.four_cuts,
        )
    else:
        print("D0FromDstar QA is absent in this input.")

    infile.Close()

    suffix = "_four_cuts" if args.four_cuts else "_pt_crossings"
    output = args.config.with_name(args.config.stem + suffix + ".json")
    output.write_text(format_config(config))

    audit = output.with_suffix(".tsv")
    with audit.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow([
            "species", "observable", "pt_bin", "pt_low", "pt_high",
            "column", "old_value", "candidate_value",
            "signal_in_range", "background_in_range", "status",
        ])
        writer.writerows(report)

    print(f"Full candidate configuration: {output}")
    print(f"Per-bin crossing report:     {audit}")
    print(
        f"Threshold cells with a suitable crossing: "
        f"{sum(r[-1] == 'crossing found' for r in report)} / {len(report)}"
    )


if __name__ == "__main__":
    main()