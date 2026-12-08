"""Parse every run table of the Tofelde et al. (2019) supplement into one CSV.

Input:  esurf-7-609-2019-supplement.pdf (this folder), via `pdftotext -layout`.
Output: supplement_all_runs.csv with columns
        run, t_min, z_inlet_cm, z_outlet_cm, S_authors, Qs_out_mLs
        (blank = not measured; the outlet header's "(min)" is a typo for cm).
Method: each table is printed as two side-by-side blocks of five columns.
        Every numeric token is assigned to a column by its right-edge
        character position, clustered per table (gap > 2 characters starts a
        new cluster). Each table must give exactly 10 clusters, or the script
        stops.
Check:  the IQs,in_DQs,in rows must equal supplement_IQs_DQs.csv (transcribed
        by hand by the earlier agent) value for value.
"""
import os, re, subprocess, sys, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PDF = os.path.join(HERE, "esurf-7-609-2019-supplement.pdf")
RUNS = ["Ctrl_1", "Ctrl_2", "IQw", "DQw _IQw", "DQs,in", "IQs,in _DQs,in", "BLF"]
NAMES = {"DQw _IQw": "DQw_IQw", "IQs,in _DQs,in": "IQs_DQs", "DQs,in": "DQs"}
NUM = re.compile(r"(?<![\w.])(\d+(?:\.\d+)?)(?![\w.])")


def main():
    txt = subprocess.run(["pdftotext", "-layout", PDF, "-"], check=True,
                         capture_output=True, text=True).stdout.splitlines()
    # split into tables
    starts = [i for i, l in enumerate(txt) if l.strip() in RUNS]
    starts.append(len(txt))
    rows_out = []
    for k in range(len(starts) - 1):
        name = txt[starts[k]].strip()
        block = txt[starts[k] + 1:starts[k + 1]]
        toks = []  # (line_index, end_pos, value)
        for li, l in enumerate(block):
            # remove the in-table settings text ("Qw = 94.6 ml/s; Qs,in = ...")
            l2 = re.sub(r"(Setting: )?Qw = [\d.]+ ml/s; Qs,in = [\d.]+ ml/s",
                        lambda m: " " * len(m.group(0)), l)
            l2 = re.sub(r"Onset of base-level fall: [\d.]+ cm/min",
                        lambda m: " " * len(m.group(0)), l2)
            if re.search(r"[A-Za-z]", l2):
                continue  # header lines
            for m in NUM.finditer(l2):
                toks.append((li, m.end(), float(m.group(1)), m.group(1)))
        ends = sorted(set(t[1] for t in toks))
        clusters = [[ends[0]]]
        for e in ends[1:]:
            if e - clusters[-1][-1] > 2:
                clusters.append([e])
            else:
                clusters[-1].append(e)
        if name == "BLF" and len(clusters) == 9:
            # BLF has no Qs,out before 280 min (basin flooded, paper p. 619),
            # so its left-block Qs,out column is empty: insert it.
            clusters.insert(4, [-1])
        if len(clusters) != 10:
            sys.exit(f"{name}: {len(clusters)} column clusters, expected 10: "
                     f"{[(c[0], c[-1]) for c in clusters]}")
        col_of = {e: ci for ci, c in enumerate(clusters) for e in c}
        table = {}
        for li, e, v, s in toks:
            table.setdefault(li, [None] * 10)[col_of[e]] = s
        recs = []
        for li in sorted(table):
            r = table[li]
            for half in (0, 1):
                vals = r[5 * half:5 * half + 5]
                if all(v is None for v in vals):
                    continue
                if vals[0] is None:
                    sys.exit(f"{name} line {li}: values without a runtime {vals}")
                recs.append((half, li, vals))
        # left block first (in line order), then right block
        recs.sort(key=lambda x: (x[0], x[1]))
        for half, li, vals in recs:
            rows_out.append([NAMES.get(name, name)] + [v if v is not None else ""
                                                       for v in vals])
    out = os.path.join(HERE, "supplement_all_runs.csv")
    with open(out, "w", newline="") as f:
        f.write("# Parsed from esurf-7-609-2019-supplement.pdf by parse_supplement.py.\n")
        f.write("# Columns: run, runtime [min], bed height inlet [cm], bed height outlet [cm],"
                " slope as calculated by the authors [m/m], Qs,out [mL/s]; blank = not measured.\n")
        w = csv.writer(f)
        w.writerow(["run", "t_min", "z_inlet_cm", "z_outlet_cm", "S_authors", "Qs_out_mLs"])
        w.writerows(rows_out)
    print("wrote", out, len(rows_out), "rows")
    for r in RUNS:
        n = sum(1 for x in rows_out if x[0] == NAMES.get(r, r))
        print(f"  {NAMES.get(r, r):10s} {n} rows")

    # check against the hand transcription
    ref = [l.strip().split(",") for l in open(os.path.join(HERE, "supplement_IQs_DQs.csv"))
           if not l.startswith("#")][1:]
    mine = [x[1:] for x in rows_out if x[0] == "IQs_DQs"]
    def norm(row):
        return [("%g" % float(v)) if v != "" else "" for v in row]
    same = len(ref) == len(mine) and all(norm(a) == norm(b) for a, b in zip(ref, mine))
    print("CHECK against supplement_IQs_DQs.csv (hand transcription):",
          "IDENTICAL" if same else "DIFFERENT", f"({len(mine)} vs {len(ref)} rows)")
    if not same:
        for a, b in zip(ref, mine):
            if norm(a) != norm(b):
                print("  ref", a, "parsed", b)


if __name__ == "__main__":
    main()
