#!/usr/bin/env python3
"""LRGASP Supplementary Data 15 (xlsx: three rows per target, for PacBio, ONT and the control) -> one row per
target: wtc11_validation_targets.tsv and gencode_validation_targets.tsv, the two inputs of targets.py.
Reads the xlsx with the standard library (a zip of XML), so it runs in any of the protocol's environments.

Usage: sd15.py <SD15.xlsx> <outdir>
"""
import csv, os, re, sys, zipfile
import xml.etree.ElementTree as ET

M = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
R = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"


def sheets(xlsx):
    """-> {sheet name: rows}, a row a {column letters: text} of its cells that hold something."""
    z = zipfile.ZipFile(xlsx)
    shared = ["".join(t.text or "" for t in si.iter(M + "t")) for si in ET.fromstring(z.read("xl/sharedStrings.xml")).iter(M + "si")]
    rels = {r.get("Id"): r.get("Target") for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
    out = {}
    for s in ET.fromstring(z.read("xl/workbook.xml")).iter(M + "sheet"):
        rows = []
        for row in ET.fromstring(z.read("xl/" + rels[s.get(R + "id")].lstrip("/").removeprefix("xl/"))).iter(M + "row"):
            cells = {}
            for c in row.iter(M + "c"):
                v = c.find(M + "v")
                if c.get("t") == "inlineStr": text = "".join(t.text or "" for t in c.iter(M + "t"))
                elif v is None: continue
                elif c.get("t") == "s": text = shared[int(v.text)]
                else: text = v.text if v.text.lstrip("-").isdigit() else format(float(v.text), ".15g")   # a number as a spreadsheet shows it
                cells[re.match(r"[A-Z]+", c.get("r")).group()] = text
            rows.append(cells)
        out[s.get("name")] = rows
    return out


xlsx, out = sys.argv[1:3]
book = sheets(xlsx)
SHEETS = (("wtc11-support", "wtc11_validation_targets.tsv",
           ["target", "transcript", "type", "position", "category", "detail", "pb_chain", "pb_chain_in2", "ont_chain", "ont_chain_in2", "mediaCpm", "pbPlatformCount", "ontPlatformCount", "notes"]),
          ("gencode-support", "gencode_validation_targets.tsv",
           ["target", "transcript", "gencode", "category", "detail", "position", "pb_chain", "pb_chain_in2", "ont_chain", "ont_chain_in2", "notes"]))
for sheet, name, cols in SHEETS:
    rows = book[sheet]; head = rows[1]; by = {}                          # row 0 groups the columns, row 1 names them
    for r in rows[2:]:
        d = {head[col]: r.get(col, "") for col in head}
        if d["target"]: by.setdefault(d["target"], {})[d["plat"]] = d
    with open(os.path.join(out, name), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t"); w.writerow(cols)
        for target, p in by.items():
            pb, ont = p["pb"], p["ont"]                                      # the verdict is on the PacBio row, its qualifier on the ONT row
            row = {**pb, "type": pb["transcript"].split("_")[0], "detail": ont["category"], "pb_chain": pb["chain"], "pb_chain_in2": pb["chain_in2"],
                   "ont_chain": ont["chain"], "ont_chain_in2": ont["chain_in2"]}
            w.writerow([row[c] for c in cols])
    print(f"{sheet}: {len(by)} targets -> {name}", file=sys.stderr)
