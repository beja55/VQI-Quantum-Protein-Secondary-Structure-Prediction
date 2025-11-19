# ==== AlphaFold fragment ZIP parser (JSON + mmCIF) → pLDDT scatter plot ====

# ==== For Concanavalin A (ConA) — Experiment 5 (robust saving) ====

import io, json, re, sys

from pathlib import Path

from zipfile import ZipFile

import pandas as pd



import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt


#Config

experimentNumber: int = 8
proteinName: str = "tnf13" #case insensitive

#Global
_experimentName: str = f"exp{experimentNumber}"

# ---------- Select root folder ----------

try:

    import tkinter as tk

    from tkinter import filedialog

    tk.Tk().withdraw()

    selected = filedialog.askdirectory(title="Select folder containing Files for ConA Experiment 5 ZIPs")

    ROOT_DIR = Path(selected).expanduser().resolve() if selected else Path(input("Enter path: ").strip()).expanduser().resolve()

except Exception:

    ROOT_DIR = Path(input("Enter path: ").strip()).expanduser().resolve()



print(f"[INFO] Using root folder: {ROOT_DIR}")

if not ROOT_DIR.exists() or not ROOT_DIR.is_dir():

    raise FileNotFoundError(f"Folder not found: {ROOT_DIR}")



# ---------- Helpers ----------

FILENAME_RE = re.compile(r"n(\d+)[_-]*c(\d+)", re.IGNORECASE)



def get_fragment_meta(zip_name: str):

    """

    Extract n/c, protein, experiment from a filename like:

    fold_exp5_cona_n81_c100.zip → (81, 100, 'CONA', 'EXP5')

    """

    m = FILENAME_RE.search(zip_name)

    if not m:

        raise ValueError(f"Missing n/c indices in filename: {zip_name}")

    n_term, c_term = int(m.group(1)), int(m.group(2))

    base = re.sub(r"[_-]n\d+[-_]c\d+$", "", Path(zip_name).stem, flags=re.IGNORECASE)

    parts_up = [p.upper() for p in re.split(r"[_-]+", base)]

    experiment = next((p for p in parts_up if p.startswith("EXP")), "EXP?")

    protein = next((p for p in parts_up if p not in {"FOLD"} and not p.startswith("EXP")), "PROTEIN")

    return n_term, c_term, protein, experiment



def pick(names, exact_endings=None, contains_substrings=None):

    exact_endings, contains_substrings = exact_endings or [], contains_substrings or []

    for suf in exact_endings or []:

        hit = [n for n in names if n.endswith(suf)]

        if hit: return hit[0]

    for sub in contains_substrings or []:

        hit = [n for n in names if sub in n]

        if hit: return sorted(hit)[0]

    return None



# ---- JSON parsing ----

def _is_numlist(x):

    if not isinstance(x, list) or not x: return False

    try: [float(v) for v in x]

    except Exception: return False

    return len(x) >= 5



def _flatten_numeric_lists(obj, path=""):

    out = []

    if isinstance(obj, dict):

        for k, v in obj.items():

            out.extend(_flatten_numeric_lists(v, f"{path}.{k}" if path else k))

    elif isinstance(obj, list):

        if obj and isinstance(obj[0], dict) and "plddt" in obj[0]:

            try: out.append((path + ".plddt", [float(d["plddt"]) for d in obj]))

            except Exception: pass

        if _is_numlist(obj):

            out.append((path, [float(z) for z in obj]))

        else:

            for i, v in enumerate(obj):

                out.extend(_flatten_numeric_lists(v, f"{path}[{i}]"))

    return out



def parse_plddt_from_json(b: bytes, expected_len: int | None):

    try:

        obj = json.loads(b.decode("utf-8"))

    except Exception:

        return None, None

    cands = _flatten_numeric_lists(obj)

    if not cands: return None, None

    def score(item):

        key, lst = item

        s = 0

        if "plddt" in key.lower(): s += 100

        if "confidence" in key.lower(): s += 50

        if expected_len: s -= abs(len(lst) - expected_len)

        return -s

    key, best = sorted(cands, key=score)[0]

    return best, key



# ---- CIF parsing ----

def parse_plddt_from_cif(b: bytes, expected_len: int | None):

    text = b.decode("utf-8", errors="ignore").splitlines()

    vals = []

    i = 0

    while i < len(text):

        line = text[i].strip()

        if line.startswith("loop_"):

            i += 1

            headers = []

            while i < len(text) and text[i].strip().startswith("_"):

                headers.append(text[i].strip()); i += 1

            if any(h.startswith("_atom_site.") for h in headers):

                col_idx = {h:j for j,h in enumerate(headers)}

                name_keys = ["_atom_site.label_atom_id","_atom_site.auth_atom_id","_atom_site.type_symbol"]

                def find_idx(keys): return next((col_idx[k] for k in keys if k in col_idx), None)

                idx_name = find_idx(name_keys)

                idx_bfac = col_idx.get("_atom_site.B_iso_or_equiv", None)

                if idx_name is None or idx_bfac is None:

                    continue

                while i < len(text):

                    s = text[i].strip()

                    if not s or s.startswith(("loop_","data_","save_","_")): break

                    parts = s.split()

                    if len(parts) > max(idx_name, idx_bfac) and parts[idx_name] == "CA":

                        try: vals.append(float(parts[idx_bfac]))

                        except Exception: pass

                    i += 1

        i += 1

    return vals if vals else None



# ---------- Gather fragments (ConA, EXP5) ----------

cand_zips = sorted(

    p for p in ROOT_DIR.rglob("*.zip")

    if (_experimentName.upper() in p.name.upper())

       and (proteinName.upper() in p.name.upper())

)



if not cand_zips:

    raise RuntimeError(

        f"No matching {proteinName} {_experimentName} ZIPs found. "

        "Expected names like 'fold_exp5_cona_n1_c20.zip'."

    )



rows = []

for zp in cand_zips:

    print(f"[INFO] {zp}")

    n_term, c_term, protein, experiment = get_fragment_meta(zp.name)

    if protein.upper() not in {proteinName.upper(), f"{proteinName.upper()}."} or experiment.upper() != _experimentName.upper():

        continue

    expected = c_term - n_term + 1

    with ZipFile(zp, "r") as zf:

        names = zf.namelist()

        # Try JSON first, then CIF

        json_name = pick(names, exact_endings=["_summary_confidences_0.json"],

                         contains_substrings=["_summary_confidences_", ".json"])

        vals, src_key = (None, None)

        if json_name:

            try:

                vals, src_key = parse_plddt_from_json(zf.read(json_name), expected)

            except Exception as e:

                print(f"[WARN] JSON fail {zp.name}: {e}", file=sys.stderr)

        if vals is None:

            cif_name = pick(names, exact_endings=["model_0.cif"], contains_substrings=[".cif"])

            if cif_name:

                try:

                    vals = parse_plddt_from_cif(zf.read(cif_name), expected)

                    if vals is not None: src_key = f"CIF:{cif_name}"

                except Exception as e:

                    print(f"[WARN] CIF fail {zp.name}: {e}", file=sys.stderr)

        if not vals:

            print(f"[ERROR] {zp.name}: No pLDDT found.", file=sys.stderr)

            continue



        k = min(len(vals), expected)

        for i, v in enumerate(vals[:k]):

            rows.append({

                "experiment": _experimentName,

                "protein": proteinName,

                "n": n_term,

                "c": c_term,

                "frag_label": f"{_experimentName}_{proteinName}_n{n_term}-c{c_term}",

                "res_idx_global": n_term + i,

                "plddt": float(v),

                "source": src_key or "unknown",

                "zip_file": zp.name

            })

        print(f"[OK] {zp.name}: residues={k}")



if not rows:

    raise RuntimeError("No pLDDT data collected.")



data = pd.DataFrame(rows).sort_values("res_idx_global").reset_index(drop=True)



# ---------- Save CSV ----------

out_csv = ROOT_DIR / f"{proteinName}_{_experimentName.upper()}_plddt_by_residue.csv"

data.to_csv(out_csv, index=False)

print(f"[SAVED] CSV -> {out_csv} ({out_csv.stat().st_size} bytes)")



# ---------- Scatter plot (PNG) ----------

plots_dir = ROOT_DIR / "plots"

plots_dir.mkdir(exist_ok=True)

out_png = plots_dir / f"{proteinName}_{_experimentName.upper()}_plddt_by_residue.png"



fig, ax = plt.subplots(figsize=(11, 4))

ax.scatter(data["res_idx_global"], data["plddt"], s=12)

ax.set_xlabel("Residue index (global, N→C)")

ax.set_ylabel("pLDDT")

ax.set_title(f"AlphaFold fragment pLDDT by residue — {proteinName} ({_experimentName})")

ax.set_ylim(0, 100)

ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.6)

for x in sorted(set(data["n"])):

    ax.axvline(x=x, linestyle=":", linewidth=0.6, alpha=0.6)



fig.tight_layout()

fig.savefig(str(out_png), dpi=220, bbox_inches="tight")

plt.close(fig)



# Verify write

try:

    size = out_png.stat().st_size

    if size == 0:

        raise IOError("File size is 0 bytes")

    print(f"[SAVED] PNG -> {out_png} ({size} bytes)")

except Exception as e:

    raise RuntimeError(f"Plot did not save correctly: {e}\nTried path: {out_png}")

