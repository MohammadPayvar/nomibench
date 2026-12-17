"""Reproduce paper 1's microglia-layer estimates from open data alone (Payvar, Additional file 2, sheet S18).

    python examples/open_microglia_layers.py --af3 "Additional file 3.xlsx" --af5 "Additional file 5.xlsx"
    python examples/open_microglia_layers.py --af3 ... --af5 ... --agora agora_v119.csv [--controls]

Inputs (none ships with nomibench):
  --af3     Additional file 3: per-gene SMR/HEIDI results of the two SingleBrain microglia layers (sheets SB, M3;
            column ``supported``). Open data: SingleBrain (CC BY 4.0) and the public AD GWAS.
  --af5     Additional file 5: the layers' discoverability covariates (sheets SB_covariates, M3_covariates) and the
            Open Targets nomination sets as used (sheet OT_gene_sets; Open Targets Platform data are CC0).
  --agora   optional. Agora's nominated-target list, data version 119 of Synapse syn13363290, as JSON or CSV with the
            fields ensembl_gene_id and input_data (examples/README.md says how to get it). The paper does not
            redistribute Agora's list.

What it does, per layer and nomination set:
  1. the propensity score: logistic regression of membership on the layer's covariates (Tier P_L); the number of
     contributing cohorts (x_nd) enters linearly, the others as centred 3-df cubic regression splines;
  2. G1: Firth logistic regression of support on membership and a spline of the logit propensity score, with a
     profile penalised-likelihood 95% interval;
  3. with ``--controls`` and ``--agora``: the matched negative control NC_E5a (1,000 sets drawn with probability
     proportional to the propensity odds, seeds as paper 1's amendment A5, Firth cap 100 as registered).
The printed values are compared with the paper's (three decimals; event counts exactly). Exit status 1 if any differs.
"""
import argparse
import json
import sys
import warnings

import numpy as np
import pandas as pd

from nomibench.estimators import g1, g1_design
from nomibench.firth import REGISTERED_MAXIT, firth_lrt
from nomibench.negative_control import draw_sets
from nomibench.propensity import fit_ps

COVARIATES = ["x_z", "x_snp", "x_nd", "x_len", "x_den"]
LINEAR = ("x_nd",)
AGORA_GENETIC_INPUTS = {"Genetics", "Risk Scores", "Unknown"}          # paper 1: E5a has none of them
SEED_A5 = 20260928                                                    # paper 1, amendment A5
A5_EXPOSURES = ["E5a", "E5c", "E5g", "E5b", "E5e", "E5d", "E5c_naive"]
A5_SCENARIOS = ["N0", "N1", "N2", "P-GW_OR1.5", "P-GW_OR2.0", "P-GW_OR2.7", "NC"]

# Additional file 2, sheet S18: G1 OR, profile 95% interval, supported members / members.
PRINTED = {
    ("SB", "E5c"): (0.843, 0.229, 2.206, 3, 103), ("SB", "E5c_naive"): (1.258, 0.253, 3.903, 2, 82),
    ("SB", "E5e"): (2.341, 1.289, 4.080, 17, 237), ("SB", "E5d"): (1.343, 0.816, 2.229, 36, 772),
    ("SB", "E5g"): (5.336, 3.143, 8.998, 28, 244), ("SB", "E5a"): (0.751, 0.153, 2.257, 2, 78),
    ("SB", "E5b"): (9.640, 4.885, 18.303, 15, 62),
    ("M3", "E5c"): (2.295, 0.711, 5.905, 4, 58), ("M3", "E5c_naive"): (2.031, 0.394, 6.793, 2, 49),
    ("M3", "E5e"): (3.114, 1.461, 6.251, 11, 157), ("M3", "E5d"): (1.213, 0.632, 2.299, 18, 430),
    ("M3", "E5g"): (4.686, 2.331, 9.183, 15, 141), ("M3", "E5a"): (6.510, 1.945, 17.903, 4, 29),
    ("M3", "E5b"): (6.253, 2.558, 14.036, 8, 47),
}
PRINTED_NC_E5A = {"SB": 0.058, "M3": 0.039}                           # rejection at P < 0.05 of 1,000 matched sets


def read_sheet(path, sheet):
    return pd.read_excel(path, sheet_name=sheet, dtype={"probeID": str, "ensembl_id": str})


def layer_table(af3, af5, layer):
    """Genes the layer tests, with support and covariates (the layer's analysis set U_L)."""
    smr = read_sheet(af3, layer)[["probeID", "supported"]].rename(columns={"probeID": "ensembl_id"})
    cov = read_sheet(af5, f"{layer}_covariates")[["ensembl_id"] + COVARIATES]
    D = smr.merge(cov, on="ensembl_id", how="inner", validate="one_to_one")
    D = D[D[COVARIATES].notna().all(axis=1)].reset_index(drop=True)
    D["Y"] = D.supported.astype(bool).astype(float)
    return D


def read_agora(path):
    """Agora's nominated targets as (gene id, set of input-data types) rows, from a CSV (``input_data`` names joined
    by ``;``) or a JSON file (a list of target records, or an object holding one, as Agora's web service returns)."""
    if path.lower().endswith(".json"):
        with open(path, encoding="utf-8") as fh:
            j = json.load(fh)
        version = None
        if isinstance(j, dict):
            dv = j.get("data_version")
            version = str(dv.get("data_version")) if isinstance(dv, dict) else None
            lists = [v for v in j.values() if isinstance(v, list) and v and isinstance(v[0], dict)
                     and "ensembl_gene_id" in v[0]]
            if len(lists) != 1:
                sys.exit("--agora: no single list of target records with an ensembl_gene_id field in the JSON file")
            j = lists[0]
        a = pd.DataFrame(j)
        if version is not None and version != "119":
            print(f"note: the Agora file is data version {version}; the paper used version 119 (E5a, E5b may differ)")
    else:
        a = pd.read_csv(path, dtype=str, keep_default_na=False)
    missing = {"ensembl_gene_id", "input_data"} - set(a.columns)
    if missing:
        sys.exit(f"--agora lacks the fields {sorted(missing)}")
    def split(v):
        return {str(t).strip() for t in (v if isinstance(v, list) else str(v).split(";")) if str(t).strip()}

    return a.ensembl_gene_id.astype(str).str.strip(), a.input_data.map(split)


def nomination_sets(af5, agora):
    ot = read_sheet(af5, "OT_gene_sets")
    sets = {ex: set(ot.ensembl_id[ot[ex] == 1]) for ex in ("E5g", "E5c", "E5c_naive", "E5e", "E5d")}
    if agora:
        ids, inputs = read_agora(agora)
        sets["E5a"] = set(ids[inputs.map(lambda s: not (s & AGORA_GENETIC_INPUTS))])
        sets["E5b"] = set(ids[inputs.map(lambda s: "Genetics" in s)])
    return sets


def analysis_set(D, sets, ex):
    """Each set against the layer's other genes; E5c_naive within genes without Open Targets genetic evidence."""
    Ds = D[~D.ensembl_id.isin(sets["E5g"])] if ex == "E5c_naive" else D
    Ds = Ds.reset_index(drop=True).copy()
    Ds["E"] = Ds.ensembl_id.isin(sets[ex]).astype(float)
    return Ds


def usable(D):
    return [c for c in COVARIATES if D[c].nunique() > 1]               # a constant covariate is dropped (A9)


def nc_e5a(D, sets, n_sets=1000):
    """Paper 1's NC_E5a on one layer: matched sets of E5a's size among non-members; rejection at P < 0.05."""
    Ds = analysis_set(D, sets, "E5a")
    cols = usable(Ds)
    E = Ds.E.values
    nonE = E == 0
    ps = fit_ps(Ds, "E", cols, [c for c in LINEAR if c in cols]).ps
    tree = {ex: dict(zip(A5_SCENARIOS, ch.spawn(len(A5_SCENARIOS))))
            for ex, ch in zip(A5_EXPOSURES, np.random.SeedSequence(SEED_A5).spawn(len(A5_EXPOSURES)))}
    draws = draw_sets(ps, nonE, int(E.sum()), n_sets, np.random.default_rng(tree["E5a"]["NC"]))
    D0 = Ds[nonE].reset_index(drop=True)
    y0 = D0.Y.values
    cols0 = usable(D0)
    p = []
    with warnings.catch_warnings(record=True) as caught:             # iteration caps as registered; counted below
        warnings.simplefilter("always")
        for idx in draws:
            S = np.zeros(len(D0))
            S[idx] = 1.0
            try:
                lps = fit_ps(D0.assign(S=S), "S", cols0, [c for c in LINEAR if c in cols0]).logit
                p.append(firth_lrt(g1_design(lps, S), y0, 1, maxit=REGISTERED_MAXIT).pvalue)
            except Exception:                                          # a failed fit counts as not rejecting
                p.append(np.nan)
    msgs = [str(w.message) for w in caught]
    n_ps = sum("Maximum Likelihood optimization failed" in m for m in msgs)
    n_firth = sum("firth_fit reached its iteration cap" in m for m in msgs)
    p = np.asarray(p, float)
    print(f"      NC_E5a: {n_sets} sets of {int(E.sum())}; {int(np.isnan(p).sum())} failed fits; warnings at the "
          f"iteration caps (paper 1 used the same caps): propensity score {n_ps}, Firth {n_firth}")
    return float(np.mean(np.nan_to_num(p, nan=1.0) < 0.05))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--af3", required=True)
    ap.add_argument("--af5", required=True)
    ap.add_argument("--agora", default=None)
    ap.add_argument("--controls", action="store_true", help="also run NC_E5a (needs --agora; about a minute)")
    a = ap.parse_args()
    sets = nomination_sets(a.af5, a.agora)
    order = ["E5g", "E5c", "E5c_naive", "E5e", "E5d"] + (["E5a", "E5b"] if a.agora else [])
    bad = 0
    print(f"{'layer':5s} {'set':10s} {'n':>5s} {'events':>8s} {'G1 OR (profile 95%)':>26s}   paper")
    for layer in ("SB", "M3"):
        D = layer_table(a.af3, a.af5, layer)
        for ex in order:
            Ds = analysis_set(D, sets, ex)
            cols = usable(Ds)
            ps = fit_ps(Ds, "E", cols, [c for c in LINEAR if c in cols])
            r = g1(Ds.Y.values, Ds.E.values, ps.logit)
            lo, hi = r.profile_or(0.95)
            got = (round(r.odds_ratio, 3), round(lo, 3), round(hi, 3), r.events_exposed, r.exposed)
            ref = PRINTED[(layer, ex)]
            ok = got == ref
            bad += not ok
            print(f"{layer:5s} {ex:10s} {len(Ds):5d} {r.events_exposed:3d}/{r.exposed:<4d} "
                  f"{got[0]:8.3f} ({got[1]:.3f}-{got[2]:.3f})   {'matches' if ok else f'DIFFERS: {ref}'}")
        if a.controls and a.agora:
            rej = nc_e5a(D, sets)
            ok = round(rej, 3) == PRINTED_NC_E5A[layer]
            bad += not ok
            print(f"{layer:5s} NC_E5a rejection {rej:.3f}   {'matches' if ok else f'DIFFERS: {PRINTED_NC_E5A[layer]}'}")
    print("all values match the paper" if not bad else f"{bad} value(s) differ from the paper")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
