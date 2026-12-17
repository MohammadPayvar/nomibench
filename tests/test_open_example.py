"""examples/open_microglia_layers.py on synthetic workbooks (no real genes): readers, set rules and exit status."""
import importlib.util
import json
import os
import sys

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("openpyxl")

EXAMPLE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "examples",
                       "open_microglia_layers.py")


@pytest.fixture(scope="module")
def ex():
    spec = importlib.util.spec_from_file_location("open_microglia_layers", EXAMPLE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


AGORA = [("G1", ["Genetics", "RNA"]), ("G2", ["RNA", "Protein"]), ("G3", ["Risk Scores"]),
         ("G4", ["Unknown", "RNA"]), ("G5", ["Clinical"]), ("G6", ["Genetics"])]


def test_agora_csv_and_json_agree(ex, tmp_path):
    csv = tmp_path / "a.csv"
    pd.DataFrame({"ensembl_gene_id": [g for g, _ in AGORA], "hgnc_symbol": "x",
                  "input_data": [";".join(i) for _, i in AGORA]}).to_csv(csv, index=False)
    js = tmp_path / "a.json"
    js.write_text(json.dumps({"data_version": {"data_file": "syn13363290", "data_version": "119"},
                              "nominatedTargets": [{"ensembl_gene_id": g, "input_data": i} for g, i in AGORA]}))
    lst = tmp_path / "b.json"
    lst.write_text(json.dumps([{"ensembl_gene_id": g, "input_data": i} for g, i in AGORA]))
    got = [ex.read_agora(str(p)) for p in (csv, js, lst)]
    for ids, inputs in got[1:]:
        assert list(ids) == list(got[0][0]) and list(inputs) == list(got[0][1])
    ids, inputs = got[0]
    e5a = set(ids[inputs.map(lambda s: not (s & ex.AGORA_GENETIC_INPUTS))])
    e5b = set(ids[inputs.map(lambda s: "Genetics" in s)])
    assert e5a == {"G2", "G5"} and e5b == {"G1", "G6"}


def test_agora_other_version_is_flagged(ex, tmp_path, capsys):
    js = tmp_path / "a.json"
    js.write_text(json.dumps({"data_version": {"data_version": "120"},
                              "nominatedTargets": [{"ensembl_gene_id": "G1", "input_data": ["RNA"]}]}))
    ex.read_agora(str(js))
    assert "data version 120" in capsys.readouterr().out


def test_agora_missing_field_stops(ex, tmp_path):
    csv = tmp_path / "a.csv"
    pd.DataFrame({"ensembl_gene_id": ["G1"], "inputs": ["RNA"]}).to_csv(csv, index=False)
    with pytest.raises(SystemExit):
        ex.read_agora(str(csv))


def test_naive_set_excludes_genetic_evidence(ex):
    D = pd.DataFrame({"ensembl_id": [f"G{i}" for i in range(6)], "Y": 0.0})
    sets = {"E5g": {"G0", "G1"}, "E5c_naive": {"G1", "G2"}, "E5c": {"G1", "G2"}}
    naive = ex.analysis_set(D, sets, "E5c_naive")
    assert list(naive.ensembl_id) == ["G2", "G3", "G4", "G5"] and naive.E.tolist() == [1, 0, 0, 0]
    assert ex.analysis_set(D, sets, "E5c").E.sum() == 2


def _workbooks(tmp_path, n=700, seed=3):
    rng = np.random.default_rng(seed)
    ids = [f"ENSG{i:011d}" for i in range(n)]
    cov = pd.DataFrame({"ensembl_id": ids, "symbol": "x", "x_z": rng.normal(size=n), "x_snp": rng.normal(3, .2, n),
                        "x_nd": rng.integers(1, 4, n).astype(float), "x_len": rng.normal(4.5, .4, n),
                        "x_den": rng.normal(size=n)})
    sup = rng.binomial(1, 1 / (1 + np.exp(-(-2.6 + 0.8 * cov.x_z)))).astype(bool)
    af3, af5 = tmp_path / "af3.xlsx", tmp_path / "af5.xlsx"
    with pd.ExcelWriter(af3) as w:
        for k in ("SB", "M3"):
            pd.DataFrame({"probeID": ids, "supported": sup}).to_excel(w, sheet_name=k, index=False)
    sets = {s: rng.random(n) < p for s, p in (("E5g", .15), ("E5c", .08), ("E5e", .15), ("E5d", .4))}
    sets["E5c_naive"] = sets["E5c"] & ~sets["E5g"]
    with pd.ExcelWriter(af5) as w:
        pd.DataFrame({"ensembl_id": ids, **{s: v.astype(int) for s, v in sets.items()}}).to_excel(
            w, sheet_name="OT_gene_sets", index=False)
        for k in ("SB", "M3"):
            cov.to_excel(w, sheet_name=f"{k}_covariates", index=False)
    return af3, af5


def test_synthetic_run_reports_differences(ex, tmp_path, monkeypatch, capsys):
    af3, af5 = _workbooks(tmp_path)
    monkeypatch.setattr(sys, "argv", ["x", "--af3", str(af3), "--af5", str(af5)])
    with pytest.raises(SystemExit) as e:
        ex.main()
    out = capsys.readouterr().out
    assert e.value.code == 1 and "10 value(s) differ" in out
    assert out.count("DIFFERS") == 10
