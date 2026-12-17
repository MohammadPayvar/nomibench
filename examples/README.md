# Examples

## `quickstart.py`

A complete benchmark of one nomination source on simulated genes: calibration, the matched negative control and
the contrast. It runs in about a minute and needs no data.

```bash
python examples/quickstart.py
```

## `open_microglia_layers.py`: paper 1's microglia-layer estimates from open data

Reproduces paper 1's G1 estimates on its two microglia evidence layers (SingleBrain and MiGA3), which are printed in
Additional file 2, sheet S18, from openly licensed inputs alone. It compares each estimate with the printed value
(odds ratio and profile 95% interval to three decimals, supported and nominated gene counts exactly) and exits with
status 1 if any differs.

| Input | What it is | Licence of the source data |
|---|---|---|
| `--af3` | Paper 1's Additional file 3: per-gene SMR/HEIDI results on the two microglia layers (sheets `SB`, `M3`; column `supported`) | SingleBrain, CC BY 4.0; the AD GWAS summary statistics are public |
| `--af5` | Paper 1's Additional file 5: the layers' discoverability covariates (sheets `SB_covariates`, `M3_covariates`) and the Open Targets nomination sets as used (sheet `OT_gene_sets`) | Open Targets Platform, CC0 1.0 |
| `--agora` (optional) | Agora's nominated-target list, data version 119 of Synapse `syn13363290` | Agora (open access; no redistribution licence stated), so not redistributed with the paper |

```bash
# the ten Open Targets estimates (E5g, E5c, E5c_naive, E5e, E5d on each layer), about ten seconds
python examples/open_microglia_layers.py --af3 Additional_file_3_microglia_per_gene.xlsx \
                                         --af5 Additional_file_5_open_inputs.xlsx

# add Agora's list for the four Agora estimates (E5a, E5b on each layer)
python examples/open_microglia_layers.py --af3 ... --af5 ... --agora agora_targets.json

# and the matched negative control NC_E5a on both layers (2 x 1,000 sets; about a minute)
python examples/open_microglia_layers.py --af3 ... --af5 ... --agora agora_targets.json --controls
```

**Getting Agora's list.** Paper 1 used data version 119 of `syn13363290`, retrieved from Agora's web service
(agora.adknowledgeportal.org, `api/v1/comparison-tools/targets`) on 28 September 2026. The web service serves
the current version. Synapse keeps earlier versions of the file; with a free Synapse account and the
`synapseclient` package, version 119 is one command:

```bash
synapse get -v 119 syn13363290
```

The example reads JSON (a list of target records, or an object that holds one, as the web service returns it)
or CSV (`input_data` names joined by `;`). It needs the fields `ensembl_gene_id` and `input_data`, stops and
names them if either is missing, and prints a note when a JSON file records a data version other than 119.
E5a is the set of targets whose `input_data` contains none of Genetics, Risk Scores and Unknown; E5b the targets
whose `input_data` contains Genetics (paper 1, Methods, nomination sets).

**What the example does.** Per layer and nomination set it fits the propensity score (logistic regression of
membership on the five discoverability covariates; the number of contributing cohorts linear, the others as
centred 3-df cubic regression splines), then G1: Firth logistic regression of support on membership and a spline
of the logit propensity score, with a profile penalised-likelihood interval. E5c_naive is analysed among the genes
without Open Targets genetic evidence (outside E5g). With `--controls`, NC_E5a draws 1,000 sets of E5a's size from
the non-members with probability proportional to the propensity odds, with paper 1's seeds (amendment A5) and its
registered Firth iteration cap of 100, and reports the share of sets with P < 0.05 (paper 1: SingleBrain 0.058,
MiGA3 0.039).

**What it does not cover.** The bulk-cortex (MetaBrain) layer, RADC network exposures (E1, E1w, E2) and the
controls built on them need data that cannot be redistributed. `repro/paper1/` describes those steps.
