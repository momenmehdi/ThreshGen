# Development checks

Exploratory code written while the analysis was being designed. **It is not part of the analysis in `analysis/`, and no result of the study comes from it.** It is kept as a record.

| Folder | Content | Needs |
|---|---|---|
| `pilot/` | Python simulation used to compare designs: `python pilot_sim.py OUTPUT.jsonl REPLICATES` | numpy, scipy |
| `chicken-check/` | Python check of how sex and the constant in log(y + c) affect the chicken results | the chicken files, and tables of the first version of the study, which are not here |
| `fast-sampler/` | first version of the samplers, later replaced by the package, and its comparison with the original code | the original code, which is not here |
