# python

| Folder | Contents |
|---|---|
| `plots/` | One script per paper figure. Each reads `data/` and writes `results/python_plots/` |
| `experiments/` | Feasibility-region analysis (Fig. 3) and success heat-maps from the MATLAB grid runs |
| `models/sip/` | Python port of the SIP GVS model: Lie-group operators, forward-pass terms, gravity stiffness `dG/dq` |
| `utils/paths.py` | Repository-relative paths. Set `SOFTROBOT_RESULTS_DIR` to write figures elsewhere |
| `tests/` | pytest suite; run `python3 -m pytest` from the repository root |

```bash
python3 -m pip install -r python/requirements.txt
python3 python/plots/plot_disturbance_results.py
```
