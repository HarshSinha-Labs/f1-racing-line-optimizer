# F1 Racing-Line Optimizer

A geometry-only optimization exercise that smooths a circuit reference path under an assumed lateral corridor. It demonstrates numerical optimization and spatial data handling; it is not a lap-time simulator.

## What the code does

- Retrieves a circuit outline from OpenStreetMap.
- Stitches and resamples the reference geometry.
- Optimizes a candidate line against a discrete curvature objective and corridor bounds.
- Produces local quality records and a visualization.

The corridor assumptions are synthetic. No vehicle dynamics, tyre model, speed profile, or validated lap-time improvement is included.

## Run locally

```powershell
python -m pip install -r requirements.txt
python src\build_line_optimizer.py
```

The first run requires network access. OSM source and derived geometry and generated charts are excluded from this public repository by default. Attribute OpenStreetMap and review ODbL obligations before distributing derived databases.

## License and data

MIT applies to original project code and documentation only. OSM data and generated outputs are excluded; see [license scope](LICENSE_SCOPE.md) and the [publication review](GITHUB_PUBLICATION_REVIEW.md).


## Multi-circuit explorer

The interactive dashboard covers 23 venues from the 2026 calendar and 17 additional archived outlines. Select a circuit to compare the reference and bounded candidate, inspect a map location, or adjust the blend and offset limit.

```powershell
python src\build_line_optimizer.py
python src\build_multi_circuit.py
python dashboard\build_dashboard.py
```

Open `outputs/interactive_dashboard.html`. The first build needs network access to obtain the pinned circuit dataset and the original Barcelona OSM extract. Later runs use the local snapshots.

Barcelona retains the original OpenStreetMap study. Other outlines use [Tomislav Bacinger’s circuit dataset](https://github.com/bacinger/f1-circuits/tree/fda4a2f74728fa033c81ba8d3b628966a4a095d2) under MIT. The [2026 calendar](https://www.formula1.com/en/racing/2026) identifies the calendar venues. The Bahrain GP in Malaysia uses the Sepang outline.

Each line minimizes a geometric curvature objective within a synthetic 12 m corridor with a 1.5 m margin. Results do not establish the fastest racing line or a lap-time gain. Community outlines can differ from current surveyed layouts. Quality results and source hashes are written to `data/processed/circuits/`.

## Live interactive dashboard

Open the [interactive dashboard](https://vibe-coder-harsh.github.io/f1-racing-line-optimizer/) in a browser. The dashboard includes a visible **Data credits** link with source notes and usage limits.

