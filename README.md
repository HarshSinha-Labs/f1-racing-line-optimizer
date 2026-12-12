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
