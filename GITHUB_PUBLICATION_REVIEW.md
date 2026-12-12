# GitHub publication review

**Status:** Public portfolio target; local repository only, no commits or remote. The first commit still needs a curated code-first file list.

- **Code:** MIT license added for original code and documentation only; see LICENSE_SCOPE.md. It does not grant rights to data or other third-party material.
- **Data source:** OpenStreetMap relation 284540, licensed under ODbL. Keep the existing attribution, provide the license link, and review share-alike requirements for distributed derived databases.
- **Attribution:** The chart already displays “© OpenStreetMap contributors (ODbL)”; the README and methodology link to the OSM copyright page.
- **Scope:** The corridor width is synthetic. The optimized line is not a real lap-time or vehicle-dynamics result.
- **Local source cache:** `data/raw/` is excluded by `.gitignore`; the project can re-fetch the relation during a documented build.
- **Public release boundary:** OSM-derived outputs may be redistributable with ODbL obligations; confirm share-alike and attribution details for every dataset before including processed geometry or charts.
