# Convex Monotiles

Reinhardt-style families of convex monotiles: triangle, quadrilateral, 15 pentagon types, 3 hexagon types.
Labels: family · k (isohedral number: tile orbits under the tiling's symmetry) · orbifold name of the symmetry group.

- `families.js` — the defining equations of each family (Wikipedia "Pentagonal tiling" conditions; vertices CCW, side a = E→A) and vertex-drag projection.
- `tiler.js` — periodic tilings as (wallpaper group, k tile orbits); overlap-area search, contact equations for continuation while dragging.
- `solutions.js` — generated offline: a member of each family plus a perfect tiling of it.
- `edgesym-derive.mjs` → `edgesym-data.js` (experiment, run `node edgesym-derive.mjs`): from each stored tiling, the linear constraints its edge symmetries impose — corner-angle sums at each vertex point, edge-length sums along each line — plus a gluing tree that rebuilds the cell from the tile.
- `edgesym.js` — parametrizes each type directly by those constraints (angles affine, sides linear, closure projected linearly; one scalar closure equation when only two side lengths are free), lays the tile down by turtle, and glues the cell together; no projection onto family equations and no tiling solver. Toggle in the app: "constraints: edge symmetries / family equations".
- Dragging in edge-symmetry mode holds the symmetry group fixed in the plane (lattice, rotation centers, mirror/glide lines); a vertex moves only as far as that allows (`dragFixed`, predictor–corrector on the group's null space). Types where that leaves no motion at all (p6–p12: too few tile parameters for their group) instead hold one rotation center fixed and let the lattice change as little as possible (`dragRelaxed`). Gray tics show each vertex's freest direction; a translucent gray disk marks a vertex free in both directions.
