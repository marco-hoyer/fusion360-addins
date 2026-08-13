# fusion360-addins

Collection of scripts and add-ins for the Fusion 360 Python API.

## Structure

Each script/add-in lives in its own subfolder whose name exactly matches the
name of the `.py` file it contains – this is a Fusion 360 requirement
(`ScriptName/ScriptName.py`):

```
fusion360-addins/
└── BeeHousePattern/
    └── BeeHousePattern.py
```

## Installing in Fusion 360

When opening `Utilities → Add-Ins → Scripts and Add-Ins` (Shift+S), Fusion
360 automatically scans the following folder for scripts:

- macOS: `~/Library/Application Support/Autodesk/Autodesk Fusion 360/API/Scripts/`
- Windows: `%appdata%\Autodesk\Autodesk Fusion 360\API\Scripts\`

For Fusion to find a script from this repo, a symlink is created from the
Fusion API folder to the corresponding subfolder here. `sync_symlinks.sh` in
the repo root does this automatically for all script/add-in folders (it
recognizes them by a matching `.py` file) and leaves existing, correctly
linked entries untouched:

```bash
make symlink                    # equivalent to: ./sync_symlinks.sh

./sync_symlinks.sh              # link all scripts/add-ins
./sync_symlinks.sh --dry-run    # only show what would happen
./sync_symlinks.sh --remove     # remove all symlinks it set
```

A folder with a `<name>.manifest` containing `"type": "addin"` gets linked
into `API/AddIns`, everything else into `API/Scripts`. Real folders (not
symlinks) at the target location are never touched, only reported.

This way the repo stays the single source of truth – changes to a file here
are visible in Fusion immediately, without copying anything. Currently the
script only supports macOS (the Fusion path is hardcoded there).

Then in Fusion: **Scripts** tab → select the script → **Run**.

## Scripts

### BeeHousePattern

Creates a randomly distributed pattern of holes with a bowl-shaped entrance
pocket on a selected planar face – intended for the front panel of an
insect house/bee hotel.

![beehouse pattern example](BeeHousePattern/example.png "Example")

**Geometry per hole:**
- flat, bowl-shaped pocket (spherical-cap geometry; depth relative to the
  opening width adjustable via `POCKET_DEPTH_RATIO`, `1.0` = true
  hemisphere, smaller = flatter)
- straight bore behind it, on the same axis, reaching through the rest of
  the panel thickness
- bore diameter is chosen randomly per hole between `HOLE_DIAMETER_MIN` and
  `HOLE_DIAMETER_MAX` (default 5–10 mm)

**Distribution:** Poisson-disc sampling (Bridson's algorithm) instead of a
plain random grid – fills the face until it's actually saturated, instead of
giving up after a fixed number of failed attempts. The pockets are allowed
to overlap a bit on purpose (`POCKET_OVERLAP`), while the actual bores stay
separated by `HOLE_GAP` so they don't merge into each other. On top of that,
a minimum distance to the real (also non-rectangular) edge of the selected
face applies (`EDGE_MARGIN`).

**Usage:** start the script, click the front face of the panel in the 3D
model – done. All parameters (diameters, spacing, pocket depth, drilling
direction) can be adjusted at the top of the file.

**Implementation:** uses `TemporaryBRepManager` to create sphere/cylinder
primitives plus `BaseFeature` + `CombineFeatures` (cut) to subtract them
parametrically from the panel. Individual points that fail (e.g. near the
edge) are skipped and cleaned up automatically, instead of aborting the
whole script or leaving geometry corpses behind.

**Tests:** the `adsk` import is guarded by `try/except`, so the file can
also be imported outside of Fusion. `test_bee_house_pattern.py` covers two
tiers in a single file:

1. The pure geometry and sampling logic (point-in-polygon, spacing rules,
   Poisson-disc sampling) with plain `unittest`, no `adsk` at all.
2. The actually used `adsk` API surface (class/method names, argument
   counts, attributes), checked against the
   [`adsk` stub package](https://pypi.org/project/adsk/) on PyPI
   (`requirements.txt`, installed in `.venv/`). **Important:** the stubs are
   pure signature placeholders with no real geometry engine
   (`Point3D.create(1,2,3).x` always returns `0.0`, for example) – they
   catch typos and wrong arguments/attributes, but no Fusion-internal
   runtime errors (like the "stale reference" bugs the script had to work
   through when it was first built). This test class is skipped
   automatically if `adsk` isn't installed – tier 1 still runs.

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt   # one-time setup

make test   # finds all test_*.py in the repo, uses .venv if present
```

Actual geometric correctness (do real pockets form instead of bosses, do
references stay valid after several cuts, …) remains manual testing in real
Fusion.
