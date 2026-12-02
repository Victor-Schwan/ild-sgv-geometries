# ild-sgv-geometries

[SGV](https://gitlab.desy.de/mikael.berggren/sgv) detector descriptions (`.inp`) and steering files of ILD at different colliders, one directory per collider. Each geometry approximates a DD4hep model of [k4geo](https://github.com/key4hep/k4geo) and is run with its own steering file.

| Collider | Geometry                           | DD4hep model                                             | Steering                         |
| -------- | ---------------------------------- | -------------------------------------------------------- | -------------------------------- |
| ILC      | `ilc/sgv_geo_ILD_l5_v02.inp`       | `ILD_l5_v02` (based on the upstream SGV ILD-IDR example) | `ilc/sgv_ild_ilc.steer`          |
| FCC-ee   | `fcc-ee/sgv_geo_ILD_FCCee_v01.inp` | `ILD_FCCee_v01`                                          | `fcc-ee/sgv_ild_fccee_v01.steer` |
| FCC-ee   | `fcc-ee/sgv_geo_ILD_FCCee_v02.inp` | `ILD_FCCee_v02`                                          | `fcc-ee/sgv_ild_fccee_v02.steer` |

The steering files differ in the codes that label SGV's layers with the subdetector numbers of full simulation, so each geometry has its own:

- `TRACKER_CODES` and `TRACKER_NDF_PER_LAYER` give the track hit numbers per subdetector (DD4hep detector IDs). They depend on the order of the tracking layers, so they change when a tracking layer is added, removed, renamed or moved past a layer of another name.
- `CALORIMETER_CODES` gives the order of the cluster subdetector energies the downstream processors expect (ECAL, HCAL, yoke, LCAL, LHCAL, BCAL); it must match the calorimeter layers of the geometry.

`utils/plot_sgv_geometry.py` draws geometries as r-z views (`--help`).

## Changing a geometry

Changes are made via pull requests. After changing a geometry or steering file, check the tracker codes, with the key4hep release SGV was built with and SGV's `sgvenv.sh` sourced:

```bash
python utils/check_tracker_codes.py           # all geometries; exit code 1 on a mismatch
python utils/check_tracker_codes.py --write   # write the expected values into the steering files
```

A new geometry has to be added to `GEOMETRIES` in `utils/check_tracker_codes.py`, with the layer-name patterns of its DD4hep model, and to the table above.

The history up to the import comes from [ILDAnaSoft/HInv_ExScalar](https://github.com/ILDAnaSoft/HInv_ExScalar).
