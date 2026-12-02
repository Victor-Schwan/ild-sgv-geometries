# ild-sgv-geometries

[SGV](https://gitlab.desy.de/mikael.berggren/sgv) detector descriptions (`.inp`) and steering files of ILD at different colliders, one directory per collider. Each geometry approximates a DD4hep model of [k4geo](https://github.com/key4hep/k4geo) and is run with the steering file of its directory.

| Collider | Geometry                           | DD4hep model                                             | Steering                     |
| -------- | ---------------------------------- | -------------------------------------------------------- | ---------------------------- |
| ILC      | `ilc/sgv_geo_ILD_l5_v02.inp`       | `ILD_l5_v02` (based on the upstream SGV ILD-IDR example) | `ilc/sgv_ild_ilc.steer`      |
| FCC-ee   | `fcc-ee/sgv_geo_ILD_FCCee_v01.inp` | `ILD_FCCee_v01`                                          | `fcc-ee/sgv_ild_fccee.steer` |
| FCC-ee   | `fcc-ee/sgv_geo_ILD_FCCee_v02.inp` | `ILD_FCCee_v02`                                          | `fcc-ee/sgv_ild_fccee.steer` |

The steering files differ in `CALORIMETER_CODES`, which must match the calorimeter layers of the geometry: SGV writes the cluster subdetector energies in the order the downstream processors expect (ECAL, HCAL, yoke, LCAL, LHCAL, BCAL) only if this list fits the geometry's layer order.

`utils/plot_sgv_geometry.py` draws geometries as r-z views (`--help`).

The history up to the import comes from [ILDAnaSoft/HInv_ExScalar](https://github.com/ILDAnaSoft/HInv_ExScalar).
