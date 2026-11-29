# Tutorial: from a scenario to the figures

The whole path of a scenario: build the inputs, run mandyocjll and process the outputs. The commands below were run
for the handbook (`docs/apostila`), on a Mac mini with the conda environment `tapioca`.

## 1. Build a scenario with tapIOca

The simplest way is to draw the scenario in an SVG and let `tapioca-svg` write the inputs and the run script. The
examples of Mandyoc are already drawn in `examples/examples_svg`. The continental rift, with a 10 km mesh and 20 Myr:

```bash
conda activate tapioca
cd ~/opt/mandyocjll/examples/examples_svg/continental_rift
tapioca-svg continental_rift.svg -o inputs --dx 10 --dz 10 --time-max 20 \
    --code mandyocjll --system mac --ncores 4
```

`--code mandyocjll` (or `code = mandyocjll` in the `setup` shape of the SVG) makes the run script call mandyocjll;
`--system` chooses `run_mac.sh`, `run_linux.sh` or `run_hypatia.sh`. The folder `inputs` gets `param.txt`,
`interfaces.txt`, `input_temperature_0.txt`, `input_velocity_0.txt`, figures of the scenario
(`numerical_setup.png`, `initial_temperature.png`) and the run script. Edit `param.txt` before running if needed
(for example `step_print`).

## 2. Build a scenario without tapIOca

The inputs are plain text files; each example in `examples/` has a `make_inputs.py` that writes them
(`examples/continental_rift/make_inputs.py` is a good template):

- `interfaces.txt`: one line per property of the layers (`C`, `rho`, `H`, `A`, `n`, `Q`, `V` and, optional, `k`,
  `cohesion_min`, `cohesion_max`, `friction_angle_min`, `friction_angle_max`, `weakening_seed`), with one value per
  layer from the deepest to the shallowest; then one line per node of the top with the depth (m, negative) of each
  interface. In 3D there is one line per node `(i, j)`, with `i` (x) varying fastest.
- `input_temperature_0.txt`, `input_velocity_0.txt`: 4 header lines, then one value per node (the velocity: one
  per component), with x varying fastest, then y (3D), then z from the bottom to the top.
- `param.txt`: the keys of Mandyoc; [parameters.md](parameters.md) lists those read by mandyocjll.

## 3. Run

```bash
cd inputs
bash run_mac.sh
```

The script runs mandyocjll (the log goes to `FD.out`) and, if the run ends without error, creates the `.nc` files
(`tools/zarr2nc.py`), the snapshots and the video (scripts of `post_processing`) and zips the scenario. Without the
script, run mandyocjll in the folder of the scenario:

```bash
~/opt/mandyocjll/bin/mandyocjll -n 4                       # add -seed/-strain_seed if the scenario needs them
```

The rift above (161 × 31 nodes, 2,000 steps of 10 kyr) took 211 s with 4 ranks. On Hypatia, submit the script
written with `--system hypatia` (`sbatch run_hypatia.sh`).

## 4. Process the outputs

The zarr stores can be read with xarray, also while the run goes on:

```python
import xarray as xr
import matplotlib.pyplot as plt

T = xr.open_zarr("temperature.zarr").temperature        # dimensions (time, z, x)
v = xr.open_zarr("velocity.zarr")                       # vx, vz
lith = xr.open_zarr("lithology.zarr").lithology         # mesh 5 times finer (export_lithology = True)

print(T.time.values)                                    # times of the outputs (Myr)
T.sel(time=10, method="nearest").plot(cmap="inferno")   # temperature near 10 Myr
plt.savefig("temperature_10Myr.png")

profile = T.isel(time=-1).sel(x=800e3, method="nearest") # vertical profile at the center, last output
vz_top = v.vz.isel(z=-1)                                # vertical velocity at the top, all outputs
lith.isel(time=-1).plot(cmap="tab20")                   # lithology of the last output
```

To use the tools of tapIOca, which read NetCDF:

```bash
python ~/opt/mandyocjll/tools/zarr2nc.py .               # all the variables
python ~/opt/mandyocjll/tools/zarr2nc.py . temperature   # only the temperature
```

[outputs.md](outputs.md) describes every store.

## 5. A 3D scenario

A 3D scenario has `dimensions = 3` and the keys `ny` and `ly` in `param.txt`; the faces in y have the keys `front_*`
and `back_*`. The example `examples/continental_rift_non_dimensional/model2` is a 3D rift:

```bash
cd ~/opt/mandyocjll/examples/continental_rift_non_dimensional/model2
python make_inputs.py
~/opt/mandyocjll/bin/mandyocjll -n 4 -seed 0,2 -strain_seed 0.0,1.0
```

The outputs have the extra dimension `y` (`T.sel(y=30e3, method="nearest")` gives a section). The 3D model also has
what the 3D C++ code does not: magmatism, the periodic boundary, the surface tracking and processes (`surface.zarr`
then has the dimensions `(time, y, x)`), `T_initial` without `temperature_from_ascii`, and the lithology and
trajectory outputs.

## 6. Erosion and sedimentation with FastScape

`sp_mode = fastscape` replaces the surface processes of Mandyoc by FastScape (stream power erosion, hillslope
diffusion and, optionally, marine deposition). In `param.txt`:

```
sp_surface_tracking  = True
sp_surface_processes = True
sp_mode              = fastscape
fastscape_kf         = 1.0e-5       # m^(1-2m)/yr
fastscape_kd         = 1.0e-2       # m2/yr
fastscape_strip_width = 20000       # 2D: width of the river of the profile (m)
```

and a `sediment_layers.txt` with the layer that receives the sediments: the number of changes over time (here 0),
then the layer (counted from 0, the deepest), then a pair `time (Myr) layer` per change. A layer of its own for the
sediments (an interface with the properties of the sediments) makes them easy to see in the lithology:

```
0
5
```

[parameters.md](parameters.md#erosion-and-sedimentation-with-fastscape) lists the other keys (exponents,
deposition, boundaries, marine transport) and [numerics.md](numerics.md#erosion-and-sedimentation-with-fastscape)
explains the coupling. The units of the `fastscape_*` keys are those of FastScape: m and years.

## 7. Refined mesh

The mesh can have smaller elements in a band in x and in a band of depth. It stays structured: the band in x refines
the whole column of elements, the band of depth the whole row.

1. With tapIOca, put the zones in the `setup` (`refine_x = 550 km, 850 km, 2.5 km`, `refine_z = 0 km, 120 km,
   2.5 km`, the latter in depth below the top of the domain) or on the command line:

```bash
tapioca-svg rifting.svg -o rifting_refined --dx 10 --dz 10 --code mandyocjll \
    --refine-x "550, 850, 2.5" --refine-z "0, 120, 2.5"
```

2. Without tapIOca, start from a uniform scenario and use `tools/refined_mesh.py`, which builds the nodes and
   interpolates the inputs on them (z is the coordinate of mandyocjll, from -lz to 0):

```bash
python ~/opt/mandyocjll/tools/refined_mesh.py uniform refined --x 600e3 1000e3 5000 --z -100e3 0 5000
```

3. The folder has `x_nodes.txt`, `z_nodes.txt`, `mesh_from_ascii = True` and the new `nx` and `nz` in `param.txt`;
   mandyocjll prints the smallest element at the start (`mesh 205 x 43 (refined: smallest element 4997 x 4992 m)`).
4. Run as usual; the time step is limited by the smallest element.
5. The coordinates of the outputs are not equally spaced: plot with `pcolormesh`, not `imshow`:

```python
T = xr.open_zarr("temperature.zarr").temperature.isel(time=-1)
plt.pcolormesh(T.x / 1e3, T.z / 1e3, T, shading="auto")
```

## 8. Checkpoints and restart

1. Ask for checkpoints in `param.txt`: `snapshot_interval = 1000000` (years) and `snapshot_files = 2` (how many to
   keep). Each one is a folder `checkpoint_<step>` in the output folder (about 40 bytes per particle).
2. Restart with the options of the run and `-restart last` (or the name of a `checkpoint_<step>` folder):

```bash
~/opt/mandyocjll/bin/mandyocjll -n 40 -restart last
```

   The run continues at the step after the checkpoint and appends to the zarr stores; the number of ranks may
   change, and `time_max`, `step_max`, `step_print` and `snapshot_interval` may be changed before.
3. On Hypatia, add `-restart last` to the line `MANDYOC_OPTIONS=` of `run_hypatia.sh`, keep the old `FD.out` and
   `sbatch run_hypatia.sh` again.

## 9. A complete 3D scenario

The 3D model has what the 3D C++ code does not. In the `param.txt` of `examples/continental_rift_non_dimensional/model2`:

```
RK4                  = Runge-Kutta
magmatism            = on
magmatism_extraction = on
sp_surface_tracking  = True
sp_surface_processes = True
sp_mode              = theunissen_sedimentation
export_lithology     = True
```

with a `sediment_layers.txt` (`0` and the layer of the sediments) and a `sedimentation_rate.txt` (`1` and `0 25`).
The sedimentation modes are those of 2D applied to each row in x. `periodic_boundary = True` makes the domain
periodic in x (with free slip at the top and at the bottom, fix the tangential velocity on one face). The outputs
have the dimension `y`; `surface.zarr` has `(time, y, x)` and the lithology is on a mesh 2 times finer than the
elements.

