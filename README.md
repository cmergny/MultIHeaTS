<div align="center">

# MultIHeaTS

MultIHeaTS is a Multi-layered Implicit Heat Transfer Solver.

<div align="center">
   <img src="mheats_logo.png" width="150" style="margin-left: 500px;" />
</div>
<p>

It is an implicit numerical model that simulates and predicts the surface temperature in 1D multi-layered planetary surfaces exposed to solar radiation.

[Getting started](#getting-started) •
[Installation](#installation) •
[How to Use](#how-to-use) •
[Configuration](#configuration) •
[License](#license)

</div>

# Getting Started

<div align="center">
 <img src="temp_evo.gif" width="450" />
</div>

Showcase of what the solver can output for a bi-layer surface profile on Japet. Note that here the interface is located around 32 cm.
Additional figures may be found in the _examples_ directory.

## Dependencies

- python
- git
- uv

## Installation

Copy the project locally using git clone:

```bash
# Using SSH
git clone git@github.com:cmergny/MultIHeaTS.git

# Using HTTPS
git clone https://github.com/cmergny/MultIHeaTS.git
```

Then, you'll need to go into the freshly clones repository and create a local Python environment `.venv` using uv.

```bash
cd MultIHeaTS
uv sync --no-dev
```

# How to use

Make sure to activate the python environment before executing anything.
An example script is available to see what the algorithm output for a pre-defined profile:

```bash
# With Python's venv (activated)
cd path_to_multiheats/examples/
python example_1.py

# With uv
uv run multiheats/examples/example_1.py
```

After iterating over all timestep the script should output a matplotlib figure and an animation.

# Configuration

I suggest first copying the `example_1.py` file to use it as a template.
Personal modifications can be written directly in the python code of this file.

### Changing the Simulation Parameters

The albedo, emissivity of the surface, depth array, etc... can be modified as shown in the `examples/example_1.py` file.

```python
# PARAMETERS
nx = 100  # Grid points
xmin, xmax = 0, 2  # depth limits (m)
alb = 0.2  # Albedo
eps = 1.0  # Emissivity
nday = 200  # Nbr of days
step_per_day = int(1e2)  # Points per day
distance = 9.51 * cst.UA  # Distance to sun (m)
period = 79.3 * cst.EARTH_DAY  # Diurnal period (s)

# TOP
cond_top = 0.01
rho_top = 917.0
cp_top = 839
# BOTTOM
cond_bot = cond_top / 2
rho_bot = rho_top / 2
```

### Changing the Surface Profiles

The solver is meant to be working for any type of multi-layered surfaces.
The surface material property profiles may be changed directly inside the _create_profile.py_ python script.

For example to change the values of an homogeneous profile, change the arguments `cond`, `rho`, `cp` of the method `monolayer_prof()`
The same can be done for the bilayer profile: change the arguments of the method `bilayer_prof()`.
For any types of other exotic profiles (3 layers, etc...), feel free to write you own method in `Profile` class.

### Changing the Surface Flux

The solar flux can either be imported from data that you own, or created artificially using a truncated cosinus function.

### Changing the Boundary Conditions

The top and bottom boundary conditions may be change in the _set_flux_BC()_ method of the `solvers.py` file (see bc_bottom var).

```python
    def set_flux_BC(self, rcoef, solar_flux):
        """
        Set boundary conditions for implicit Euler Scheme
        Imposed flux or imposed temperature possible.
        """

        self.bc_bottom = 0
    ...
```

For example to add a radioactive thermal flux coming from the planet interior change bc_bottom to the flux' value.

The solvers is supposed to work with flux or temperature boundary conditions. Although for the second case some additional modifications may be required to make the solver work.

### Changing the Plot

One can modify or write their own functions in the [_visualise.py_](src/multiheats/visualise.py) module. This module uses `matplotlib` for both the plotting and animations.

# Contributing

Contributions are welcome:

- Feel free to open an issue for feedback about usability.
- You may fork the project as you wish as long as you cite the original in your research.
- Pull request may be accepted if new features are in the scope of the MultIHeaTS core.

Please keep pull requests focused and don't change multiple things at the same
time.

To setup your dev environment, simply install the project with development dependencies:

```console
uv sync
```

Then, you'll need to install the git hooks before modifying the code, using `prek`.

```console
uv run prek install
```

Whenever you're about to make a commit, run the following command to make sure your code is compliant to the hooks. If you need to modify the hooks, justify your choice in the message related to the PR.

```console
uv run prek run --all-files
```

Make sure all tests are valid before submitting a PR:

```console
uv run pytest
```

# Citation

If you use this code or parts of this code in your work, please cite the following article:

C. Mergny and F. Schmidt, _MultIHeaTS: A Fast and Stable Thermal Solver for Multilayered Planetary Surfaces_, PSJ, DOI [10.3847/PSJ/ad6d6e](https://iopscience.iop.org/article/10.3847/PSJ/ad6d6e), 2024

# License

MultIHeaTS is distributed under the terms of the GNU GPL License Version 3. A complete version of the license is available in the COPYING file in this repository. Any contribution made to this project will be licensed under the GNU GPL License Version 3.
