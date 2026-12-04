"""Writes the inputs of the example annulus_mantle_convection: thermal convection in the whole mantle, in a full
ring (geometry = annulus: the 2D cylindrical annulus, in polar coordinates; StagYY also offers the spherical
annulus of Hernlund and Tackley, 2008, which is not implemented here).

Radii of 3481 km (core-mantle boundary) and 6371 km, basal heating, constant viscosity, free slip at both boundaries
(the net rotation is removed at each solve). Rayleigh number Ra = rho g alpha dT D^3 / (kappa eta) = 1e5 by default.
python make_inputs.py [Ra]
"""
import sys

import numpy as np

Ra = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0e5
R_out, depth = 6371.0e3, 2890.0e3
R_in = R_out - depth
Nx, Nz = 385, 65                       # Nx - 1 = 384 elements around the ring (the last column is the first one)
rho, g, alpha, kappa, dT = 3300.0, 10.0, 3.0e-5, 1.0e-6, 2500.0
eta = rho * g * alpha * dT * depth**3 / (kappa * Ra)

# nodes: theta = (x - lx/2)/R_out, r = R_out + z
x = np.linspace(0, 2 * np.pi * R_out, Nx)
z = np.linspace(-depth, 0, Nz)
theta = x / R_out - np.pi
r = R_out + z

# interfaces: a single layer (the interface is below the domain)
with open("interfaces.txt", "w") as f:
    f.write("C 1.0 1.0\nrho %g %g\nH 0.0 0.0\nA 0.0 0.0\nn 0.0 0.0\nQ 0.0 0.0\nV 0.0 0.0\n" % (rho, rho))
    for _ in range(Nx):
        f.write("%f\n" % (-depth - 1.0e3))

# initial temperature: conduction between the boundaries plus a perturbation of mode 4 (and a weaker mode 7)
R, T = np.meshgrid(r, theta, indexing="ij")
temperature = dT * np.log(R_out / R) / np.log(R_out / R_in)
s = np.sin(np.pi * (R - R_in) / depth)
temperature += 0.05 * dT * s * (np.cos(4 * T) + 0.3 * np.sin(7 * T))
temperature[0, :], temperature[-1, :] = dT, 0.0
with open("input_temperature_0.txt", "w") as f:
    f.write("T1\nT2\nT3\nT4\n")
    np.savetxt(f, temperature.ravel(), fmt="%.6f")   # x first, then z

params = f"""
# Geometry: a full ring (angular_span = 360 degrees makes it periodic). lx is computed from angular_span
geometry                            = annulus
outer_radius                        = {R_out}
angular_span                        = 360.0
remove_net_rotation                 = True
nx                                  = {Nx}
nz                                  = {Nz}
lx                                  = {2 * np.pi * R_out}
lz                                  = {depth}

# Simulation options
solver                              = direct
denok                               = 1.0e-12
particles_per_element               = 30
particles_perturb_factor            = 0.7
rtol                                = 1.0e-7
RK4                                 = Runge-Kutta
initial_dynamic_range               = False
free_surface_stab                   = False
sp_surface_tracking                 = False
sp_surface_processes                = False
sp_mode                             = none

# Time
step_max                            = 600
time_max                            = 50.0e9
dt_max                              = 50.0e6
step_print                          = 20

# Viscosity: constant (rheology_model = 0, viscosity_reference x C)
viscosity_reference                 = {eta:.6e}
viscosity_max                       = 1.0e26
viscosity_min                       = 1.0e20
viscosity_per_element               = constant
viscosity_mean_method               = harmonic
viscosity_dependence                = pressure
rheology_model                      = 0
geoq                                = on
geoq_fac                            = 1.0

# Inputs and outputs
interfaces_from_ascii               = True
n_interfaces                        = 1
temperature_from_ascii              = True
velocity_from_ascii                 = False
print_step_files                    = False
export_lithology                    = False

# Physical parameters
temperature_difference              = {dT}
thermal_expansion_coefficient       = {alpha}
thermal_diffusivity_coefficient     = {kappa}
gravity_acceleration                = {g}
density_mantle                      = {rho}
heat_capacity                       = 1250.
non_linear_method                   = off
adiabatic_component                 = off
radiogenic_component                = off

# Velocity boundary conditions: free slip at the core-mantle boundary and at the surface
top_normal_velocity                 = fixed
top_tangential_velocity             = free
bot_normal_velocity                 = fixed
bot_tangential_velocity             = free

# Temperature boundary conditions
top_temperature                     = fixed
bot_temperature                     = fixed
"""
with open("param.txt", "w") as f:
    f.write(params)
print(f"Ra = {Ra:.3g}, eta = {eta:.3g} Pa s, mesh {Nx} x {Nz}")
