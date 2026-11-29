# Deep venous valve FSI simulation data

## 1. Simulation cases and timing

Ansys 2022 R2 (ANSYS Inc., Canonsburg, PA, USA) is used for the simulations.
The three cases use the same idealised, three-dimensional deep-vein geometry with an upstream compartment, a valve sinus containing one bicuspid valve, and a downstream segment. In the wall-driven cases, the proximal boundary represents the upstream valve by switching between closed and refill conditions.

| Setting | PI | RWA | SWA |
| --- | --- | --- | --- |
| Case | Prescribed inflow | Rapid wall-driven actuation | Slow wall-driven actuation |
| Flow generation | Spatially uniform, time-dependent inlet velocity | Prescribed inward radial wall displacement and subsequent relaxation | Same spatial wall-displacement law at a slower rate |
| Proximal boundary, first half of period | Prescribed velocity | Closed, impermeable wall | Closed, impermeable wall |
| Proximal boundary, second half | Prescribed velocity | Time-dependent pressure inlet for refill | Time-dependent pressure inlet for refill |
| Timing coefficient | `k_t = 10 s⁻¹` | `k_c = 10 s⁻¹` | `k_c = 5 s⁻¹` |
| Nominal actuation period `T` | 0.20 s | 0.20 s | 0.40 s |
| Nominal proximal switch from closed wall to pressure inlet, `T/2` | — | 0.10 s | 0.20 s |
| Nominal duration of two actuation periods | 0.40 s | 0.40 s | 0.80 s |
| Time increments per period at `Δt = 0.00025 s` | 800 | 800 | 1600 |
| Period used for quantitative and phase-resolved results | Second | Second | Second |

The switch and duration values follow the nominal periods in Table 2 and the half-period labels in Figure 2. The analysed period starts after initial pressurisation and the first actuation period. Figures 3 and 8–9 reset the time origin to the start of that period, using physical time in Figure 3 and phase `t/T` in Figures 8–9.

## 2. Geometry files and dimensions

Geometry adopted from Wang et al. (2025), reference 20 in the draft. Dimensions are from Table 1, p. 5. Figure 1 on p. 6 shows the geometry and the fluid and structural mesh configurations.

| Parameter | Symbol | Value (mm) |
| --- | --- | ---: |
| Vein length | `l` | 40.00 |
| Vein diameter | `d` | 6.91 |
| Sinus length | `l_s` | 9.55 |
| Dynamic-mesh region length as listed in Table 1 | `l_d` | 10.55 |
| Sinus diameter | `d_s` | 7.95 |
| Valve projected diameter | `d_v` | 7.73 |
| Valve height | `h_v` | 6.34 |
| Initial leaflet gap | `l_g` | 0.22 |
| Valve thickness | `t_v` | 0.30 |
| Upstream contraction length scale, Eq. (2.14) | `L_c` | 15.50 |

| Geometry item | Filename, units and identification |
| --- | --- |
| Fluid lumen | Fluid_domain.stl |
| Structural leaflet pair in the reference configuration | Venous_valve.stl |
| Moving upstream wall solid for RWA and SWA, including its thickness and axial extent | Contracting_wall.stl |

## 3. Governing model and material inputs

| Domain or interface | Reported model |
| --- | --- |
| Fluid | Transient, laminar, incompressible, single-phase blood flow. ALE continuity and momentum equations with convection by the fluid velocity relative to the mesh velocity |
| Blood rheology | Bird–Carreau shear-thinning viscosity. The strain-rate tensor is the symmetric part of the velocity gradient. The strain-rate magnitude is `γ̇ = sqrt(2 D:D)` |
| Leaflets | Nearly incompressible, isotropic neo-Hookean solid in the reference configuration. Leaflet attachment roots fixed |
| Wetted leaflet interface | Two-way coupling. The fluid mesh follows leaflet displacement, fluid velocity matches the leaflet velocity, and the fluid and solid tractions balance |
| Moving upstream wall, RWA and SWA | Outer wall receives prescribed radial displacement. The inner wall passes its displacement to the fluid mesh and its velocity to the fluid through no-slip. The wall receives no fluid-force feedback |
| Stationary vessel walls | No-slip |

| Material or load parameter | Symbol | Value |
| --- | --- | --- |
| Blood density | `ρ_f` | 1060 kg/m³ |
| Zero-shear dynamic viscosity | `μ_0` | 0.056 Pa·s |
| Infinite-shear dynamic viscosity | `μ_inf` | 0.0035 Pa·s |
| Bird–Carreau characteristic time | `λ` | 3.313 s |
| Flow-behaviour index | `n` | 0.3568 |
| Leaflet reference density | `ρ_s,0` | 1100 kg/m³ |
| Initial leaflet shear modulus | `G_s` | 50 kPa |
| Leaflet incompressibility parameter | `D_1` | 4 × 10⁻⁸ Pa⁻¹ |
| Corresponding initial Young’s modulus and Poisson ratio | `E`, `ν` | Approximately 150 kPa and close to 0.5 |
| Gravitational acceleration in the fluid | `g` | 9.81 m/s² in the global `−Y` direction |

```text
mu_eff = mu_inf + (mu_0 - mu_inf) * (1 + (lambda * gamma_dot)^2)^((n - 1)/2)
W      = (G_s/2) * (I1_bar - 3) + (J - 1)^2/D_1
I1_bar = J^(-2/3) * tr(C)
C      = F^T * F
J      = det(F)
K_s    = 2/D_1
```

`W` is the strain-energy density per unit reference volume, `F` is the deformation gradient, `C` is the right Cauchy–Green tensor, and `K_s` is the initial bulk modulus. The leaflet stiffness was selected with reference to the PEGDA 575 estimate from Schofield et al. (2020).

## 4. Boundary conditions and initialisation

### PI inlet velocity

```text
u(t) = (a/2) * (1 + sin(k_t*pi*t - pi/2))
a    = 0.061 m/s as reported
k_t  = 10 s^-1
```

### RWA and SWA wall motion

```text
d_w(y,t) = -Delta_R * ((L_c - y)/L_c)^m
                    * (0.5 + 0.5*sin(k_c*pi*t - pi/2))^(alpha*(T_d - t))

Delta_R = 0.001 m
L_c     = 0.0155 m
m       = 0.5
alpha   = 0.8 s^-1
T_d     = 2.0 s
k_c     = 10 s^-1 (RWA) or 5 s^-1 (SWA)
```

### RWA and SWA refill pressure

The proximal boundary is impermeable during contraction. During relaxation, the pressure inlet uses the resistance–inertance–loss relation. It is evaluated separately for RWA and SWA from their wall-motion histories.

```text
P_in(t)      = P_out + R*Q_r(t) + L_h*dQ_r/dt + DeltaP_minor(t)
Q_r(t)       = dV_r/dt
dQ_r/dt      = d²V_r/dt²
R            = 8*mu_r*L/(pi*r^4)
A            = pi*r^2
L_h          = rho_f*L/A
DeltaP_minor = K*(rho_f/2)*(Q_r/A)^2
```

| Refill input | Value |
| --- | --- |
| Constant viscosity in the refill pressure estimate, `μ_r` | 0.0035 Pa·s |
| Effective upstream length, `L` | 0.015 m |
| Minor-loss coefficient, `K` | 1 |
| Density, `ρ_f` | 1060 kg/m³ |
| Vein radius, `r` | Half of the nominal 6.91 mm diameter gives 3.455 mm.|
| Recovering volume, flow and inlet pressure histories | `V_r(t)` is the recovering compartment volume.|

### Common outlet and initialisation

| Setting | Reported value or detail to confirm |
| --- | --- |
| Distal outlet pressure | Gradually raised during initialisation to 2285 Pa (approximately 17.1 mmHg) and then held constant for all cases |
| Initialisation and ramp | Standard initialization. Initial fluid pressure and velocity are set as zero|

## 5. Mesh, solver and contact settings

| Mesh setting | PI | RWA and SWA |
| --- | --- | --- |
| Fluid mesh size | Approximately 2.2 million elements | Approximately 2.6 million elements |
| Structural mesh size | Approximately 18,000 leaflet elements | Approximately 26,000 elements including the moving compartment wall |
| Dynamic fluid region | Valve and sinus. Upstream and downstream fluid meshes static | Valve and sinus region extended into the upstream compartment |
| Valve-region refinement | Threefold local refinement | Threefold local refinement |
| Vessel-wall layers | Three prism layers outside the valve-adjacent remeshing zone. Locally refined unstructured elements around the leaflets and sinus | Same strategy |

| Solver setting | Reported value |
| --- | --- |
| Fluid solver | ANSYS Fluent |
| Solid solver | ANSYS Mechanical APDL |
| Coupling | ANSYS System Coupling, partitioned and iterative |
| Transfers at each coupling iteration | Fluid pressure and viscous traction to leaflets, leaflet displacement to fluid mesh. RWA/SWA also transfer inner-wall movement to the fluid mesh |
| Common physical time step | 0.00025 s in Fluent, Mechanical and System Coupling |
| Maximum coupling iterations per step | 15 |
| Coupling RMS convergence targets | 0.01 for displacement and 0.001 for force |
| Coupling stabilisation and ramping | Quasi-Newton stabilisation. Transfer quantities applied without ramping |
| Pressure–velocity coupling | PISO, 2 skewness corrections and 2 neighbour corrections, with skewness–neighbour coupling enabled |
| Gradient evaluation | Least-squares cell-based |
| Pressure interpolation and momentum discretisation | Second order |
| Fluent time integration | Second-order implicit |
| Fluent residual tolerances | 2.5 × 10⁻⁴ for continuity and 1 × 10⁻⁶ for each velocity component |
| Dynamic mesh smoothing | Diffusion-based |
| Local remeshing | Controlled by cell-size and skewness criteria. Size-based remeshing was checked each time step |
| Compute configuration | One Skylake node, 40 Intel Xeon Gold 6148 cores at 2.40 GHz, 192 GB RAM. Synchronized parallel coupling with shared-machine allocation for Fluent and Mechanical |

| Leaflet–leaflet contact setting | Reported value |
| --- | --- |
| Contact pair and friction | Symmetric, frictionless |
| Sliding and formulation | Finite sliding, augmented Lagrange |
| Normal stiffness factor | 0.1 |
| Penetration tolerance | 0.05 mm |
| Pinball radius | 0.25 mm |
| Initial contact offset | 0.10 mm, applied without ramping |
| Normal stiffness update | Every iteration |
