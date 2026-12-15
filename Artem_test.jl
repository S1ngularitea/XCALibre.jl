using XCALibre

grids_dir = pkgdir(XCALibre, "Artem_Meshes")
grid = "dam_break_2.unv"
mesh_file = joinpath(grids_dir, grid)

mesh = UNV2D_mesh(mesh_file, scale=1)

backend = CPU(); workgroup = 1024; activate_multithread(backend)

hardware = Hardware(backend=backend, workgroup=workgroup)
mesh_dev = adapt(backend, mesh)


### Assembling Phases
mu_water  = 1e-6 # m^2/s
rho_water = 1000.0    # kg/m^3
water = Phase(; rho=rho_water, mu=mu_water)

mu_air = 14.694e-6 # m^2/s
rho_air = 1.225  # kg/m^3
air = Phase(; rho=rho_air, mu=mu_air)

σ  = 2.0
Cα = 1.0

### Gravity
g = 9.81
gravity_vec = 9.81 * [0, -1, 0]
gravity = Gravity(gravity_vec)
gravity_model = build_gravityModel(gravity, mesh_dev)

### Setup
model = Physics(
    time        = Transient(),
    fluid       = Fluid{Multiphase}(; phases=(water, air), model=VOF(σ, Cα), gravity=gravity_model),
    #turbulence  = RANS{KOmega}(),
    turbulence = RANS{Laminar}(),
    energy      = Energy{Isothermal}(),
    domain      = mesh_dev
)

zerovec = [0.0, 0.0, 0.0]
BCs = assign(
    region = mesh_dev,
    (
        U = [
            Wall(:left, zerovec),
            Wall(:right, zerovec),
            Wall(:bottom, zerovec),
            Zerogradient(:top)
            #Zerogradient(:top)
        ],
        p_rgh = [
            Wall(:left),
            Wall(:right),
            Wall(:bottom),
            Dirichlet(:top, 0.0)
        ],
        alpha = [
            Wall(:left),
            Wall(:right),
            Wall(:bottom),
            Zerogradient(:top)
        ]
    )
)

schemes = (
    U = Schemes(time=Euler, divergence=LUST, gradient=Gauss),
    p = Schemes(laplacian=Linear),
    p_rgh = Schemes(gradient=Gauss),
    alpha = Schemes(gradient=Gauss)
)

solvers = (
    U = SolverSetup(
        solver = Bicgstab(),
        preconditioner = Jacobi(),
        convergence = 1e-7,
        relax = 1,
        rtol = 1e-2,
        atol = 1e-10
    ),
    p_rgh = SolverSetup(
        solver = Bicgstab(),
        preconditioner = Jacobi(),
        convergence = 1e-7,
        relax = 1,
        rtol = 1e-2,
        atol = 1e-10
    )
)

adaptive_time_stepping = AdaptiveTimeStepping(;
    maxCo       = 0.1,
    maxAlphaCo  = 0.1,
    minShrink   = 0.1,
    maxGrow     = 1.2
)

#runtime = Runtime(iterations=80000, write_interval=500, time_step=0.0001)
runtime = Runtime(iterations=5000, write_interval=100, time_step=0.0001, adaptive=adaptive_time_stepping)

config = Configuration(
    solvers=solvers, schemes=schemes, runtime=runtime, hardware=hardware, boundaries=BCs
)

GC.gc()


initialise!(model.momentum.U, zerovec)
initialise!(model.momentum.p, 0.0)
initialise!(model.fluid.p_rgh, 0.0)

for i = 1:length(mesh_dev.cells)
    if (mesh_dev.cells[i].centre.x <= 0.6) && (mesh_dev.cells[i].centre.y <= 0.3)
        model.fluid.alpha[i] = 1
    else
        model.fluid.alpha[i] = 0
    end
end

residuals = run!(model, config; inner_loops=1)


### rising bubble

grid = "single_bub_2.unv"
mesh_file = joinpath(grids_dir, grid)

mesh = UNV2D_mesh(mesh_file, scale=1)

backend = CPU(); workgroup = 1024; activate_multithread(backend)

hardware = Hardware(backend=backend, workgroup=workgroup)
mesh_dev = adapt(backend, mesh)


### Assembling Phases
mu_water  = 7.071e-2 # m^2/s
rho_water = 100.0    # kg/m^3
water = Phase(; rho=rho_water, mu=mu_water)

mu_air = 7.071e-4 # m^2/s
rho_air = 1.0  # kg/m^3
air = Phase(; rho=rho_air, mu=mu_air)

σ  = 2.0
Cα = 1.0

### Gravity
g = 4.0
gravity_vec = g * [0.0, -1.0, 0.0]
gravity = Gravity(gravity_vec)
gravity_model = build_gravityModel(gravity, mesh_dev)

### Setup
model = Physics(
    time        = Transient(),
    fluid       = Fluid{Multiphase}(; phases=(water, air), model=VOF(σ, Cα), gravity=gravity_model),
    #turbulence  = RANS{KOmega}(),
    turbulence = RANS{Laminar}(),
    energy      = Energy{Isothermal}(),
    domain      = mesh_dev
)

zerovec = [0.0, 0.0, 0.0]
BCs = assign(
    region = mesh_dev,
    (
        U = [
            Wall(:left, zerovec),
            Wall(:right, zerovec),
            Wall(:bottom, zerovec),
            Wall(:top, zerovec)
            #Zerogradient(:top)
        ],
        p_rgh = [
            Wall(:left),
            Wall(:right),
            Wall(:bottom),
            Wall(:top)
        ],
        alpha = [
            Wall(:left),
            Wall(:right),
            Wall(:bottom),
            Wall(:top)
        ]
    )
)

schemes = (
    U = Schemes(time=Euler, divergence=LUST, gradient=Gauss),
    p = Schemes(laplacian=Linear),
    p_rgh = Schemes(gradient=Gauss),
    alpha = Schemes(gradient=Gauss)
)

solvers = (
    U = SolverSetup(
        solver = Bicgstab(),
        preconditioner = Jacobi(),
        convergence = 1e-7,
        relax = 1,
        rtol = 1e-2,
        atol = 1e-10
    ),
    p_rgh = SolverSetup(
        solver = Bicgstab(),
        preconditioner = Jacobi(),
        convergence = 1e-7,
        relax = 1,
        rtol = 1e-2,
        atol = 1e-10
    )
)

adaptive_time_stepping = AdaptiveTimeStepping(;
    maxCo       = 0.1,
    maxAlphaCo  = 0.1,
    minShrink   = 0.1,
    maxGrow     = 1.2
)

#runtime = Runtime(iterations=80000, write_interval=500, time_step=0.0001)
runtime = Runtime(iterations=5000, write_interval=100, time_step=0.0001, adaptive=adaptive_time_stepping)

config = Configuration(
    solvers=solvers, schemes=schemes, runtime=runtime, hardware=hardware, boundaries=BCs
)

GC.gc()


initialise!(model.momentum.U, zerovec)
initialise!(model.momentum.p, 0.0)
initialise!(model.fluid.p_rgh, 0.0)

R=0.25
for i = 1:length(mesh_dev.cells)
    if ((mesh_dev.cells[i].centre.x-0.5)^2 +(mesh_dev.cells[i].centre.y-0.37)^2 <= R^2)
        model.fluid.alpha[i] = 0
    else
        model.fluid.alpha[i] = 1
    end
end

residuals = run!(model, config; inner_loops=3)