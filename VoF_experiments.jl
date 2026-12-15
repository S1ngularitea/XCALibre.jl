using XCALibre

grids_dir = pkgdir(XCALibre, "examples/0_GRIDS")
grid = "quad100.unv"
mesh_file = joinpath(grids_dir, grid)

mesh = UNV2D_mesh(mesh_file, scale=0.001)

backend = CPU(); workgroup = 1024; activate_multithread(backend)

hardware = Hardware(backend=backend, workgroup=workgroup)
mesh_dev = adapt(backend, mesh)


### Assembling Phases
mu_water  = 1.0035e-6 # m^2/s
rho_water = 998.21    # kg/m^3
water = Phase(; rho=rho_water, mu=mu_water)

mu_air = 12.71e-6 # m^2/s
rho_air = 1.2041  # kg/m^3
air = Phase(; rho=rho_air, mu=mu_air)

### Gravity
g = 9.81
gravity_vec = 9.81 * [0, -1, 0]
gravity = Gravity(gravity_vec)
gravity_model = build_gravityModel(gravity, mesh_dev)

### Setup
model = Physics(
    time        = Transient(),
    fluid       = Fluid{Multiphase}(; phases=(water, air), model=VOF(), gravity=gravity_model),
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
            Wall(:inlet, zerovec),
            Wall(:outlet, zerovec),
            Wall(:bottom, zerovec),
            Wall(:top, zerovec)
            #Zerogradient(:top)
        ],
        p_rgh = [
            Wall(:inlet),
            Wall(:outlet),
            Wall(:bottom),
            Dirichlet(:top, 0.0)
        ],
        alpha = [
            Wall(:inlet),
            Wall(:outlet),
            Wall(:bottom),
            Dirichlet(:top, 0.0)
        ]#=,
        k = [
            Wall(:inlet),
            Wall(:outlet),
            Wall(:bottom),
            Dirichlet(:top, 0.0)
        ],
        omega = [
            Wall(:inlet),
            Wall(:outlet),
            Wall(:bottom),
            Dirichlet(:top, 0.0)
        ],
        nut = [
            Wall(:inlet),
            Wall(:outlet),
            Wall(:bottom),
            Dirichlet(:top, 0.0)
        ]=#
    )
)

schemes = (
    U = Schemes(time=Euler, divergence=LUST, gradient=Gauss),
    p = Schemes(laplacian=Linear),
    p_rgh = Schemes(gradient=Gauss),
    alpha = Schemes(gradient=Gauss),
    #k = Schemes(gradient=Midpoint),
    #omega = Schemes(gradient=Midpoint)
)

solvers = (
    U = SolverSetup(
        solver = Bicgstab(),
        preconditioner = Jacobi(),
        convergence = 1e-7,
        relax = 0.7,
        rtol = 1e-2,
        atol = 1e-10
    ),
    p_rgh = SolverSetup(
        solver = Bicgstab(),
        preconditioner = Jacobi(),
        convergence = 1e-7,
        relax = 0.3,
        rtol = 1e-2,
        atol = 1e-10
    ),
    #=k = SolverSetup(
        solver      = Bicgstab(), # Bicgstab(), Gmres()
        preconditioner = Jacobi(),
        convergence = 1e-7,
        relax       = 0.3,
        rtol = 1e-2,
        atol = 1e-10
    ),
    omega = SolverSetup(
        solver      = Bicgstab(), # Bicgstab(), Gmres()
        preconditioner = Jacobi(),
        convergence = 1e-7,
        relax       = 0.3,
        rtol = 1e-2,
        atol = 1e-10
    )=#
)

adaptive_time_stepping = AdaptiveTimeStepping(;
    maxCo       = 0.1,
    maxAlphaCo  = 0.1,
    minShrink   = 0.1,
    maxGrow     = 1.2
)

#runtime = Runtime(iterations=80000, write_interval=500, time_step=0.0001)
runtime = Runtime(iterations=80000, write_interval=500, time_step=0.0001, adaptive=adaptive_time_stepping)

config = Configuration(
    solvers=solvers, schemes=schemes, runtime=runtime, hardware=hardware, boundaries=BCs
)

GC.gc()


initialise!(model.momentum.U, zerovec)
initialise!(model.momentum.p, 0.0)
initialise!(model.fluid.p_rgh, 0.0)

#initialise!(model.turbulence.k, 0.0)
#initialise!(model.turbulence.omega, 0.0)
#initialise!(model.turbulence.nut, 0.0)

for i = 1:length(mesh_dev.cells)
    if (mesh_dev.cells[i].centre.x <= 0.5)
        model.fluid.alpha[i] = 1
    else
        model.fluid.alpha[i] = 0
    end
end

residuals = run!(model, config)