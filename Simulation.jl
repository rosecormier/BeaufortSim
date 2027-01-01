include("Parameters.jl")
include("LibraryDynamics.jl")
include("LibraryCoordinates.jl")
include("LibraryVisualization.jl")
include("LibraryStability.jl")
include("SimulationSetup.jl")
include("ReadSimulationOutputs.jl")
include("WriteLogFile.jl")
include("Visualization.jl")

using CUDA
using Dates: canonicalize, format, now
using Oceananigans.Coriolis, Oceananigans.Fields, Oceananigans.OutputWriters
using Oceananigans.Solvers, Oceananigans.Units, Oceananigans.Utils 
using Printf, SearchSortedNearest

######################
# SPECIFY PARAMETERS #
######################

gridParams            = GridParams()
modelParams           = ModelParams()
gyreParams            = cudaconvert(GyreParams())
doubleTanhStratParams = cudaconvert(DoubleTanhStratParams())
perturbParams         = cudaconvert(PerturbationParams())
simParams             = SimulationParams()
visParams             = VisParams()

const Δt = parse(Float64, ARGS[1]) #Simulation timestep (s)
const tf = parse(Float64, ARGS[2]) #Simulation stop time (s)

#Set save interval
if parse(Float64, ARGS[3]) < tf / 250
   print("Save interval too small for given duration. Using tf/250 instead. \n")
   const Δt_save = tf / 250
else
   const Δt_save = parse(Float64, ARGS[3])
end

#########################
# SET UP GRID AND MODEL #
#########################

grid, backgroundFieldInteriors, B_BCs, initialFields = GridAndDiscretelyBalancedBackgroundFields(
        gridParams, gyreParams, doubleTanhStratParams, perturbParams, visParams)

#Plot 2D slices at these indices
const xSliceIdx = searchsortednearest(xᶜInt(grid, gridParams), visParams.xSlice)
const ySliceIdx = searchsortednearest(yᶜInt(grid, gridParams), visParams.ySlice)
const zSliceIdx = searchsortednearest(zᶜInt(grid, gridParams), visParams.zSlice)

if modelParams.useNonhydrostaticModel
   model = NonhydrostaticModel(grid;
                        timestepper = modelParams.timestepper,
                        advection = WENO(),
                        coriolis = FPlane(latitude = gyreParams.lat),
                        pressure_solver = FourierTridiagonalPoissonSolver(grid),
                        hydrostatic_pressure_anomaly = CenterField(grid),
                        tracers = (:b),
                        buoyancy = BuoyancyTracer(),
                        boundary_conditions = (; b = B_BCs)
                              )
else
   model = HydrostaticFreeSurfaceModel(;
                                       grid = grid,
                                       momentum_advection = WENO(),
                                       tracer_advection = WENO(),
                                       coriolis = FPlane(latitude = gyreParams.lat),
                                       tracers = (:b),
                                       buoyancy = BuoyancyTracer(),
                                       boundary_conditions = (; b = B_BCs)
                                      )
end

BInterior, UxInterior, UyInterior, UzInterior = backgroundFieldInteriors

#Fill prognostic-variable Fields
set!(model, b = BInterior, u = UxInterior, v = UyInterior, w = UzInterior)

fill_halo_regions!(model.tracers.b)
fill_halo_regions!(model.velocities.u)
fill_halo_regions!(model.velocities.v)
fill_halo_regions!(model.velocities.w)

#Print warnings if the respective instabilities are present
CheckInertialStability(model, gridParams, gyreParams, visParams;
                       x_idx = xSliceIdx)
CheckGravitationalStability(model, gridParams, visParams; x_idx = xSliceIdx)

######################################################
# SAVE BACKGROUND STATE AND DEFINE DIAGNOSTIC FIELDS #
######################################################

datetimestart = now()
datetimenow   = format(datetimestart, "yymmdd-HHMMSS")

print("Date-time label: $(datetimenow)", "\n")

#Azimuthal coordinates of model.grid-points
φ = Field(KernelFunctionOperation{Center, Center, Center}(φ_cca, model.grid))

#Create fields to store background-state quantities
B  = CenterField(model.grid; boundary_conditions = model.tracers.b.boundary_conditions)
Ux = XFaceField(model.grid; boundary_conditions = model.velocities.u.boundary_conditions)
Uy = YFaceField(model.grid; boundary_conditions = model.velocities.v.boundary_conditions)
Uz = ZFaceField(model.grid; boundary_conditions = model.velocities.w.boundary_conditions)

#Note: these have technically incorrect halo values (0) but should be
# approximately accurate for a wide enough domain that accommodates the whole
# gyre.
Ur = Field(KernelFunctionOperation{Center, Center, Center}(vector_r_component_ccc, model.grid, UxInterior, UyInterior))
Uφ = Field(KernelFunctionOperation{Center, Center, Center}(vector_φ_component_ccc, model.grid, UxInterior, UyInterior))

#Prescribe background values to those fields
set!(B, BInterior)
set!(Ux, UxInterior)
set!(Uy, UyInterior)
set!(Uz, UzInterior)

fill_halo_regions!(B)
fill_halo_regions!(Ux)
fill_halo_regions!(Uy)
fill_halo_regions!(Uz)

if visParams.vis_B_and_Uφ
   visualize_B_and_Uφ_vs_r_and_z(datetimenow, model.grid, gridParams, B, Uφ)
end

#Set the background vorticity field values
ζ_bkgd = CenterField(model.grid)
set!(ζ_bkgd, ∂x(Uy) - ∂y(Ux))

#Create fields that are used in computing PKE budget terms
∂rUφ = CenterField(model.grid)
∂zUφ = CenterField(model.grid)

#Prescribe initial values to those fields
set!(∂rUφ, cos(φ) * ∂x(Uφ) + sin(φ) * ∂y(Uφ))
set!(∂zUφ, ∂z(Uφ))

#Store everything in one tuple to pass to diagnostic and visualization functions
backgroundFields = (Ux = Ux, Uy = Uy, Ur = Ur, Uφ = Uφ, Uz = Uz, B = B,
                    ζ_bkgd = ζ_bkgd, ∂rUφ = ∂rUφ, ∂zUφ = ∂zUφ)

#############################
# SET UP AND RUN SIMULATION #
#############################

b_initial, u_initial, v_initial, w_initial = initialFields

#Set perturbed ICs
set!(model, b = b_initial, u = u_initial, v = v_initial, w = w_initial)

fill_halo_regions!(model.tracers.b)
fill_halo_regions!(model.velocities.u)
fill_halo_regions!(model.velocities.v)
fill_halo_regions!(model.velocities.w)
fill_halo_regions!(model.pressures)

simulation = CreateSimulation(model, Δt, tf, Δt_save, simParams, modelParams,
                              gyreParams, backgroundFields, datetimenow)

#Make paths if nonexistent
mkpath(simParams.checkpoints_directory)
mkpath(simParams.logs_directory)
mkpath(simParams.output_directory)

simulation.output_writers[:checkpointer] = Checkpointer(model; 
                                                        schedule = TimeInterval(simParams.Δt_checkpt),
                                                        dir = simParams.checkpoints_directory, 
			    	                                            prefix = "checkpoint_$(datetimenow)"
                                                       )

run!(simulation; pickup = false)
#     pickup = joinpath("./Checkpoints", "checkpoint_261103-073112_iteration72000.jld2"))

duration = canonicalize(now() - datetimestart)

#Append zeros to filenames so they can be accessed in chronological order
PadFilenames(datetimenow, simParams)
PadFilenames(datetimenow, simParams; prefix = "energetics")
PadFilenames(datetimenow, simParams; prefix = "scalars")

WriteLogFile(simulation, Δt, Δt_save, tf, duration, datetimenow, gridParams,
             gyreParams, doubleTanhStratParams, perturbParams, simParams,
             visParams)

#####################
# RUN VISUALIZATION #
#####################

if visParams.do_Fourier_mode_decomp
   plot_rzMean_φDFT_perturbs_timeseries(datetimenow, model.grid, gridParams,
                                        simParams, visParams, backgroundFields)
end

if visParams.vis_const_x
   visualize_fields_2D_slice(datetimenow, "x", xSliceIdx, model.grid,
                             gridParams, simParams, visParams, backgroundFields)
   visualize_b_and_ζ(datetimenow, "x", xSliceIdx, model.grid, gridParams,
                     simParams, visParams, backgroundFields; 
                     colorbar_max_fraction = 0.75)
end

if visParams.vis_const_y
   visualize_fields_2D_slice(datetimenow, "y", ySliceIdx, model.grid,
                             gridParams, simParams, visParams, backgroundFields)
   visualize_b_and_ζ(datetimenow, "y", ySliceIdx, model.grid, gridParams,
                     simParams, visParams, backgroundFields; 
                     colorbar_max_fraction = 0.75)
end

if visParams.vis_const_z
   visualize_fields_2D_slice(datetimenow, "z", zSliceIdx, model.grid,
                             gridParams, simParams, visParams, backgroundFields)
   visualize_b_and_ζ(datetimenow, "z", zSliceIdx, model.grid, gridParams,
                     simParams, visParams, backgroundFields;
                     colorbar_max_fraction = 0.75)
end

if visParams.vis_norms
   visualize_norms(datetimenow, simParams, visParams;
                   idxStartLinGrowth_b = 2, idxEndLinGrowth_b = -1,
                   idxStartLinGrowth_ur = 2, idxEndLinGrowth_ur = 5,
                   idxStartLinGrowth_uφ = 2, idxEndLinGrowth_uφ = 5,
                   idxStartLinGrowth_ux = 2, idxEndLinGrowth_ux = 5,
                   idxStartLinGrowth_uy = 2, idxEndLinGrowth_uy = 5,
                   idxStartLinGrowth_uz = 2, idxEndLinGrowth_uz = 5,
                   idxStartPlot = 2, idxEndPlot = -1,
                   growth_rate = "timeseries")
end

if visParams.vis_energetics
   #visualize_ME(datetimenow, model.grid, simParams)
   visualize_PKE(datetimenow, model.grid, simParams)
end

if visParams.vis_z_grid
   visualize_z_grid(datetimenow, model.grid, -gridParams.Lz)
end