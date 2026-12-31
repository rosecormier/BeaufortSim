using Oceananigans.Architectures, Oceananigans.Grids, Oceananigans.Units

#Geophysical constants
const GravitationalAcceleration = -9.80665 * meter * (second^2)
const EarthRotationRate         = 7.2921e-5 * (second^(-1))

@kwdef struct GridParams
   
   architecture::AbstractArchitecture = GPU()
   
   topology::Tuple = (Bounded, Bounded, Bounded)
   
   #Numbers of gridpoints
   Nx::Int64 = 512
   Ny::Int64 = 512
   Nz::Int64 = 100
   
   #Halo sizes
   Hx::Int64 = 3
   Hy::Int64 = 3
   Hz::Int64 = 3
   
   #Axis sizes
   Lr::Float64 = 1e3 * kilometer
   Lz::Float64 = 1 * kilometer
   
   z_grid_type::Symbol = :chebyshev
end

@kwdef struct ModelParams
   useNonhydrostaticModel::Bool = true
   timestepper::Symbol          = :RungeKutta3
end

@kwdef struct GyreParams

   lat::Float64 = 74.0                              #Latitude (deg. N)
   f::Float64   = 2 * EarthRotationRate * sind(lat) #Coriolis frequency (s^{-1})
   U::Float64   = 2e-2 * (meter/second^2)           #Maximum gyre speed (at surface)
   σr::Float64  = 250 * kilometer                   #Radial gyre length scale
   σz::Float64  = 300.0 * meter                     #Vertical gyre length scale
   
   #Ambient (i.e., excluding gyre's TWB contribution) N²-value at z -> -infty
   N²_far::Float64 = 1e-4 * second^(-2)
   
   doubleTanhAmbientStrat::Bool = false
   #If false, defaults to constant ambient stratification (note that a TWB
   # contribution will always be included).
end

@kwdef struct PerturbationParams

   #Maximum relative amplitude of initial streamfunction perturbation
   max_ψ′::Float64 = 1e-3
   
   seed::Int64 = 12345 #Random number seed for reproducibility
   
   sum_of_modes_perturbation::Bool = true
   
   number_of_initial_modes::Int64 = 1
end

@kwdef struct DoubleTanhStratParams
   #=
   Defined as in Kosty et al. (2026).
   =#
   
   gravity::Float64 = GravitationalAcceleration 
   ρ₀::Float64      = 1025.5 * meter^(-3)
   A_s::Float64     = 2.5 * meter^(-3)
   z_s::Float64     = -40 * meter
   C_s::Float64     = 15 * meter
   A_d::Float64     = 1.05 * meter^(-3)
   z_d::Float64     = -240 * meter
   C_d::Float64     = 60 * meter
end

@kwdef struct SimulationParams

   Δt_checkpt::Float64            = 250 * day #Checkpoint interval
   align_time_step::Bool          = false
   minimum_relative_step::Float64 = 1e-9
   
   checkpoints_directory::String = "./Checkpoints"
   logs_directory::String        = "./Logs"
   output_directory::String      = "./Output"
   
   output_Fields_file_extension::String = "jld2"
   
   save_PKE_full_domain_budget_terms::Bool            = true
   save_PKE_gyre_budget_terms::Bool                   = false
   save_individual_Cartesian_bkgd_energy_to_PKE_terms = false
   save_total_ME_budgets_terms::Bool                  = false
   save_TKE_full_domain_budget_terms::Bool            = false
end

@kwdef struct VisParams
   
   #Whether to run various visualization functions
   do_Fourier_mode_decomp::Bool = true
   vis_const_x::Bool            = false
   vis_const_y::Bool            = false
   vis_const_z::Bool            = false
   vis_norms::Bool              = false
   vis_energetics::Bool         = false
   vis_B_and_N²::Bool           = false
   vis_B_and_Uφ::Bool           = false
   
   #Note: these can currently only be done on CPU
   vis_z_grid::Bool          = false
   vis_initial_ζ_2D::Bool    = false
   vis_initial_∂b∂z_2D::Bool = false
   
   #Step size for animations and timeseries
   t_idx_skip = 1
   
   #Coordinates at which to plot 2D slices of fields
   xSlice::Float64 = 0 * kilometer
   ySlice::Float64 = 0 * kilometer
   zSlice::Float64 = -0 * meter
   
   #Size of uniformly polar grid for Fourier decompositions
   Nr::Int64 = 25
   Nφ::Int64 = 10
   
   #Colormaps for heatmaps
   colormaps = Dict("b" => :viridis,
                    "B" => :viridis,
                    "u" => Reverse(:RdBu_5),
                    "Uφ" => Reverse(:Blues),
                    "ζ" => Reverse(:RdBu_5),
                    "ζa" => :viridis,
                    "FourierModes" => :Reds)

   #Colorscheme (categorical) for line plots showing Fourier modes
   kφScheme = :turbo
end