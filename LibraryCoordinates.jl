using CSV, Oceananigans
using Oceananigans.AbstractOperations, Oceananigans.Fields
using OffsetArrays: no_offset_view
using Tables

##############################################################
# FUNCTIONS TO ACCESS INTERIOR OCEANANIGANS-GRID COORDINATES #
##############################################################

@inline xᶜInt(g, p::GridParams) = no_offset_view(adapt(Array, g.xᶜᵃᵃ))[(p.Hx + 1):(end - p.Hx)]
@inline xᶠInt(g, p::GridParams) = no_offset_view(adapt(Array, g.xᶠᵃᵃ))[(p.Hx + 1):(end - p.Hx)]
@inline yᶜInt(g, p::GridParams) = no_offset_view(adapt(Array, g.yᵃᶜᵃ))[(p.Hy + 1):(end - p.Hy)]
@inline yᶠInt(g, p::GridParams) = no_offset_view(adapt(Array, g.yᵃᶠᵃ))[(p.Hy + 1):(end - p.Hy)]
@inline zᶜInt(g, p::GridParams) = no_offset_view(adapt(Array, g.z.cᵃᵃᶜ))[(p.Hz + 1):(end - p.Hz)]
@inline zᶠInt(g, p::GridParams) = no_offset_view(adapt(Array, g.z.cᵃᵃᶠ))[(p.Hz + 1):(end - p.Hz)]

##############################################
# FUNCTIONS TO BUILD/SAVE OCEANANIGANS GRIDS #
##############################################

function ChebyshevSpacedFaces(i, ξ_min, Nξ; ξ_max = 0.0, ξ0 = 0.0)

   Lξ = ξ_max - ξ_min
   
   π_shift = asin(1 + (ξ0 / Lξ))

   N_below_ξ0 = ((Nξ + 1) * π) / (2 * (π - π_shift))

   if i == 1
      i_face = ξ_min
   elseif 1 < i <= N_below_ξ0
      i_face = ξ0 + Lξ * (sin((π - π_shift) * (i - 1) / Nξ) - 1)
   elseif i > N_below_ξ0
      i_face = ξ0 - Lξ * (sin((π - π_shift) * (i - 1) / Nξ) - 1)
   end

   return i_face
end

function BuildCustom_zGrid(p::GridParams) 

   custom_z_grids = Dict(:uniform => (-(p.Lz), 0),
                         :chebyshev => k -> ChebyshevSpacedFaces(k, -(p.Lz), p.Nz + 1)
                        )
   
   return custom_z_grids[p.z_grid_type]
end

function BuildOceananigansRectilinearGrid(p::GridParams)
   #=
   Instantiate an Oceananigans RectilinearGrid with specified GridParams.
   =#
   
   grid = RectilinearGrid(p.architecture,
                          topology = p.topology,
                          size = (p.Nx, p.Ny, p.Nz), 
                          x = (-p.Lr, p.Lr), 
                          y = (-p.Lr, p.Lr), 
                          z = BuildCustom_zGrid(p),
                          halo = (p.Hx, p.Hy, p.Hz)
                         )
end

function save_zC_values(p::GridParams, grid)
   #=
   Save zC values to a csv file, if non-existent for this grid (Chebyshev only).
   =#
   
   if p.z_grid_type == :chebyshev
   
      gridfilepath = joinpath("./Logs", "grid_Nz$(p.Nz).csv") 

      if !isfile(gridfilepath)
         mkpath(dirname(gridfilepath)) #Make required path
         @views CSV.write(gridfilepath, Tables.table(znodes(grid, Center())),
                          header = false)
      end
   end
end

######################################################################
# FUNCTIONS TO CONVERT BETWEEN CYLINDRICAL AND CARTESIAN COORDINATES #
######################################################################

@inline r_cc_2D(i, j, g) = @inbounds sqrt((g.xᶜᵃᵃ[i])^2 + (g.yᵃᶜᵃ[j])^2)

@inline r_cca(i, j, k, g) = @inbounds sqrt((g.xᶜᵃᵃ[i])^2 + (g.yᵃᶜᵃ[j])^2)
@inline r_cfa(i, j, k, g) = @inbounds sqrt((g.xᶜᵃᵃ[i])^2 + (g.yᵃᶠᵃ[j])^2)
@inline r_fca(i, j, k, g) = @inbounds sqrt((g.xᶠᵃᵃ[i])^2 + (g.yᵃᶜᵃ[j])^2)
@inline r_ffa(i, j, k, g) = @inbounds sqrt((g.xᶠᵃᵃ[i])^2 + (g.yᵃᶠᵃ[j])^2)

@inline φ_cca(i, j, k, g) = @inbounds atan(g.yᵃᶜᵃ[j], g.xᶜᵃᵃ[i])
@inline φ_cfa(i, j, k, g) = @inbounds atan(g.yᵃᶠᵃ[j], g.xᶜᵃᵃ[i])
@inline φ_fca(i, j, k, g) = @inbounds atan(g.yᵃᶜᵃ[j], g.xᶠᵃᵃ[i])
@inline φ_ffa(i, j, k, g) = @inbounds atan(g.yᵃᶠᵃ[j], g.xᶠᵃᵃ[i])

function ComputeCartesianCoords(r, φ, z)
   #=
   Given cylindrical (r, φ, z) coordinates of point(s), compute representation
   in Cartesian (x, y, z) coordinates.
   =#
   
   x = Array{Float64}(undef, length(r), length(φ))
   y = Array{Float64}(undef, length(r), length(φ))
   
   #If r and φ both 'StepRangeLen', must loop over one of them (can't broadcast)
   for r_idx in 1:length(r)
      x[r_idx, :] = r[r_idx] * cos.(φ)
      y[r_idx, :] = r[r_idx] * sin.(φ)
   end

   return x, y, z
end

#r- and φ-components of a vector given in (x, y)-coordinates
@inline vector_r_component_ccc(i, j, k, g, ux, uy) = @inbounds (
                               ℑxᶜᵃᵃ(i, j, k, g, ux) * cos(φ_cca(i, j, k, g)) 
                                + ℑyᵃᶜᵃ(i, j, k, g, uy) * sin(φ_cca(i, j, k, g))
                                                               )
@inline vector_φ_component_ccc(i, j, k, g, ux, uy) = @inbounds (
                               ℑyᵃᶜᵃ(i, j, k, g, uy) * cos(φ_cca(i, j, k, g)) 
                                - ℑxᶜᵃᵃ(i, j, k, g, ux) * sin(φ_cca(i, j, k, g))
                                                               )