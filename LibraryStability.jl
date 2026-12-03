using CairoMakie
using Oceananigans.AbstractOperations, Oceananigans.Operators 
using OffsetArrays

@inline ζa_ffc(i, j, k, g, f, u, v) = @inbounds f + ζ₃ᶠᶠᶜ(i, j, k, g, u, v)

function CheckInertialStability(model, gridParams::GridParams,
                                gyreParams::GyreParams, visParams::VisParams;
                                x_idx = nothing, 
			                          y_idx = nothing, 
                                z_idx = nothing)
  
   grid    = model.grid
   u, v, w = model.velocities
   
   @compute ζa = Field(KernelFunctionOperation{Face, Face, Center}(ζa_ffc, grid, gyreParams.f, u, v))

   if any(z -> z < 0, ζa)
      print("Warning: system is inertially unstable.\n")
   end

   if visParams.vis_initial_ζ_2D
   
      mkpath("./Plots") #Make visualization directory if nonexistent
      
      #Convert spatial coords to km for readability
      x = xᶜInt(model.grid, gridParams) ./ 1000
      y = yᶜInt(model.grid, gridParams) ./ 1000
      z = zᶠInt(model.grid, gridParams) ./ 1000

      if !isnothing(x_idx)

         ζa_slice = interior(ζa)[x_idx, :, :]

         nearest, axis_kwargs = Get2DSpatialAxisKwargs("x", x_idx, x)

         h_dim, v_dim, const_dim, units = y, z, "x", "km"

      elseif !isnothing(y_idx)

         ζa_slice = interior(ζa)[:, y_idx, :]

         nearest, axis_kwargs = Get2DSpatialAxisKwargs("y", y_idx, y)

         h_dim, v_dim, const_dim, units = x, z, "y", "km"

      elseif !isnothing(z_idx)

         ζa_slice = interior(ζa)[:, :, z_idx]

         nearest, axis_kwargs = Get2DSpatialAxisKwargs("z", z_idx, z)

         h_dim, v_dim, const_dim, units = x, y, "z", "m"
      end

      fig = Figure(size = (500, 400))
      ax  = Axis(fig[2, 1]; axis_kwargs...)
      hm  = heatmap!(ax, h_dim, v_dim, ζa_slice,
                     colormap = visParams.colormaps["ζa"])

      Colorbar(fig[2, 2], hm, tickformat = "{:.1e}", label = "1/s")
      
      fig[1, 1:2] = Label(fig, 
                          "Absolute vorticity at $(const_dim) = $(nearest) $(units); t = 0.0 days",
                          fontsize = 18, tellwidth = false)

      save(joinpath("./Plots", "zeta_abs_$(const_dim)$(nearest)_t0.png"), fig)
   end
end

function CheckGravitationalStability(model, gridParams::GridParams,
                                     visParams::VisParams;
		                                 x_idx = nothing,
                                     y_idx = nothing,
                                     z_idx = nothing)
   
   grid = model.grid
   b    = model.tracers.b
   
   @compute ∂b∂z = Field(∂z(b))
   
   if any(n -> n < 0, interior(∂b∂z))
      print("Warning: system is gravitationally unstable.\n")
   end
   
   if visParams.vis_initial_∂b∂z_2D #Currently can only be done on CPU

      mkpath("./Plots") #Make visualization directory if nonexistent

      #Load interior spatial coords; convert them to km for readability
      x = xᶜInt(model.grid, gridParams) ./ 1000
      y = yᶜInt(model.grid, gridParams) ./ 1000
      z = zᶠInt(model.grid, gridParams) ./ 1000
      
      if !isnothing(x_idx)

         ∂b∂z_slice = interior(∂b∂z)[x_idx, :, :]
         
         nearest, axis_kwargs = Get2DSpatialAxisKwargs("x", x_idx, x)

         h_dim, v_dim, const_dim, units = y, z, "x", "km"

      elseif !isnothing(y_idx)

         ∂b∂z_slice = interior(∂b∂z)[:, y_idx, :]

         nearest, axis_kwargs = Get2DSpatialAxisKwargs("y", y_idx, y)

         h_dim, v_dim, const_dim, units = x, z, "y", "km"

      elseif !isnothing(z_idx)

         ∂b∂z_slice = interior(∂b∂z)[:, :, z_idx]

         nearest, axis_kwargs = Get2DSpatialAxisKwargs("z", z_idx, z)

         h_dim, v_dim, const_dim, units = x, y, "z", "m"
      end

      fig = Figure(size = (500, 400))
      ax  = Axis(fig[2, 1]; axis_kwargs...)
      hm  = heatmap!(ax, h_dim, v_dim, ∂b∂z_slice,
                     colormap = visParams.colormaps["b"])

      Colorbar(fig[2, 2], hm, tickformat = "{:.1e}", label = "1/s²")

      fig[1, 1:2] = Label(fig, "∂b/∂z at $(const_dim) = $(nearest) $(units); t = 0.0 days", fontsize = 18, tellwidth = false)

      save(joinpath("./Plots", "dbdz_$(const_dim)$(nearest)_t0.png"), fig)
   end
end

@inline compute_Bu(σr, σz, f, N²) = N² * (σz / (f * σr))^2