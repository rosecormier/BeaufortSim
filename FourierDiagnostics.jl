include("LibraryCoordinates.jl")

using AbstractFFTs, Interpolations, NCDatasets
using Oceananigans.BoundaryConditions, Oceananigans.Grids
using Oceananigans
using OffsetArrays: no_offset_view
using Statistics

function ConstructUniformPolarGrid(Lr::Float64, Nr::Int64, Nφ::Int64)
   #=
   Return Nr evenly spaced gridpoints between 'dr' and 'Lr', and Nφ evenly
    spaced gridpoints between 0 and 2π (without double-counting φ % 2π = 0).
   =#

   dr, dφ = Lr / Nr, 2π / (Nφ + 1)

   r_gridpoints = (dr / 2):dr:(Lr - dr / 2)
   φ_gridpoints = 0:dφ:(2π - dφ)

   return r_gridpoints, φ_gridpoints
end

function InterpolateToUniformPolarGrid(simField::AbstractField,
                                       grid::AbstractGrid, p::GridParams,
                                       Nr::Int64, Nφ::Int64;
                                       rCylGrid = nothing, φCylGrid = nothing)
   #=
   Interpolate 'simField' (which need  not actually be a prognostic field of a
    simulation, but does need to be an Oceananigans Field defined on an
    Oceananigans Grid) to a uniformly cylindrically spaced grid.
   Returns a 3D Nr x Nφ x Nz Array.
   =#
   
   ####################################################
   # Construct a uniformly spaced (Nr x Nφ x Nz) grid #
   ####################################################
   
   #Get the r- and φ-gridpoints, in polar coordinates, of a uniform polar grid
   if (isnothing(rCylGrid) || isnothing(φCylGrid))
      rCylGrid, φCylGrid = ConstructUniformPolarGrid(p.Lr, Nr, Nφ)
   end
 
   #Read in the coordinates of Oceananigans (Cartesian) gridpoints
   xCartGrid = (location(simField)[1] == Face) ? xᶠInt(grid, p) : xᶜInt(grid, p)
   yCartGrid = (location(simField)[2] == Face) ? yᶠInt(grid, p) : yᶜInt(grid, p)
   zCartGrid = (location(simField)[3] == Face) ? zᶠInt(grid, p) : zᶜInt(grid, p)

   #Cartesian coordinates of the points on the cylindrically uniform grid
   xCylGrid, yCylGrid, zCylGrid = ComputeCartesianCoords(rCylGrid, φCylGrid,
                                                         zCartGrid)

   #######################################################################
   # Perform the interpolation of data to the cylindrically uniform grid #
   #######################################################################

   #Construct an uninitialized Array to store interpolated data
   interpolated_data = Array{Float64}(undef, size(xCylGrid)[1],
                                      size(xCylGrid)[2], length(zCylGrid))
   
   #Interpolate data at each z-level. Interpolation only needs to be done in 2D
   # (since zCylGrid == zCartGrid).
   
   for k in 1:length(zCylGrid)

      #Create a linear interpolation object without extrapolation
      interp = Interpolations.scale(Interpolations.interpolate(
                              interior(simField)[:, :, k],
                              BSpline(Interpolations.Linear())), 
                                    (xCartGrid, yCartGrid)
                                   )

      interpolated_k = interp.(xCylGrid, yCylGrid)
      
      interpolated_data[:, :, k] = interpolated_k
   end
   
   return interpolated_data, rCylGrid, φCylGrid, zCylGrid
end

function φAverage(simField::AbstractField, grid::AbstractGrid, p::GridParams,
                  Nr::Int64, Nφ::Int64;
                  rCylGrid = nothing, φCylGrid = nothing)
   #=
   Compute azimuthal average of 'simField' (which need  not actually be a
    prognostic field of a simulation, but does need to be an Oceananigans Field
    defined on an Oceananigans Grid) by first interpolating it to a uniformly
    cylindrically spaced grid.
   Returns a 2D Nr x Nz Array.
   =#
   
   interpolated_field = InterpolateToUniformPolarGrid(simField, grid, p, Nr, Nφ;
                                                      rCylGrid = rCylGrid,
                                                      φCylGrid = φCylGrid)
   φ_averaged_field   = mean(interpolated_field, dims = 2)
end

@inline φWavenumbers(Nφ::Int64) = (rfftfreq(Nφ, 2π * Nφ)) ./ 2π

function compute_φFFT_of_sim_Field(simField::AbstractField, grid::AbstractGrid,
                                   p::GridParams, Nr::Int64, Nφ::Int64;
                                   rCylGrid = nothing, φCylGrid = nothing,
                                   kφs = nothing, rAvg = false, zAvg = false,
                                   returnModulusSquared = true)
   #=
   Compute the Nφ-point azimuthal Fourier transform of 'simField' (which need
    not actually be a prognostic field of a simulation, but does need to be an
    Oceananigans Field defined on an Oceananigans Grid) by first interpolating
    to a uniformly-spaced grid in cylindrical coordinates.
   Default returns a 3D Nr x Nkφ x Nz field, but options 'rAvg' and 'zAvg'
    perform r- and z-averaging, respectively, before returning.
   Default also returns squared modulus of each mode; turning off
    'returnModulusSquared' returns the complex-valued modes themselves.
   =#
   
   ###############
   # Interpolate #
   ###############
   
   interpolated_data, rCylGrid, φCylGrid, zCylGrid = InterpolateToUniformPolarGrid(simField,
                                       grid, p, Nr, Nφ;
                                       rCylGrid = rCylGrid, φCylGrid = φCylGrid)
   
   ##########################
   # Take the azimuthal FFT #
   ##########################

   if isnothing(kφs) #Get the azimuthal wavenumbers
      kφs = φWavenumbers(Nφ)
   end
   
   #Construct an uninitialized Array to store Fourier-transformed data
   simFieldφFFT = Array{ComplexF64}(undef, Nr, length(kφs), length(zCylGrid))
   
   for k in 1:length(zCylGrid)
      for i in 1:length(rCylGrid)
         simFieldφFFT[i, :, k] = rfft(interpolated_data[i, :, k])
      end
   end

   ##########################################################################
   # Average, if specified; return result with singleton dimensions removed #
   ##########################################################################
   
   if returnModulusSquared
   
      if rAvg
      
         if zAvg
            return abs2.(mean(simFieldφFFT, dims = (1, 3))[1, :, 1])
         elseif !zAvg
            return abs2.(mean(simFieldφFFT, dims = 1)[1, :, :])
         end
      
      elseif (!rAvg && zAvg)
         return abs2.(mean(simFieldφFFT, dims = 3)[:, :, 1])
         
      elseif (!rAvg && !zAvg)
         return abs2.(simFieldφFFT)
      end
   
   elseif !returnModulusSquared #Return the complex-valued modes themselves
   
      if rAvg
   
         if zAvg
            return mean(simFieldφFFT, dims = (1, 3))[1, :, 1]
         elseif !zAvg
            return mean(simFieldφFFT, dims = 1)[1, :, :]
         end
      
      elseif (!rAvg && zAvg)
         return mean(simFieldφFFT, dims = 3)[:, :, 1]
   
      elseif (!rAvg && !zAvg)
         return simFieldφFFT
      end
   end
end

function compute_φFFT_of_sim_Field(simField::AbstractArray, 
                                   xCartGrid, yCartGrid, 
                                   zCartGrid, p::GridParams, 
                                   Nr::Int64, Nφ::Int64;
                                   rCylGrid = nothing, φCylGrid = nothing,
                                   kφs = nothing, rAvg = false, zAvg = false,
                                   returnModulusSquared = true)
   #=
   Compute the Nφ-point azimuthal Fourier transform of 'simField' (which need
    not actually come from a prognostic field of a simulation, but does need to
    be an Array of data from an Oceananigans Field defined on an Oceananigans 
    Grid) by first interpolating to a uniformly-spaced grid in cylindrical 
    coordinates.
   Default returns a 3D Nr x Nkφ x Nz field, but options 'rAvg' and 'zAvg'
    perform r- and z-averaging, respectively, before returning.
   Default also returns squared modulus of each mode; turning off
    'returnModulusSquared' returns the complex-valued modes themselves.
   =#

   ####################################################
   # Construct a uniformly spaced (Nr x Nφ x Nz) grid #
   ####################################################
   
   #Get the r- and φ-gridpoints, in polar coordinates, of a uniform polar grid
   if (isnothing(rCylGrid) || isnothing(φCylGrid))
      rCylGrid, φCylGrid = ConstructUniformPolarGrid(p.Lr, Nr, Nφ)
   end

   #Cartesian coordinates of the points on the cylindrically uniform grid
   xCylGrid, yCylGrid, zCylGrid = ComputeCartesianCoords(rCylGrid, φCylGrid,
                                                         zCartGrid)

   ##############################################
   # Interpolate data to the uniform-polar grid #
   ##############################################

   #Construct an uninitialized Array to store interpolated data
   interpolated_data = Array{Float64}(undef, size(xCylGrid)[1], 
                                      size(xCylGrid)[2], length(zCylGrid))
   
   #Interpolate data at each z-level. Interpolation only needs to be done in 2D
   # (since zCylGrid == zCartGrid).
   
   for k in 1:length(zCylGrid)

      #Create a linear interpolation object without extrapolation
      interp = Interpolations.scale(Interpolations.interpolate(
                              simField[:, :, k],
                              BSpline(Interpolations.Linear())), 
                                    (xCartGrid, yCartGrid)
                                   )

      #Interpolate 'simField' to CylGrid points
      interpolated_k = interp.(xCylGrid, yCylGrid)
      
      interpolated_data[:, :, k] = interpolated_k
   end
   
   ##########################
   # Take the azimuthal FFT #
   ##########################

   if isnothing(kφs) #Get the azimuthal wavenumbers
      kφs = φWavenumbers(Nφ)
   end
   
   #Construct an uninitialized Array to store Fourier-transformed data
   simFieldφFFT = Array{ComplexF64}(undef, Nr, length(kφs), length(zCylGrid))
   
   for k in 1:length(zCylGrid)
      for i in 1:length(rCylGrid)
         simFieldφFFT[i, :, k] = rfft(interpolated_data[i, :, k])
      end
   end

   ############################################################################
   # Average if specified and return result with singleton dimensions removed #
   ############################################################################

   if returnModulusSquared
   
      if rAvg
         if zAvg
            return abs2.(mean(simFieldφFFT, dims = (1, 3))[1, :, 1])
         end
      end
   
   elseif !returnModulusSquared #Return the complex-valued modes themselves
   
      if rAvg
   
         if zAvg
            return mean(simFieldφFFT, dims = (1, 3))[1, :, 1]
         elseif !zAvg
            return mean(simFieldφFFT, dims = 1)[1, :, :]
         end
      
      elseif (!rAvg && zAvg)
         return mean(simFieldφFFT, dims = 3)[:, :, 1]
   
      else
         return simFieldφFFT
      end
   end
end

function SetUpFourierTransformedDataFile(fileLabel::String, Nr::Int64,
                                         Nφ::Int64, gridParams::GridParams,
                                         simParams::SimulationParams, grid;
                                         rCoords = nothing, φCoords = nothing)

   ncFilePath = joinpath(simParams.output_directory,
                         "Fourier_transformed_data_Nr$(Nr)_Np$(Nφ)_$(fileLabel).nc")
   
   kφs = φWavenumbers(Nφ)
   
   if !isfile(ncFilePath)

      rCoords, φCoords = ConstructUniformPolarGrid(gridParams.Lr, Nr, Nφ)

      NCDataset(ncFilePath, "c") do ds
   
         defDim(ds, "r", Nr)
         defDim(ds, "kφ", length(kφs))
         defDim(ds, "zC", gridParams.Nz)
         defDim(ds, "zF", gridParams.Nz + 1)
         defDim(ds, "t", Inf)
      
         defVar(ds, "r", rCoords, ("r",),
                attrib = OrderedDict("units" => "metres", 
                                     "long_name" => "Radial position"))
         defVar(ds, "kφ", kφs, ("kφ",),
                attrib = OrderedDict("units" => "cycles per 2π radians",
                                     "long_name" => "Azimuthal wavenumber"))
         defVar(ds, "zC", zᶜInt(grid, gridParams), ("zC",),
                attrib = OrderedDict("units" => "metres",
                                     "long_name" => "Height of cell centre"))
         defVar(ds, "zF", zᶠInt(grid, gridParams), ("zF",),
                attrib = OrderedDict("units" => "metres",
                                     "long_name" => "Height of cell face"))
         defVar(ds, "t", Float64, ("t",),
                attrib = OrderedDict("units" => "seconds",
                                     "long_name" => "Time"))
      end
   end
   
   return rCoords, φCoords, kφs
end