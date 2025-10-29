abstract type HVapModel <: GibbsBasedModel end

include("dippr106HVap/DIPPR106HVap.jl")

export HVapModel
