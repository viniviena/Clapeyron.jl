abstract type DIPPR100LiquidCpModel <: LiquidCpModel end

struct DIPPR100LiquidCpParam <: EoSParam 
    A::SingleParam{Float64}
    B::SingleParam{Float64}
    C::SingleParam{Float64}
    D::SingleParam{Float64}
    E::SingleParam{Float64}
    T_min::SingleParam{Float64}
    T_max::SingleParam{Float64}
end

@newmodelsimple DIPPR100LiquidCp DIPPR100LiquidCpModel DIPPR100LiquidCpParam

"""
    DIPPR100LiquidCp <: CorrelationModel
    
    DIPPR100LiquidCp(components;
    userlocations = String[],
    verbose::Bool=false)

## Input Parameters

- `A`: Single Parameter (`Float64`) - DIPPR 100 Parameter 1 `[J/kmol/K]`
- `B`: Single Parameter (`Float64`) - DIPPR 100 Parameter 2 `[J/kmol/K²]`
- `C`: Single Parameter (`Float64`) - DIPPR 100 Parameter 3 `[J/kmol/K³]`
- `D`: Single Parameter (`Float64`) - DIPPR 100 Parameter 4 `[J/kmol/K⁴]`
- `E`: Single Parameter (`Float64`) - DIPPR 100 Parameter 5 `[J/kmol/K⁵]`
- `T_min`: Single Parameter (`Float64`) - Minimum Temperature `[K]`
- `T_max`: Single Parameter (`Float64`) - Maximum Temperature `[K]`

## Description

DIPPR 100 Equation for liquid heat capacity:Valid in the temperature range C6 ≤ T ≤ C7 (stored as T_min and T_max).

## References

1. Design Institute for Physical Properties, 1996. DIPPR Project 801 DIPPR/AIChE
"""
DIPPR100LiquidCp

default_locations(::Type{DIPPR100LiquidCp}) = ["Correlations/liquid_heat_capacity/dippr100_like.csv"]

function isobaric_heat_capacity(model::DIPPR100LiquidCpModel, p, T, z=SA[1.0]; phase = :liquid, threaded = true, vol0 = nothing)
    A = model.params.A.values
    B = model.params.B.values
    C = model.params.C.values
    D = model.params.D.values
    E = model.params.E.values
    T_min = model.params.T_min.values
    T_max = model.params.T_max.values
    
    cp_total = zero(T + first(z))
    
    for i in eachindex(z)
        if z[i] > 0
            # Check temperature bounds
            if T < T_min[i] || T > T_max[i]
                @warn "Temperature $T K is outside valid range [$(T_min[i]), $(T_max[i])] K for component $(model.components[i])"
            end
            
            # DIPPR 100 equation
            T2 = T * T
            T3 = T2 * T  
            T4 = T3 * T
            
            cp_i = A[i] + B[i]*T + C[i]*T2 + D[i]*T3 + E[i]*T4
            cp_total += z[i] * cp_i
        end
    end
    
    return cp_total
end

# Core enthalpy calculation - integrates heat capacity from T_ref to T
# Returns ∫[T_ref→T] Cp dT for component i
function _dippr100_enthalpy_integral(model::DIPPR100LiquidCpModel, T_ref, T, i::Int)
    A = model.params.A.values[i]
    B = model.params.B.values[i]
    C = model.params.C.values[i]
    D = model.params.D.values[i]
    E = model.params.E.values[i]
    
    # Integrated DIPPR 100 equation from T_ref to T: ∫[T_ref→T] Cp dT
    # Integral of (A + B*T + C*T² + D*T³ + E*T⁴) dT
    H_T = A*T + B/2*T^2 + C/3*T^3 + D/4*T^4 + E/5*T^5
    H_Tref = A*T_ref + B/2*T_ref^2 + C/3*T_ref^3 + D/4*T_ref^4 + E/5*T_ref^5
    
    return H_T - H_Tref
end

# Direct enthalpy implementation - more efficient than going through Gibbs energy
# H(T,z) = ∫[T_ref→T] Cp dT (calculated analytically)
# Note: Reference state corrections are added at the FluidCorrelation level
function enthalpy(model::DIPPR100LiquidCpModel, p, T, z=SA[1.0]; phase=:liquid, threaded=true, vol0=nothing)
    T_ref = 298.15  # Reference temperature
    H_total = zero(T + first(z))
    
    for i in eachindex(z)
        if z[i] > 0
            # Calculate ∫[298.15→T] Cp dT analytically
            ΔH = _dippr100_enthalpy_integral(model, T_ref, T, i)
            H_total += z[i] * ΔH
        end
    end
    
    return H_total
end

# VT_enthalpy overload - doesn't depend on volume, only temperature
# This is called by PT_property chain
function VT_enthalpy(model::DIPPR100LiquidCpModel, V, T, z=SA[1.0])
    T_ref = 298.15  # Reference temperature
    H_total = zero(T + first(z))
    
    for i in eachindex(z)
        if z[i] > 0
            # Calculate ∫[298.15→T] Cp dT analytically
            ΔH = _dippr100_enthalpy_integral(model, T_ref, T, i)
            H_total += z[i] * ΔH
        end
    end
    
    return H_total
end

# Ideal model accessor - correlation models don't have ideal models
# Return nothing to indicate no ideal model component
idealmodel(model::DIPPR100LiquidCpModel) = nothing


export DIPPR100LiquidCp