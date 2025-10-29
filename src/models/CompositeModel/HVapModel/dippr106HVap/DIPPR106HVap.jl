abstract type DIPPR106HVapModel <: HVapModel end

struct DIPPR106HVapParam <: EoSParam 
    Tc::SingleParam{Float64}
    A::SingleParam{Float64}
    B::SingleParam{Float64}
    C::SingleParam{Float64}
    D::SingleParam{Float64}
    E::SingleParam{Float64}
    T_min::SingleParam{Float64}
    T_max::SingleParam{Float64}
end

@newmodelsimple DIPPR106HVap DIPPR106HVapModel DIPPR106HVapParam

"""
    DIPPR106HVap <: HVapModel
    
    DIPPR106HVap(components;
    userlocations = String[],
    verbose::Bool=false)

## Input Parameters

- `Tc`: Single Parameter (`Float64`) - Critical Temperature `[K]`
- `A`: Single Parameter (`Float64`) - DIPPR 106 Parameter 1 `[J/kmol]`
- `B`: Single Parameter (`Float64`) - DIPPR 106 Parameter 2 (dimensionless)
- `C`: Single Parameter (`Float64`) - DIPPR 106 Parameter 3 (dimensionless)
- `D`: Single Parameter (`Float64`) - DIPPR 106 Parameter 4 (dimensionless)
- `E`: Single Parameter (`Float64`) - DIPPR 106 Parameter 5 (dimensionless)
- `T_min`: Single Parameter (`Float64`) - Minimum Temperature `[K]`
- `T_max`: Single Parameter (`Float64`) - Maximum Temperature `[K]`

## Description

DIPPR 106 Equation for enthalpy of vaporization:

```
ΔHvap(T) = A * (1 - Tr)^(B + C*Tr + D*Tr² + E*Tr³)
```

where `Tr = T/Tc` is the reduced temperature.

Valid in the temperature range T_min ≤ T ≤ T_max (or up to Tc).

## Usage in FluidCorrelation Models

When used in `FluidCorrelation` with formation reference states, this model is primarily used to:
1. **Correct liquid formation enthalpy**: Converts H_f°(gas) to H_f°(liquid) at 298.15 K by subtracting ΔH_vap(298.15 K)
2. **Provide ΔH_vap values**: Available via `enthalpy_vap()` for thermodynamic analysis

**Important**: For vapor enthalpy calculations, `FluidCorrelation` uses the gas model (e.g., ReidIdeal) directly
to ensure thermodynamic consistency with the gas Cp correlation. The relation H_vapor = H_liquid + ΔH_vap(T)
is NOT enforced during enthalpy calculations to maintain consistency with Helmholtz-based approaches.

For mixtures, the enthalpy of vaporization uses a mole-fraction weighted average (empirical approximation):

```
ΔHvap_mix = Σ zᵢ * ΔHvap,ᵢ(T)
```

This is a simplified mixing rule suitable for near-ideal mixtures.

## References

1. Design Institute for Physical Properties, 1996. DIPPR Project 801 DIPPR/AIChE
"""
DIPPR106HVap

default_locations(::Type{DIPPR106HVap}) = ["properties/critical.csv","Correlations/enthalpy_vaporization/dippr106_like.csv"]

"""
    enthalpy_vap(model::DIPPR106HVapModel, T, z=SA[1.0])

Calculate the enthalpy of vaporization using the DIPPR 106 equation.

For pure components:
```
ΔHvap(T) = A * (1 - Tr)^(B + C*Tr + D*Tr² + E*Tr³)
```

For mixtures (empirical approximation):
```
ΔHvap_mix = Σ zᵢ * ΔHvap,ᵢ(T)
```

Returns enthalpy of vaporization in J/mol.

## Note on Usage

This function provides ΔH_vap values directly from the DIPPR correlation. When used within
`FluidCorrelation` models:
- For **liquid phase**: Used to correct formation reference at 298.15 K (H_f° gas → liquid)
- For **vapor phase**: The gas model's enthalpy is used directly for consistency

This design ensures thermodynamic consistency with the gas model's Cp correlation while
properly handling formation reference states for liquids.
"""
function enthalpy_vap(model::DIPPR106HVapModel, T, z=SA[1.0])
    Tc = model.params.Tc.values
    A = model.params.A.values
    B = model.params.B.values
    C = model.params.C.values
    D = model.params.D.values
    E = model.params.E.values
    T_min = model.params.T_min.values
    T_max = model.params.T_max.values
    
    # Calculate total moles
    n_total = sum(z)
    
    # Result accumulator
    ΔHvap_mix = zero(T + first(z))
    
    # Sum over components
    for i in 1:length(z)
        # Check temperature bounds
        if T < T_min[i] || T > min(T_max[i], Tc[i])
            # Outside valid range - contribution is zero or use endpoint
            if T >= Tc[i]
                # Above critical temperature, no phase change
                continue
            end
        end
        
        # Calculate reduced temperature
        Tr = T / Tc[i]
        
        # Calculate DIPPR 106 equation
        # ΔHvap = A * (1 - Tr)^(B + C*Tr + D*Tr² + E*Tr³)
        exponent = B[i] + C[i]*Tr + D[i]*Tr^2 + E[i]*Tr^3
        ΔHvap_i = A[i] * (1 - Tr)^exponent
        
        # Add weighted contribution
        ΔHvap_mix += (z[i] / n_total) * ΔHvap_i
    end
    
    return ΔHvap_mix
end

export DIPPR106HVap
