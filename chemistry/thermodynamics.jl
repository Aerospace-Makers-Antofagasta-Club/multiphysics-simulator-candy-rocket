module Thermodynamics

export sensible_heat, gibbs_energy, calcular_energia_especifica

# sensible heat calculation
function sensible_heat(mass, specific_heat, T_initial, T_final)
    return mass * specific_heat * (T_final - T_initial)

end

# Gibbs free energy calculation
function gibbs_energy(enthalpy, entopy, temperature)
    return enthalpy - temperature * entropy
end

# Función para calcular la energía específica Δh (J/kg) a partir de los gramos de cada reactivo
function calcular_energia_especifica(g_kno3, g_gluc, coefs)
    # Coeficientes estequiométricos de referencia: [KNO3, C6H12O6, K2CO3, N2, CO2, H2O(g)]
    c_kno3, c_gluc, c_k2co3, c_n2, c_co2, c_h2o = abs.(coefs)

    # 1. Masas molares en g/mol
    M_kno3 = 101.103
    M_gluc = 180.156

    # Moles disponibles de cada reactivo a partir de los gramos ingresados
    moles_disp_kno3 = g_kno3 / M_kno3
    moles_disp_gluc = g_gluc / M_gluc

    # 2. Determinar el avance de reacción ξ (mol) según el reactivo limitante
    ξ_kno3 = moles_disp_kno3 / c_kno3
    ξ_gluc = moles_disp_gluc / c_gluc
    ξ = min(ξ_kno3, ξ_gluc)   # El menor determina cuánto reacciona realmente

    # Moles reales que reaccionan y moles de productos formados
    n_kno3_rxn = ξ * c_kno3
    n_gluc_rxn = ξ * c_gluc
    n_k2co3    = ξ * c_k2co3
    n_n2       = ξ * c_n2
    n_co2      = ξ * c_co2
    n_h2o      = ξ * c_h2o

    # 3. Entalpías estándar de formación ΔHf° en J/mol (a 298.15 K)
    Hf_kno3  = -494.6e3   # KNO3 (s)
    Hf_gluc  = -1273.3e3  # C6H12O6 (s) - D-glucosa
    Hf_k2co3 = -1151.0e3  # K2CO3 (s)
    Hf_n2    = 0.0        # N2 (g)
    Hf_co2   = -393.5e3   # CO2 (g)
    Hf_h2o   = -241.8e3   # H2O (g)

    # Entalpía de productos formados y reactivos consumidos (en Joules)
    H_productos = (n_k2co3 * Hf_k2co3) + (n_n2 * Hf_n2) + (n_co2 * Hf_co2) + (n_h2o * Hf_h2o)
    H_reactivos = (n_kno3_rxn * Hf_kno3) + (n_gluc_rxn * Hf_gluc)

    # Calor total liberado por la muestra (J)
    Q_liberado = abs(H_productos - H_reactivos)

    # 4. Masa total de la mezcla en kg (reactivo que reacciona + exceso sin reaccionar)
    masa_total_kg = (g_kno3 + g_gluc) / 1000.0

    # 5. Energía específica Δh (J/kg)
    Δh = Q_liberado / masa_total_kg
    return Δh
end

end