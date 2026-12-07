include("chemistry/stoichiometry.jl")
include("chemistry/thermodynamics.jl")
include("chemistry/kinetics.jl")

include("physics/heat_transfer.jl")
include("physics/mechanics.jl")
include("physics/trajectory.jl")

using .HeatTransfer
using .Mechanics
using .Trajectory

# Rows: K, N, O, C, H
# Columns: KNO3, C6H12O6, K2CO3, N2, CO2, H2O
using .Stoichiometry
using .Thermodynamics
using .Kinetics

# STOICHIOMETRY

A = [
    1 0 2 0 0 0
    1 0 0 2 0 0
    3 6 3 0 2 1
    0 6 1 0 1 0
    0 12 0 0 0 2
]

coefficients = [-24, -5, 12, 12, 18, 30] # Reactants negative; products positive
balanced = check_balance(A, coefficients)

println("Balanced reaction: ", balanced)

# THERMODYNAMICS

# Heating 100gr of rocket candy from 20°C to 100°C

Q = sensible_heat(0.1, 1.67, 20, 100) # mass in kg, specific heat in kJ/kg°C, temperature in °C
println("Heat required: ", Q, " kJ")

# KINETICS

# Calculate the concentration of a reactant after a certain time
C0 = 0.8716 # Assuming we're making 100gr of rocket candy - Initial concentration in mol/L
k = 0.1 # Rate constant in L/mol/s
t = 5 # Time in seconds
C = concentration(C0, k, t)
println("Concentration after ", t, " seconds: ", C, " mol/L")

# Calculate the half-life of a first-order reaction
t_half = half_life(k)
println("Half-life: ", t_half, " seconds")

#--------------------------------

# Parámetros químicos (desde tu reacción balanceada)
gr_kno3 = 73.0   # gramos de KNO3
gr_gluc = 27.0    # gramos de C6H12O6

Δh = calcular_energia_especifica(gr_kno3, gr_gluc, coefficients)          # J/kg (energía específica de KNO3 + Glucosa) #2.98e6
println("Energía específica teórica: ", abs(Δh), " J/kg")
η_t = 0.15           # Eficiencia térmica de la tobera
v_e = sqrt(2 * η_t * Δh)  # Velocidad de escape (~1220 m/s)
println("Velocidad de escape teórica: ", round(v_e, digits=2), " m/s")

# Parámetros físicos del cohete
m_seca = 1.3       # kg (fuselaje + motor vacío)
m_prop0 = 0.100      # kg (100 g de propelente)
t_burn = 5        # s (tiempo de quemado)
m_dot = m_prop0 / t_burn  # kg/s (flujo másico constante)

Cd = 0.45            # Coeficiente de arrastre
A = π * (0.025)^2    # m^2 (área frontal, ej. radio 2.5 cm)
ρ_aire = 1.225       # kg/m^3
g = 9.81             # m/s^2


function simulate_flight(m_seca, m_prop0, t_burn, v_e, Cd, A, ρ_aire, g; dt=0.001)
    m_dot = m_prop0 / t_burn
    t = 0.0
    y, v, m_p = 0.0, 0.0, m_prop0
    step = 0
    despego = false

    # Guardamos el estado previo para interpolar el impacto exacto en y = 0
    t_prev, y_prev, v_prev = t, y, v

    while true
        # 1. Flujo másico y empuje
        if m_p > 0.0
            dm = min(m_dot * dt, m_p)
            F = (dm / dt) * v_e
            m_p -= dm
        else
            F = 0.0
        end

        # 2. Masa total y arrastre aerodinámico (siempre opuesto a v)
        m_total = m_seca + m_p
        D = 0.5 * ρ_aire * v * abs(v) * Cd * A

        # 3. Aceleración instantánea
        a = (F - D) / m_total - g

        # Condición de rampa/suelo: no atraviesa el suelo hacia abajo antes de despegar
        if !despego && y <= 0.0 && a <= 0.0
            a = 0.0
            v = 0.0
            y = 0.0
            # Si se acabó todo el propelente y nunca logró despegar, salimos
            if m_p <= 0.0
                println("El cohete no tuvo suficiente empuje (T/W < 1) para despegar.")
                return t, 0.0, 0.0
            end
        else
            despego = true
        end

        # Guardar estado anterior antes de avanzar
        t_prev, y_prev, v_prev = t, y, v

        # 4. Integración cinemática (Euler-Cromer: más estable en energía que Euler simple)
        v += a * dt
        y += v * dt
        t += dt
        step += 1

        # Imprimir cada 0.2 segundos (200 pasos si dt = 0.001)
        if step % round(Int, 0.2 / dt) == 0 && y >= 0.0
            println("t=$(round(t, digits=2))s | a=$(round(a, digits=2)) m/s² | v=$(round(v, digits=2)) m/s | y=$(round(y, digits=2)) m")
        end

        # 5. Condición de parada: cruzó y = 0 hacia abajo después de haber despegado
        if despego && y <= 0.0
            # Interpolación lineal para hallar t y v exactos en y = 0
            frac = y_prev / (y_prev - y)
            t_impacto = t_prev + frac * dt
            v_impacto = v_prev + frac * (v - v_prev)
            println("IMPACTO -> t=$(round(t_impacto, digits=3))s | v=$(round(v_impacto, digits=2)) m/s | y=0.0 m")
            return t_impacto, 0.0, v_impacto
        end
    end
end

# Llamada a la función
simulate_flight(m_seca, m_prop0, t_burn, v_e, Cd, A, ρ_aire, g)