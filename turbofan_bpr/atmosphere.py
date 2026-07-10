"""
Simplified International Standard Atmosphere (ISA) model.

Two-layer model covering the troposphere and the lower isothermal stratosphere (0-20 km), which spans all realistic turbofan cruise altitudes.

Computes temperature, pressure, density and speed of sound as a function of altitude.
"""

from dataclasses import dataclass

# --- Physical constants ---
G0 = 9.80665      # gravitational acceleration [m/s^2]
R_AIR = 287.05    # specific gas constant for air [J/(kg*K)]
GAMMA = 1.4       # specific heat ratio for air [-]

# --- Sea level reference and tropospheric lapse rate ---
T0_SL = 288.15             # sea level temperature [K] (15 °C)
P0_SL = 101325.0           # sea level pressure [Pa] (1 atm)
LAPSE_RATE = -0.0065       # tropospheric temperature gradient [K/m]
TROPOPAUSE_ALT = 11000.0   # troposphere-stratosphere transition altitude [m] (11 km)


@dataclass
class AtmoState:
    """ Atmospheric conditions at a given altitude. """

    altitude_m: float
    temperature_K: float
    pressure_Pa: float
    density_kg_m3: float
    speed_of_sound_m_s: float


def isa(altitude_m: float) -> AtmoState:
    """ Return the ISA atmospheric state at a given altitude, in meters. """

    if altitude_m <= TROPOPAUSE_ALT:
        T = T0_SL + LAPSE_RATE * altitude_m
        P = P0_SL * (T / T0_SL) ** (-G0 / (LAPSE_RATE * R_AIR))
    else:
        T_tp = T0_SL + LAPSE_RATE * TROPOPAUSE_ALT
        P_tp = P0_SL * (T_tp / T0_SL) ** (-G0 / (LAPSE_RATE * R_AIR))
        T = T_tp
        P = P_tp * pow(2.718281828459045, -G0 *
                       (altitude_m - TROPOPAUSE_ALT) / (R_AIR * T_tp))

    rho = P / (R_AIR * T)
    a = (GAMMA * R_AIR * T) ** 0.5

    return AtmoState(
        altitude_m=altitude_m,
        temperature_K=T,
        pressure_Pa=P,
        density_kg_m3=rho,
        speed_of_sound_m_s=a
    )


if __name__ == "__main__":
    # Example usage for a typical cruise altitude of 35,000 feet (10,668 meters)

    cruise_altitude = 10668.0  # meters (35,000 feet), typical cruise altitude
    state = isa(cruise_altitude)

    print(f"Altitude:          {state.altitude_m:.2f} m")
    print(f"Temperature:       {state.temperature_K:.2f} K")
    print(f"Pressure:          {state.pressure_Pa:.1f} Pa")
    print(f"Density:           {state.density_kg_m3:.4f} kg/m³")
    print(f"Speed of Sound:    {state.speed_of_sound_m_s:.2f} m/s")
