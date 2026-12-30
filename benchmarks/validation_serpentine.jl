"""Reference temperatures, pressure slopes and sealed samples for the mineral law."""
module SerpentineValidation

using Erebus
using Logging

# Gibbs roots for 5 lizardite = 6 forsterite + talc + 9 water, ds62 and IAPWS-95.
# The pressure samples in Pa lie between table entries. Temperatures are in K.
const SERPENTINE_ROOTS = (
    (1154.781984689, 408.946850348),
    (1539.926526059, 413.915075083),
    (2053.525026457, 419.007766473),
    (2738.419634264, 424.229783695),
    (3651.741272548, 429.586238992),
    (4869.675251659, 435.082511974),
    (6493.816315762, 440.724264140),
    (8659.643233601, 446.517453370),
    (11547.81984689, 452.468348015),
    (15399.26526059, 458.583540040),
    (20535.25026457, 464.869956503),
    (27384.19634264, 471.334868371),
    (36517.41272548, 477.985895286),
    (48696.75251659, 484.831004444),
    (64938.16315762, 491.878501063),
    (86596.43233601, 499.137007050),
    (115478.1984689, 506.615423280),
    (153992.6526059, 514.322869289),
    (205352.5026457, 522.268591964),
    (273841.9634264, 530.461831782),
    (365174.1272548, 538.911630929),
    (486967.5251659, 547.626561689),
    (649381.6315762, 556.614345018),
    (865964.3233601, 565.881316975),
    (1154781.984689, 575.431682517),
    (1539926.526059, 585.266468771),
    (2053525.026457, 595.382047230),
    (2738419.634264, 605.768025873),
    (3651741.272548, 616.404197927),
    (4869675.251659, 627.256034241),
    (6493816.315762, 638.267836298),
    (8659643.233601, 649.351931567),
    (11547819.84689, 660.370690979),
    (15399265.26059, 671.104218562),
    (20535250.26457, 681.185280733),
    (27384196.34264, 689.944478154),
    (36517412.72548, 696.182338041),
    (48696752.51659, 700.445459418),
    (64938163.15762, 704.647389163),
    (86596432.33601, 709.342619662),
)

"""
Build a reaction with liquid and steam heats of 40 and 75 kJ/mol.

# Arguments
- `kw`: overrides for the reaction settings.

# Returns
- A reaction configuration with fast hydration and breakdown.

# Throws
- `MethodError` for unknown keywords.
"""
function mineral_reaction(; kw...)
    return Erebus.ReactionConfig(;
        equilibrium_mode=:mineral_data,
        delta_H=75000.0,
        delta_H_liquid=40000.0,
        hydration_mode=3,
        dehydration_mode=3,
        fluid_overpressure_coupling=false,
        kw...,
    )
end

# The reaction volume and enthalpy give P T ΔV/ΔH in K at each midpoint.
const SERPENTINE_SLOPES = (
    (1211.5276586285884, 17.11999609077093),
    (1778.2794100389228, 17.692926045927713),
    (2610.157215682537, 18.295871003591632),
    (3831.186849557288, 18.930934688365475),
    (5623.413251903491, 19.60037870558999),
    (8254.041852680184, 20.30662399009774),
    (12115.276586285881, 21.052245621846634),
    (17782.79410038923, 21.83995718955482),
    (26101.572156825372, 22.67257905640787),
    (38311.868495572875, 23.552982194391863),
    (56234.13251903491, 24.48399527985081),
    (82540.41852680186, 25.468256822437795),
    (121152.76586285888, 26.507985189184083),
    (177827.94100389228, 27.60462579623291),
    (261015.7215682536, 28.758313662328145),
    (383118.6849557289, 29.96705612282641),
    (562341.325190349, 31.225486190906302),
    (825404.1852680182, 32.52294585672166),
    (1211527.6586285888, 33.840499450511565),
    (1778279.410038923, 35.14618612238038),
    (2610157.215682536, 36.38725713530166),
    (3831186.849557289, 37.47697445264256),
    (5623413.251903491, 38.27089680422245),
    (8254041.852680182, 38.52083935494283),
    (12115276.586285876, 37.77465660607742),
    (17782794.100389227, 35.11575595887319),
    (22967361.76338634, 31.284705489269985),
    (26101572.156825386, 28.26861711627074),
    (29663488.391777314, 24.14392038006661),
    (33711476.77550962, 19.15818138517109),
    (38311868.49557285, 15.6365341596513),
    (43540046.53656653, 14.34146158007913),
    (56234132.51903491, 14.536988621738079),
    (82540418.5268019, 17.064636104889694),
)

"""
React a marker at imposed temperature in a column with a prescribed rock pressure.

# Arguments
- `T`, `p`: temperature [K] and rock pressure [Pa].
- `wet`, `phi`: initial wet fraction and porosity.
- `years`, `pf`: duration [yr] and imposed pore pressure [Pa].
- `pressure`: rock pressure by marker [Pa].

# Returns
- Final wet fraction, porosity, energy per mol of rock [J/mol] and pore pressure [Pa].

# Throws
- `DomainError` for invalid reaction inputs.
"""
function column_reaction(T, p, wet, phi; years=1000.0, pf=-1e6, pressure=[p])
    coords=GridCoordinates(5, 5)
    dt=years*31557600
    x=[wet]
    por=[phi]
    pore=[pf]
    arrays=ntuple(_->zeros(6, 6), 5)
    with_logger(NullLogger()) do
        return Erebus.perform_thermochemical_reaction!(
            arrays...,
            fill(pf, 6, 6),
            fill(T, 6, 6),
            [1],
            [coords.xcenter],
            [coords.ycenter],
            [wet],
            x,
            [phi],
            por,
            pore,
            1,
            dt,
            2,
            1;
            coords,
            cfg=mineral_reaction(),
            rock_pressure=pressure,
            ice_latent_heat=true,
            phimin=1e-4,
            phimax=0.9999,
        )
    end
    v = ((1-x[1])*0.120/3300 + x[1]*0.138015/2600)/(1-por[1])
    heat = sum(arrays[4])*dt*v
    return (; wet=x[1], phi=por[1], heat, pore=pore[1])
end

end
