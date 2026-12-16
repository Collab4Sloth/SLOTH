# Two intergranular bubbles in a bicrystal (Kim et al., Mater. Theory 6 (2022) 7, 1800 K).
fissiongas_coefficients(2 kim --monolithic)

# Short run of the two-bubble geometry and coupled transport.
create_test("FissionGas2Dtest1" "FissionGas2Dtest1" FALSE "2D FISSIONGAS" 2
    -t 100 -dtmin 10 -dtmax 10)
fissiongas_clean_saves("FissionGas2Dtest1")

# Same run with the monolithic scheme (outputs in SavesMono): integral of eta_b and inventories of
# the species (columns rho_v_integral and rho_g_integral, gas produced: not conserved).
fissiongas_variant_test(FissionGas2Dtest1mono FissionGas2Dtest1 2 SavesMono
    -mono -t 100 -dtmin 10 -dtmax 10)
create_col_comparison("CompareFissionGas2Dtest1mono" "mono_time_specialized.csv"
    "SavesMono/Bubbles/time_specialized.csv" "2;3;11;12" relativeEpsilon 1e-6 FALSE
    "FissionGas2Dtest1mono" "2D FISSIONGAS")

# Order parameters: bubble integral and average.
create_col_comparison("CompareFissionGas2Dtest1" "op_time_specialized.csv"
    "Saves/Bubbles/OrderParameters_time_specialized.csv" "2;3;4" relativeEpsilon 1e-6 FALSE
    "FissionGas2Dtest1" "2D FISSIONGAS")

# Gas chemical potential: the transport equation, the production term confined to the matrix by the
# switching function (SourceTerm integrator), and the partitioning of the species between the
# phases (PhaseChangeSource integrator). The last column is the gas inventory of the domain.
create_col_comparison("CompareFissionGas2Dtest1Gas" "mug_time_specialized.csv"
    "Saves/Bubbles/MuGas_time_specialized.csv" "2;5" relativeEpsilon 1e-6 FALSE
    "FissionGas2Dtest1" "2D FISSIONGAS")
