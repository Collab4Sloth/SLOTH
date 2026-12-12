# 3D hexagonal polycrystal of Aagesen et al., Comput. Mater. Sci. 161 (2019): four-grain
# coefficients.json with Table 1 parameters and a common free-energy curvature of 2.57e9 J/m3.
fissiongas_coefficients(4 aagesen --monolithic)

# The mesh is a periodic box of hexahedra built by SLOTH (no mesh file); the grains are initial
# fields of the ideal honeycomb (see main.cpp).

# Short run: 2 steps of dt=5 on 2 ranks (AMR off, the estimator dominates the cost; use -amr for
# production runs). Registered with CTest only with FISSIONGAS_3D_TESTS=ON; the executable is built
# in any case.
set(CURRENT_EXE FissionGas3Dtest3)
fissiongas_3d_case(${CURRENT_EXE} 2 -noamr -t 10 -dtmin 5 -dtmax 5)
if(FISSIONGAS_3D_TESTS)
    # Same run with the monolithic scheme (fully implicit free energy, outputs in SavesMono, no
    # reference): inventories in the columns rho_v_integral and rho_g_integral of
    # SavesMono/Hex3D/time_specialized.csv.
    fissiongas_variant_test(${CURRENT_EXE}mono ${CURRENT_EXE} 2 SavesMono
        -mono -fi -noamr -t 10 -dtmin 5 -dtmax 5)

    # Compare the bubble fraction with a relative tolerance of 0.01%.
    create_col_comparison("Compare${CURRENT_EXE}" "op_time_specialized.csv"
        "Saves/Hex3D/OrderParameters_time_specialized.csv" "2;3;4" relativeEpsilon 1e-4 FALSE
        "${CURRENT_EXE}" "3D FISSIONGAS")

    create_col_comparison("Compare${CURRENT_EXE}Gas" "mug_time_specialized.csv"
        "Saves/Hex3D/MuGas_time_specialized.csv" "2;5" relativeEpsilon 1e-2 FALSE
        "${CURRENT_EXE}" "3D FISSIONGAS")
endif()
