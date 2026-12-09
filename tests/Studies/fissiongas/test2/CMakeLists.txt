# Voro++ polycrystal at the scale of Kim et al. (2022), five grains; Kelly AMR on the Allen-Cahn
# problem (-amr, default) or fixed mesh (-noamr).
fissiongas_coefficients(5 kim --grain-fractions)

# Short AMR run. AMR is attached only to the OrderParameters/Allen-Cahn problem in main.cpp;
# MuVac and MuGas share the mesh and are transferred when it changes.
set(CURRENT_EXE FissionGas2Dtest2)
create_test("${CURRENT_EXE}" "${CURRENT_EXE}" FALSE "2D FISSIONGAS" 6
    -amr -elm_amr 1 -erm_amr 1e-3 -t 10 -dtmin 5 -dtmax 5)
fissiongas_clean_saves("${CURRENT_EXE}")

# Order parameters: bubble integral and average. AMR makes the mesh non-bit-reproducible,
# so compare at a looser tolerance than the fixed-mesh references.
create_col_comparison("Compare${CURRENT_EXE}" "op_time_specialized.csv"
    "Saves/KimVoroAMR/OrderParameters_time_specialized.csv" "2;3;4" relativeEpsilon 1e-4 FALSE
    "${CURRENT_EXE}" "2D FISSIONGAS")

# Gas chemical potential and inventory: iterative solves are not bit-reproducible under AMR.
create_col_comparison("Compare${CURRENT_EXE}Gas" "mug_time_specialized.csv"
    "Saves/KimVoroAMR/MuGas_time_specialized.csv" "2;5" relativeEpsilon 1e-2 FALSE
    "${CURRENT_EXE}" "2D FISSIONGAS")
