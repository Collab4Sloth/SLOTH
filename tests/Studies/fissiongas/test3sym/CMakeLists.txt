# Half cell of test3 with reflection-symmetric initial bubbles (see README.md).
set(CURRENT_EXE FissionGas3Dtest3sym)
# Box of hexahedra built by SLOTH, periodic in y and z (no mesh file).
fissiongas_coefficients(4 aagesen --monolithic)

# One fixed-mesh time step. Registered with CTest only with FISSIONGAS_3D_TESTS=ON; the executable
# is built in any case.
fissiongas_3d_case(${CURRENT_EXE} 2 -noamr -t 1 -dtmin 1 -dtmax 1)
if(FISSIONGAS_3D_TESTS)
    # Same run with the monolithic scheme (fully implicit free energy, outputs in SavesMono, no
    # reference): inventories in the columns rho_v_integral and rho_g_integral of
    # SavesMono/Hex3DSym/time_specialized.csv.
    fissiongas_variant_test(${CURRENT_EXE}mono ${CURRENT_EXE} 2 SavesMono
        -mono -fi -noamr -t 1 -dtmin 1 -dtmax 1)
endif()
