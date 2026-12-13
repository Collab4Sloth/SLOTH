# Random 3D periodic Voronoi polycrystal with the model of Aagesen et al., Comput. Mater. Sci. 161
# (2019): eight-grain coefficients.json with the parameters of test3.
fissiongas_coefficients(8 aagesen --monolithic)

# The mesh is a periodic cube of hexahedra built by SLOTH; the microstructure comes from the
# kernel generator (Voro++ for the grain faces, triple lines and corners, see main.cpp).

# Short run: 1 step on 2 ranks on a coarse mesh (AMR off). Registered with CTest only with
# FISSIONGAS_3D_TESTS=ON (no reference yet: smoke test); the executable is built in any case.
set(CURRENT_EXE FissionGas3Dtest4)
# External CSV file of the seeds (-csv): the default random seeds, Voronoi (r = 0)
configure_file(seeds_test4.csv ${CMAKE_CURRENT_BINARY_DIR}/seeds_test4.csv COPYONLY)
fissiongas_3d_case(${CURRENT_EXE} 2 -noamr -dx 80 -t 5 -dtmin 5 -dtmax 5)
if(FISSIONGAS_3D_TESTS)
    # Same run with the monolithic scheme (outputs in SavesMono).
    fissiongas_variant_test(${CURRENT_EXE}mono ${CURRENT_EXE} 2 SavesMono
        -mono -fi -noamr -dx 80 -t 5 -dtmin 5 -dtmax 5)
endif()
