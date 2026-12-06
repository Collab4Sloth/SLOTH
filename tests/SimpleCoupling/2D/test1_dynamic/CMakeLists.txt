create_test("Coupling2Dtest1Dynamic" "Coupling2Dtest1Dynamic" FALSE "2D EXE COUPLING" 1)
configure_file(${CMAKE_SOURCE_DIR}/Mesh-examples/camembert2D.msh ${CMAKE_CURRENT_BINARY_DIR}/camembert2D.msh COPYONLY)

# Same computation as test1 (Coupling<PB, PB>) with a DynamicCoupling:
# Saves identical byte for byte
add_test(NAME CompareCoupling2Dtest1Dynamic
         COMMAND diff -r ${CMAKE_CURRENT_BINARY_DIR}/../test1/Saves ${CMAKE_CURRENT_BINARY_DIR}/Saves)
set_tests_properties(CompareCoupling2Dtest1Dynamic PROPERTIES
                     DEPENDS "Coupling2Dtest1;Coupling2Dtest1Dynamic" LABELS "2D COUPLING")
