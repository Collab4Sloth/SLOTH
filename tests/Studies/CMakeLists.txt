
if(SLOTH_USE_VORO)
    add_subdirectory(multigrains)
endif(SLOTH_USE_VORO)

add_subdirectory(sintering)
add_subdirectory(nucleation)
add_subdirectory(ostwald)
add_subdirectory(DendriticGrowth)
add_subdirectory(fissiongas)