# Resolve build and consumer libraries in the current environment. GMP and GMPXX
# come through prs::prs. The imported target keeps dependency paths and any
# in-tree ray-shooting target out of the installed export.
if(TARGET choi::dependencies)
    return()
endif()

find_path(FLINT_INCLUDE_DIR NAMES flint/qqbar.h)
find_library(FLINT_LIBRARY NAMES flint)
find_path(MPFR_INCLUDE_DIR NAMES mpfr.h)
find_library(MPFR_LIBRARY NAMES mpfr)
mark_as_advanced(FLINT_INCLUDE_DIR FLINT_LIBRARY MPFR_INCLUDE_DIR MPFR_LIBRARY)
if(FLINT_INCLUDE_DIR AND FLINT_LIBRARY AND MPFR_INCLUDE_DIR AND MPFR_LIBRARY)
    add_library(choi::dependencies INTERFACE IMPORTED)
    target_include_directories(choi::dependencies SYSTEM INTERFACE "${FLINT_INCLUDE_DIR}" "${MPFR_INCLUDE_DIR}")
    target_link_libraries(choi::dependencies INTERFACE "${FLINT_LIBRARY}" "${MPFR_LIBRARY}" prs::prs Threads::Threads)
endif()
