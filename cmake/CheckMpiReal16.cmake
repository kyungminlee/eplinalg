# Verify that the MPI implementation provides MPI_REAL16 and
# MPI_COMPLEX32. The kind16 (REAL(KIND=16) / __float128) BLACS, MUMPS
# and quad-mpi sources use these two datatypes directly; without them
# the build fails partway through compilation with an undeclared
# identifier. This turns that into one clear configure-time error.
#
# Usage (after find_package(MPI) has found the C component):
#   include(${CMAKE_CURRENT_SOURCE_DIR}/CheckMpiReal16.cmake)
#   check_mpi_real16()          # FATAL_ERROR if unsupported
#
# The result is cached as HAVE_MPI_REAL16.
include_guard(GLOBAL)

include(CheckCSourceCompiles)

function(check_mpi_real16)
    set(CMAKE_REQUIRED_LIBRARIES MPI::MPI_C)
    check_c_source_compiles("
        #include <mpi.h>
        int main(void) {
            MPI_Datatype dt_real = MPI_REAL16;
            MPI_Datatype dt_cplx = MPI_COMPLEX32;
            (void)dt_real; (void)dt_cplx;
            return 0;
        }
    " HAVE_MPI_REAL16)

    if(NOT HAVE_MPI_REAL16)
        message(FATAL_ERROR
            "The MPI implementation does not provide MPI_REAL16 / MPI_COMPLEX32. "
            "The kind16 MPI libraries (BLACS, ScaLAPACK, MUMPS) require an MPI "
            "library built with 128-bit real support.")
    endif()
endfunction()
