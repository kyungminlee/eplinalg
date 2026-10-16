/* multifloats_bridge.h -- C / C++ bridge for the multifloats (m/w)
 * double-double types, used by the migrated BLACS / PBLAS / XBLAS /
 * ScaLAPACK-C sources and by the installed ``mw*.h`` headers.
 *
 * Exposes the upstream multifloats names ``float64x2`` and
 * ``complex64x2`` (also the names emitted by the C migrator) at file
 * scope, the PBLAS array forms ``cmplxM`` / ``cmplxDD``, and the MPI
 * datatype + op handle declarations (registered by
 * multifloats_mpi_init, defined in multifloats_mpi.cpp). The rest
 * depends on the language of the including translation unit:
 *
 *   C++17 and later -- the full C++ API (MULTIFLOATS_BRIDGE_CXX_API is
 *     defined). ``float64x2`` is upstream's operator-rich
 *     ``multifloats::float64x2``, and the bridge adds:
 *       - mixed-type operators (``double op float64x2``)
 *       - MF_IS_ZERO / MF_IS_ONE macros for the C migrator's PBLAS rewrites
 *       - mf_abs / mf_cabs1 helpers (BLACS ABS / CABS1 macro replacements)
 *     The migrated sources are compiled against this view (as C++17,
 *     with  -include multifloats_bridge.h).
 *
 *   C, and C++ before C++17 -- plain data. ``float64x2`` / ``complex64x2``
 *     are structs of two / four doubles with the layout and calling
 *     convention of the C++17 class, which is all a caller of the
 *     ``mw*.h`` routines needs: they take these values by pointer or by
 *     value and never operate on them in the header. There are no
 *     operators; C gets upstream's C ABI (adddd, muldd, ...) for
 *     arithmetic, C++ before C++17 gets the types alone (there,
 *     ``multifloats::float64x2`` itself is the plain struct).
 *
 * Requires: <mpi.h>, and -- in C and in C++17 or later -- the
 * multifloats (>= v0.6.0) headers on the include path (either
 * installed, or from a FetchContent'd checkout). The upstream POD
 * ``multifloats::float64x2`` is the operator-rich C++ class we
 * re-export as global ``float64x2``; ``multifloats::complex64x2`` is
 * the matching POD struct with ``.re`` / ``.im`` members of type
 * ``float64x2``.
 */
#ifndef MULTIFLOATS_BRIDGE_H
#define MULTIFLOATS_BRIDGE_H

/* The full C++ API is upstream <multifloats.h>'s C++ section, which is
 * C++17: it does not compile as C++11, and as C++14 it leans on GCC /
 * Clang extensions (C++17 hex-float literals, libstdc++'s <charconv> in
 * C++14 mode). Gate on the standard upstream promises, not on what
 * happens to compile. */
#if defined(__cplusplus) && __cplusplus >= 201703L
#  define MULTIFLOATS_BRIDGE_CXX_API 1
#endif

#if defined(MULTIFLOATS_BRIDGE_CXX_API)

/* PBLAS's ``pblas.h`` defines ``#define Int int`` at file scope, which
 * breaks multifloats's ``template <typename Int>`` parameter name.
 * Push/pop the macro around the upstream include so the template
 * parameter is parsed verbatim while leaving the rest of the TU's use
 * of ``Int`` alone.
 */
#pragma push_macro("Int")
#undef Int
#include <multifloats.h>
#pragma pop_macro("Int")

#elif !defined(__cplusplus)

/* C: upstream's C-ABI section defines the plain-data float64x2 /
 * complex64x2 (struct tags + typedefs) and the adddd / muldd / ...
 * entry points that do arithmetic on them. Including it rather than
 * re-declaring the structs keeps a TU that also includes
 * <multifloats.h> itself free of a struct redefinition. */
#include <multifloats.h>

#endif

/* Skip the C++ MPI bindings (mpicxx.h). Without this guard, any migrated
 * source compiled as C++ that transitively pulls in <mpi.h> through this
 * bridge gets thousands of template declarations from mpicxx.h. Those
 * templates cannot live inside the ``extern "C" { … }`` wrap that the
 * c_migrator post-pass injects around .c bodies, so the link of
 * scalapack_c (whose REDIST sources include redist.h ->
 * multifloats_bridge.h -> mpi.h) fails. Defining MPICH_SKIP_MPICXX /
 * OMPI_SKIP_MPICXX before the include is the documented way to compile
 * MPI clients without the C++ bindings. */
#define MPICH_SKIP_MPICXX 1
#define OMPI_SKIP_MPICXX 1
#include <mpi.h>

#if defined(MULTIFLOATS_BRIDGE_CXX_API)

/* ------------------------------------------------------------------ */
/* Bring the upstream types into the global namespace under the same  */
/* names the C migrator emits.                                        */
/* ------------------------------------------------------------------ */

using float64x2 = multifloats::float64x2;

/* The migrated BLACS sources reference complex members through the
 * BLACS DCOMPLEX convention (.r/.i), while upstream's POD spells them
 * .re/.im. Provide a layout-compatible local struct with anonymous
 * unions so both spellings resolve. The 4×double layout matches
 * ``multifloats::complex64x2``; reinterpret_cast between the two is
 * safe and used by the MPI op kernels. */
struct complex64x2 {
    union { float64x2 r; float64x2 re; };
    union { float64x2 i; float64x2 im; };
    complex64x2() : r{}, i{} {}
    complex64x2(float64x2 re_, float64x2 im_) : r(re_), i(im_) {}
};

#elif defined(__cplusplus)

/* C++ before C++17: upstream <multifloats.h> picks its C++ section on
 * __cplusplus alone, so it cannot be included here (nor by the
 * includer: it would also redefine multifloats::float64x2). Declare
 * the C++17 view's types with their data members only. They have to
 * be the *same* types -- same names, same members -- not just the same
 * layout: a program may mix C++11 and C++17 translation units, and
 * GCC's LTO treats a differently named struct as an unrelated type for
 * alias analysis, miscompiling float64x2 data handed across. Like the
 * C++17 class they are trivially copyable, so they are passed by value
 * the same way too (upstream's float64x2.h makes the same argument for
 * its own C ABI), and every extern "C" routine in the mw*.h headers
 * links and runs unchanged. */
namespace multifloats { struct float64x2 { double limbs[2]; }; }
typedef multifloats::float64x2 float64x2;
struct complex64x2 {
    union { float64x2 r; float64x2 re; };
    union { float64x2 i; float64x2 im; };
};

#endif

/* PBLAS / BLACS C array form for double-double complex.
 * The migrator's ``c_type_aliases`` in pblas.yaml rewrites
 * ``cmplx`` / ``cmplx16`` to ``cmplx{RPU}`` (= ``cmplxM`` for the
 * current multifloats M-prefix). ``cmplxDD`` is the original
 * DD/ZZ-era spelling, still used by codegen/recipes/pblas/
 * mfc_overrides/pb_cwtypeset.c; both names alias the same 2×float64x2 layout. */
typedef float64x2 cmplxM[2];
typedef float64x2 cmplxDD[2];

#if defined(MULTIFLOATS_BRIDGE_CXX_API)

/* ------------------------------------------------------------------ */
/* MF_IS_* macros injected by c_migrator for C scalar comparisons.    */
/* In C++ they just use the native == operator on MultiFloat.         */
/* ------------------------------------------------------------------ */

#define MF_IS_ZERO(x) ((x) == float64x2{0.0})
#define MF_IS_ONE(x)  ((x) == float64x2{1.0})

/* ------------------------------------------------------------------ */
/* Mixed-type operators.                                              */
/*                                                                    */
/* The upstream class defines only same-type operators plus a         */
/* non-explicit constructor from ``double``, so ``x op 1.0`` works    */
/* via implicit conversion. The reversed form ``1.0 op x`` needs      */
/* these free functions — PBLAS uses idioms like ``ONE + ssq*...``    */
/* with ONE=1.0 (double).                                             */
/* ------------------------------------------------------------------ */

inline float64x2 operator+(double a, float64x2 b) { return float64x2{a} + b; }
inline float64x2 operator-(double a, float64x2 b) { return float64x2{a} - b; }
inline float64x2 operator*(double a, float64x2 b) { return float64x2{a} * b; }
inline float64x2 operator/(double a, float64x2 b) { return float64x2{a} / b; }
inline bool operator==(double a, float64x2 b) { return float64x2{a} == b; }
inline bool operator!=(double a, float64x2 b) { return float64x2{a} != b; }
inline bool operator<(double a, float64x2 b)  { return float64x2{a} < b; }
inline bool operator>(double a, float64x2 b)  { return float64x2{a} > b; }
inline bool operator<=(double a, float64x2 b) { return float64x2{a} <= b; }
inline bool operator>=(double a, float64x2 b) { return float64x2{a} >= b; }

/* ------------------------------------------------------------------ */
/* Integer truncation helper.                                          */
/* ------------------------------------------------------------------ */

inline int mf_to_int(float64x2 x) {
    return static_cast<int>(static_cast<double>(x));
}

/* ------------------------------------------------------------------ */
/* Absolute value (for BLACS ABS macro compatibility).                */
/* ------------------------------------------------------------------ */

inline float64x2 mf_abs(float64x2 x) { return x < float64x2{0.0} ? -x : x; }
inline float64x2 mf_cabs1(complex64x2 z) { return mf_abs(z.re) + mf_abs(z.im); }

#endif /* MULTIFLOATS_BRIDGE_CXX_API */

/* ------------------------------------------------------------------ */
/* MPI handle externs + init (defined in multifloats_mpi.cpp).        */
/* ------------------------------------------------------------------ */

#ifdef __cplusplus
extern "C" {
#endif

extern MPI_Datatype MPI_FLOAT64X2;
extern MPI_Datatype MPI_COMPLEX64X2;

extern MPI_Op MPI_MM_SUM;
extern MPI_Op MPI_WW_SUM;
extern MPI_Op MPI_MM_AMX;
extern MPI_Op MPI_MM_AMN;
extern MPI_Op MPI_WW_AMX;
extern MPI_Op MPI_WW_AMN;

void multifloats_mpi_init(void);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* MULTIFLOATS_BRIDGE_H */
