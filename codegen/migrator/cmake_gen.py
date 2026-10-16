"""CMake project generation for the single-library ``migrator build`` path.

Extracted verbatim from ``__main__.py`` (Cluster 6) as part of the migrator
file-restructuring refactor. Behaviour is unchanged; ``cmd_build`` imports
``generate_cmake`` from here.

:func:`generate_cmake` resolves the names and source lists both templates
need into a :class:`_Context`, then dispatches on ``language`` to one of
the per-language template functions. Almost all of the work is string
templating; the only side effects are the two file copies (the bridge
header and the extended-precision probe).
"""
import shutil
from pathlib import Path
from typing import NamedTuple

# Shared multifloats-acquisition snippet, spliced into both the C and the
# Fortran template below. Plain string (no f-string placeholders) so the
# ``${...}`` CMake variables need no brace doubling. Deliberately simpler
# than the top-level cmake/CMakeLists.txt acquisition (no binary-release
# mode): single-library ``migrator build`` trees always build multifloats
# from source via FetchContent or a local -DMULTIFLOATS_DIR checkout.
_MULTIFLOATS_ACQUIRE = """\
set(BUILD_TESTING OFF CACHE BOOL "Disable tests in fetched multifloats" FORCE)
set(MULTIFLOATS_BUILD_BENCH OFF CACHE BOOL "Disable benches in fetched multifloats" FORCE)
if(DEFINED MULTIFLOATS_DIR)
    message(STATUS "Using local multifloats: ${MULTIFLOATS_DIR}")
    add_subdirectory(${MULTIFLOATS_DIR}
        ${CMAKE_CURRENT_BINARY_DIR}/_mf EXCLUDE_FROM_ALL)
else()
    include(FetchContent)
    set(MULTIFLOATS_GIT_REPO "https://github.com/kyungminlee/multifloats.git"
        CACHE STRING "Git URL for the multifloats library")
    # multifloats v0.6.0 fixed the ${CMAKE_SOURCE_DIR} include-path
    # leak (upstream issue #23). Earlier tags fail at configure when
    # add_subdirectory'd; don't drop below this floor.
    set(MULTIFLOATS_GIT_TAG "v0.6.0"
        CACHE STRING "Git tag/branch/commit for multifloats (>= v0.6.0)")
    message(STATUS "Fetching multifloats from ${MULTIFLOATS_GIT_REPO} (${MULTIFLOATS_GIT_TAG})")
    FetchContent_Declare(multifloats_fetch
        GIT_REPOSITORY ${MULTIFLOATS_GIT_REPO}
        GIT_TAG        ${MULTIFLOATS_GIT_TAG}
    )
    FetchContent_Populate(multifloats_fetch)
    add_subdirectory(
        ${multifloats_fetch_SOURCE_DIR}
        ${CMAKE_CURRENT_BINARY_DIR}/_mf EXCLUDE_FROM_ALL)
endif()
"""


def _impi_headers_block(impi_default: str) -> str:
    """The vendored-Intel-MPI-headers default, shared by both templates."""
    return f"""if(NOT DEFINED IMPI_HEADERS)
    set(IMPI_HEADERS "{impi_default}"
        CACHE PATH "Path to vendored Intel MPI headers")
endif()
include_directories(${{IMPI_HEADERS}})"""


class _Context(NamedTuple):
    """Everything the templates read, resolved once by ``generate_cmake``.

    Names (``precision_lib``, ``common_lib``) and the newline-joined
    source lists are derived from the recipe up front so each template
    is a single f-string with no bookkeeping of its own.
    """
    output_dir: Path
    project_root: Path
    lib_name: str
    target_mode: object          # target_mode.TargetMode
    precision_lib: str
    common_lib: str
    common_list: str
    precision_list: str
    ref_list: str
    impi_default: str


def _stage_bridge_header(ctx: _Context) -> None:
    """Copy ``multifloats_bridge.h`` into the output dir's ``_helpers/``.

    The migrated C sources ``#include "multifloats_bridge.h"``; staging
    it next to them puts it on the include path, mirroring what
    ``cmd_stage`` does for the shared driver.
    """
    mf_local = ctx.project_root / 'src' / 'multifloats-mpi'
    bridge_h_src = mf_local / 'multifloats_bridge.h'
    if not bridge_h_src.is_file():
        return
    helpers_dst = ctx.output_dir / '_helpers'
    helpers_dst.mkdir(exist_ok=True)
    staged = helpers_dst / bridge_h_src.name
    # The MPICH_SKIP_MPICXX / OMPI_SKIP_MPICXX guard that used
    # to be spliced in here (so scalapack_c's C-as-C++ build
    # doesn't drag mpicxx.h templates into the migrator's
    # ``extern "C" { … }`` wrap) is now baked into the header.
    shutil.copy2(bridge_h_src, staged)


def _c_multifloats_blocks(ctx: _Context) -> tuple[str, str]:
    """The two multifloats stanzas spliced into the C template.

    Returns ``('', '')`` on KIND targets, which have no multifloats
    dependency at all.
    """
    if ctx.target_mode.module_name is None:
        return '', ''

    precision_lib = ctx.precision_lib
    common_lib = ctx.common_lib
    _stage_bridge_header(ctx)

    c_mf_link = (
        '\n'
        '# multifloats: FetchContent (or local via -DMULTIFLOATS_DIR) so the\n'
        '# migrated sources can link against ``libmultifloats.a`` (C++) and\n'
        '# include ``multifloats_bridge.h`` (staged into ./_helpers/).\n'
        + _MULTIFLOATS_ACQUIRE
        + 'include_directories(${CMAKE_CURRENT_SOURCE_DIR}/_helpers)\n'
    )
    c_mf_deps = f"""
if(TARGET multifloats)
    target_link_libraries({precision_lib} PUBLIC multifloats)
    if(TARGET {common_lib})
        target_link_libraries({common_lib} PUBLIC multifloats)
    endif()
endif()
# Migrated .c bodies do arithmetic on ``float64x2``, and the bridge
# header (multifloats_bridge.h) provides its operators only to C++17
# translation units (C and older C++ get the plain-data types alone).
# Reclassify the migrated sources to LANGUAGE CXX so they go through
# the C++ compiler while keeping their .c extension on disk.
set_source_files_properties(${{PRECISION_SOURCES}} PROPERTIES LANGUAGE CXX)
if(COMMON_SOURCES)
    set_source_files_properties(${{COMMON_SOURCES}} PROPERTIES LANGUAGE CXX)
endif()
# C-as-C++ flags (mirror add_migrated_c_library in the shared driver):
#   - cxx_std_17: multifloats requires it.
#   - -fpermissive: BLACS/PBLAS bodies have implicit ``void *`` →
#     ``char *`` casts (e.g. BI_iMPI_amn.c:12) that C accepts and C++
#     rejects. Tolerated on g++; clang++ does NOT honor this flag,
#     so a clang-based multifloats build still needs the explicit-cast
#     overrides in ``codegen/recipes/<lib>/mfc_overrides/``.
#   - -Wno-write-strings: silences `const char[]` -> `char *` literals.
#   - MPICH_SKIP_MPICXX / OMPI_SKIP_MPICXX: keep mpicxx.h's templates
#     out of the migrator-injected ``extern "C" {{ ... }}`` wrap.
target_compile_features({precision_lib} PRIVATE cxx_std_17)
target_compile_options({precision_lib} PRIVATE -fpermissive -Wno-write-strings)
target_compile_definitions({precision_lib} PRIVATE
    MPICH_SKIP_MPICXX OMPI_SKIP_MPICXX)
if(TARGET {common_lib})
    target_compile_features({common_lib} PRIVATE cxx_std_17)
    target_compile_options({common_lib} PRIVATE -fpermissive -Wno-write-strings)
    target_compile_definitions({common_lib} PRIVATE
        MPICH_SKIP_MPICXX OMPI_SKIP_MPICXX)
endif()
"""
    return c_mf_link, c_mf_deps


def _generate_c_cmake(ctx: _Context) -> str:
    """The CMakeLists.txt text for a migrated C library."""
    precision_lib = ctx.precision_lib
    common_lib = ctx.common_lib
    common_list = ctx.common_list
    precision_list = ctx.precision_list

    c_mf_link, c_mf_deps = _c_multifloats_blocks(ctx)

    # Add CXX to project() languages when multifloats is in play —
    # multifloats's targets request cxx_std_17 features from the
    # embedding project. Harmless on KIND targets (small detect
    # cost, no sources compiled as C++).
    project_langs = 'C CXX' if ctx.target_mode.module_name is not None else 'C'

    return f"""\
cmake_minimum_required(VERSION 3.20)
project({precision_lib} {project_langs})

# --- Compiler flags ---
set(CMAKE_C_FLAGS "${{CMAKE_C_FLAGS}} -w")

# --- MPI: default to vendored Intel MPI headers ---
# ``extern/impi-headers/`` ships mpi.h and mpif.h at the Intel MPI
# ABI so the build compiles against a stable MPI surface without
# requiring every contributor to install an MPI runtime. Link-time
# libraries still come from whichever MPI runtime the user provides
# (impi-rt / OpenMPI / MPICH — headers are ABI-compatible).
# Users who want a different MPI's *headers* can override IMPI_HEADERS.
{_impi_headers_block(ctx.impi_default)}
find_package(MPI COMPONENTS C QUIET)
{c_mf_link}
# --- Common (type-independent) library ---
set(COMMON_SOURCES
    {common_list}
)

# --- Precision-specific library ---
set(PRECISION_SOURCES
    {precision_list}
)

# Header include path
include_directories(${{CMAKE_CURRENT_SOURCE_DIR}}/src)

if(COMMON_SOURCES)
    add_library({common_lib} STATIC ${{COMMON_SOURCES}})
endif()

add_library({precision_lib} STATIC ${{PRECISION_SOURCES}})
if(TARGET {common_lib})
    target_link_libraries({precision_lib} PUBLIC {common_lib})
endif()
{c_mf_deps}
# --- Install rules ---
install(TARGETS {precision_lib} ARCHIVE DESTINATION lib)
if(TARGET {common_lib})
    install(TARGETS {common_lib} ARCHIVE DESTINATION lib)
endif()
"""


def _fortran_multifloats_blocks(ctx: _Context) -> tuple[str, str]:
    """The two multifloats stanzas spliced into the Fortran template.

    Returns ``('', '')`` on KIND targets. The ``la_constants_mw`` /
    ``la_xisnan_mw`` helper modules that the migrated source depends on
    for its ``la_constants`` USE clauses live in the shared LAPACK SRC
    dir alongside the ``_ey``/``_qx`` pairs and ride inside
    PRECISION_SOURCES (routed there by ``cmd_build``'s own-suffix pair
    filter), so they need no stanza here.
    """
    if ctx.target_mode.module_name is None:
        return "", ""

    precision_lib = ctx.precision_lib
    # Resolve absolute paths to external dependencies so the
    # generated CMakeLists.txt works from any output directory.
    # multifloats-mpi extras: Fortran-side MPI handle module
    # used by MUMPS (``USE multifloats_mpi_f``).
    _mf_mpi_dir = (ctx.project_root / 'src' / 'multifloats-mpi').resolve()
    mf_link = f"""
# Fetch the multifloats library from GitHub (default) or use a local
# checkout via -DMULTIFLOATS_DIR=/path/to/multifloats. We add the
# multifloats *top-level* directory so its CMakeLists.txt runs — the
# src/CMakeLists.txt references ``CMAKE_SOURCE_DIR/include`` which is
# wrong outside a top-level build. Tests/benches are suppressed via
# cache variables set before the subdirectory add.
{_MULTIFLOATS_ACQUIRE}
# multifloats_mpi_f.f90: Fortran module exposing the C-side MPI
# datatype handles (MPI_FLOAT64X2 / MPI_MM_SUM / ...) via bind(c).
# MUMPS's migrated source `USE multifloats_mpi_f` requires the .mod;
# other libraries route MPI through C and don't need this target.
set(MF_MPI_DIR "{_mf_mpi_dir}"
    CACHE PATH "Directory containing multifloats_mpi_f.f90")
if(EXISTS "${{MF_MPI_DIR}}/multifloats_mpi_f.f90")
    add_library(multifloats_mpi_f STATIC
        "${{MF_MPI_DIR}}/multifloats_mpi_f.f90")
    set_target_properties(multifloats_mpi_f PROPERTIES
        Fortran_MODULE_DIRECTORY ${{CMAKE_CURRENT_BINARY_DIR}}/mod)
    target_include_directories(multifloats_mpi_f PUBLIC
        $<BUILD_INTERFACE:${{CMAKE_CURRENT_BINARY_DIR}}/mod>)
    if(MPI_Fortran_FOUND)
        target_link_libraries(multifloats_mpi_f PUBLIC MPI::MPI_Fortran)
    endif()
endif()
"""
    mf_deps = f"""
if(TARGET multifloats)
    target_link_libraries({precision_lib} PUBLIC multifloats)
endif()
# multifloatsf is the Fortran half of multifloats — provides the
# ``multifloats.mod`` module that the migrated source's ``use
# multifloats`` clauses resolve against. Wrap in $<BUILD_INTERFACE:>
# because multifloats owns its own install/export set; we just need
# the .mod path during this build.
if(TARGET multifloatsf)
    target_link_libraries({precision_lib} PUBLIC
        $<BUILD_INTERFACE:multifloatsf>)
endif()
if(TARGET multifloats_mpi_f)
    target_link_libraries({precision_lib} PUBLIC multifloats_mpi_f)
endif()
"""
    return mf_link, mf_deps


def _generate_fortran_cmake(ctx: _Context) -> str:
    """The CMakeLists.txt text for a migrated Fortran library."""
    lib_name = ctx.lib_name
    precision_lib = ctx.precision_lib
    common_lib = ctx.common_lib
    common_list = ctx.common_list
    precision_list = ctx.precision_list
    ref_list = ctx.ref_list

    mf_link, mf_deps = _fortran_multifloats_blocks(ctx)

    return f"""\
cmake_minimum_required(VERSION 3.20)
project({precision_lib} Fortran C CXX)

# --- Compiler flags ---
set(CMAKE_Fortran_FLAGS "${{CMAKE_Fortran_FLAGS}} -w")
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    set(CMAKE_Fortran_FLAGS "${{CMAKE_Fortran_FLAGS}} -std=legacy")
endif()

# Source-form line-length relief. The migrator lengthens tokens (e.g.
# MPI_DOUBLE_COMPLEX -> MPI_C_LONG_DOUBLE_COMPLEX), which can push
# fixed-form .F lines past column 72 and free-form .f90 lines past 132.
# Disable both limits, keyed on compiler family. Mirrors
# add_migrated_fortran_library in cmake/CMakeLists.txt (the canonical
# `migrator stage` path) so single-library `migrator build` builds stay
# consistent across gfortran / flang / Intel. CMAKE_Fortran_COMPILER_ID
# is the built-in analog of that file's FORTRAN_COMPILER_FAMILY.
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU|Flang")
    set(_fortran_line_length_flags
        $<$<COMPILE_LANGUAGE:Fortran>:-ffixed-line-length-none>
        $<$<COMPILE_LANGUAGE:Fortran>:-ffree-line-length-none>)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
    set(_fortran_line_length_flags
        $<$<COMPILE_LANGUAGE:Fortran>:-extend-source>)
else()
    set(_fortran_line_length_flags "")
endif()

# Enable Fortran preprocessing for .F90 files
set(CMAKE_Fortran_PREPROCESS ON)

# --- MPI: default to vendored Intel MPI headers ---
# See note in the C template: headers come from ``extern/impi-headers/``
# unconditionally; the runtime comes from whichever MPI the user links
# against at final link time. MUMPS uses ``INCLUDE 'mpif.h'`` in 231
# source files and never ``USE mpi``, so F77 headers are enough.
{_impi_headers_block(ctx.impi_default)}
find_package(MPI COMPONENTS Fortran QUIET)

# Detect extended-precision (KIND=10 / KIND=16) support.
# Shared probe sits in cmake/DetectExtendedPrecision.cmake; copied
# next to this CMakeLists.txt at generation time so the staging
# tree stays self-contained.
include(${{CMAKE_CURRENT_SOURCE_DIR}}/DetectExtendedPrecision.cmake)
{mf_link}
# --- Standard-precision sibling archive ---
# Built from upstream Fortran sources alongside the migrated archive.
# Carries the original S/D/C/Z entry points and the precision-
# independent helpers (LSAME, XERBLA, LA_XISNAN module, ...) that
# the migrated archive's bodies reference but don't ship themselves.
# The migrated archive PUBLIC-links this so downstreams resolve both
# symbol families through one link line. Modules also flow to the
# migrated build via the shared module directory.
set(REF_SOURCES
    {ref_list}
)

if(REF_SOURCES)
    add_library({lib_name} STATIC ${{REF_SOURCES}})
    set_target_properties({lib_name} PROPERTIES
        Fortran_MODULE_DIRECTORY ${{CMAKE_CURRENT_BINARY_DIR}}/mod)
    target_include_directories({lib_name} PUBLIC
        $<BUILD_INTERFACE:${{CMAKE_CURRENT_BINARY_DIR}}/mod>)
    # Disable the line-length limit on the standard archive too — same
    # family-aware flags as the precision archive (set above) — so the
    # build stays consistent across the pair.
    target_compile_options({lib_name} PRIVATE ${{_fortran_line_length_flags}})
endif()

# --- Common (type-independent) library ---
set(COMMON_SOURCES
    {common_list}
)

# --- Precision-specific library ---
set(PRECISION_SOURCES
    {precision_list}
)

if(COMMON_SOURCES)
    add_library({common_lib} STATIC ${{COMMON_SOURCES}})
    set_target_properties({common_lib} PROPERTIES
        Fortran_MODULE_DIRECTORY ${{CMAKE_CURRENT_BINARY_DIR}}/mod)
    target_include_directories({common_lib} PUBLIC
        $<BUILD_INTERFACE:${{CMAKE_CURRENT_BINARY_DIR}}/mod>)
    target_compile_options({common_lib} PRIVATE ${{_fortran_line_length_flags}})
endif()

add_library({precision_lib} STATIC ${{PRECISION_SOURCES}})
set_target_properties({precision_lib} PROPERTIES
    Fortran_MODULE_DIRECTORY ${{CMAKE_CURRENT_BINARY_DIR}}/mod)
target_include_directories({precision_lib} PUBLIC
    $<BUILD_INTERFACE:${{CMAKE_CURRENT_BINARY_DIR}}/mod>
    $<BUILD_INTERFACE:${{CMAKE_CURRENT_SOURCE_DIR}}>)
target_compile_options({precision_lib} PRIVATE ${{_fortran_line_length_flags}})
if(TARGET {common_lib})
    target_link_libraries({precision_lib} PUBLIC {common_lib})
endif()
if(TARGET {lib_name})
    target_link_libraries({precision_lib} PUBLIC {lib_name})
endif()
if(MPI_Fortran_FOUND)
    target_link_libraries({precision_lib} PUBLIC MPI::MPI_Fortran)
    if(TARGET {common_lib})
        target_link_libraries({common_lib} PUBLIC MPI::MPI_Fortran)
    endif()
    if(TARGET {lib_name})
        target_link_libraries({lib_name} PUBLIC MPI::MPI_Fortran)
    endif()
endif()
{mf_deps}

# --- Install rules ---
install(TARGETS {precision_lib} ARCHIVE DESTINATION lib)
if(TARGET {common_lib})
    install(TARGETS {common_lib} ARCHIVE DESTINATION lib)
endif()
if(TARGET {lib_name})
    install(TARGETS {lib_name} ARCHIVE DESTINATION lib)
endif()
"""


# Language dispatch. Anything that isn't explicitly C gets the Fortran
# template — the historical ``if language == 'c': ... else: ...``.
_TEMPLATES = {
    'c': _generate_c_cmake,
    'fortran': _generate_fortran_cmake,
}


def generate_cmake(output_dir: Path, lib_name: str, target_mode,
                   common_files: list[str], precision_files: list[str],
                   language: str = 'fortran',
                   project_root: Path | None = None,
                   ref_sources: list[Path] | None = None):
    """Generate a self-contained CMakeLists.txt in the output directory."""
    pmap = target_mode.prefix_map
    real_pfx = pmap['R'].lower()
    # Pair prefix (real + complex letters: ey, qx, mw) names the target
    # and archive, matching the in-tree LIB_PAIR_PREFIX convention.
    pair_pfx = f"{real_pfx}{pmap['C'].lower()}"
    root = project_root or Path.cwd()

    ctx = _Context(
        output_dir=output_dir,
        project_root=root,
        lib_name=lib_name,
        target_mode=target_mode,
        precision_lib=f'{pair_pfx}{lib_name}',
        common_lib=f'{lib_name}_common',
        common_list='\n    '.join(sorted(common_files)),
        precision_list='\n    '.join(sorted(precision_files)),
        ref_list='\n    '.join(f'"{p}"' for p in (ref_sources or [])),
        # Default path to the vendored Intel MPI headers. ``project_root``
        # is resolved at generation time, so the generated CMakeLists.txt
        # works when built from a fresh out-of-tree output directory.
        impi_default=str((root / 'extern' / 'impi-headers').resolve()),
    )

    cmake = _TEMPLATES.get(language, _generate_fortran_cmake)(ctx)
    (output_dir / 'CMakeLists.txt').write_text(cmake)

    # Ship the shared extended-precision probe alongside the generated
    # CMakeLists.txt. The Fortran template ``include(...)``s it; the C
    # template doesn't need it but the file is cheap to copy and keeps
    # the staging tree self-contained.
    if language != 'c':
        probe = root / 'cmake' / 'DetectExtendedPrecision.cmake'
        if probe.exists():
            shutil.copy2(probe, output_dir / probe.name)
