# eplinalg — install/export machinery and rules
#
# include()'d from the staged top-level CMakeLists.txt (same directory
# scope — variables and targets defined here behave exactly as if the
# content were inline). Staged flat next to CMakeLists.txt by
# ``migrator stage`` (see the cmake-glue copy lists in
# ``codegen/migrator/staging.py``).

# ── Install ──────────────────────────────────────────────────────────
# Each precision library gets its own export set and Config.cmake,
# so consumers can do: find_package(qxblas), find_package(qxlapack), etc.
# The common library is bundled into the same export as its precision library.

# Libraries whose *objects* are MPI-ABI-bound (reference MPI symbols or
# bake mpi.h constants) — their installs pass ``MPI`` so the archive
# filename picks up a ``-${MPI_TAG}`` suffix and OpenMPI/MPICH/Intel-MPI
# variants can coexist in the same install prefix. Per an nm audit of
# the installed archives: only blacs and mumps objects reference MPI;
# pblas/pbblas/scalapack reach MPI exclusively through BLACS (their
# archives are byte-identical across MPI flavors), so they carry no
# flavor tag. (ptscotch is also MPI-ABI-tied and carries -${MPI_TAG},
# but it is plain-installed alongside scotch in the mumps block below —
# where the tag is baked into its OUTPUT_NAME at target creation — not
# through this list.)
set(_MPI_ABI_LIBS blacs mumps)

# Libraries that cannot build without MPI at all (their sources include
# mpi.h or call BLACS) — installs are skipped entirely when MPI is
# absent, independent of whether the resulting archive is ABI-bound.
set(_MPI_REQUIRED_LIBS blacs pblas pbblas scalapack mumps)

# _eplinalg_mpi_install_arg(<lib_name> <out_var>): the ``MPI`` keyword
# fortran_install_library takes for an MPI-ABI-bound library, or "" —
# i.e. the _MPI_ABI_LIBS membership test in the form the install sites
# splice into their argument lists.
function(_eplinalg_mpi_install_arg lib_name out_var)
    set(_arg "")
    if("${lib_name}" IN_LIST _MPI_ABI_LIBS)
        set(_arg "MPI")
    endif()
    set(${out_var} "${_arg}" PARENT_SCOPE)
endfunction()

# _install_target_and_modules(<target> <fortran_install_library args…>):
# every install site pairs fortran_install_library with the module
# install (Fortran .mod files ship whenever the target compiled any).
# ARGN (EXPORT/NAMESPACE/MPI/DEPENDS) is forwarded verbatim.
function(_install_target_and_modules target)
    fortran_install_library(${target} ${ARGN})
    get_target_property(_moddir ${target} Fortran_MODULE_DIRECTORY)
    if(_moddir)
        fortran_install_modules(${target})
    endif()
endfunction()

# _eplinalg_pkg_name(<kind> <lib_name> <out_var>): package name a shared
# archive is installed under — _eplinalg_pkg_name(Std blas V) →
# eplinalgStdBlas, _eplinalg_pkg_name(Common mumps V) →
# eplinalgCommonMumps. The capitalization keeps the bare lib name
# visually intact while satisfying CMake's package-name conventions
# (the leading capital aids readability when grep'ing for
# find_package(eplinalg...) calls).
function(_eplinalg_pkg_name kind lib_name out_var)
    string(SUBSTRING "${lib_name}" 0 1 _first)
    string(SUBSTRING "${lib_name}" 1 -1 _rest)
    string(TOUPPER "${_first}" _first)
    set(${out_var} "eplinalg${kind}${_first}${_rest}" PARENT_SCOPE)
endfunction()

# _eplinalg_common_pkg(<lib_name> <pkg_var> <base_var>): package name
# and archive base for the shared ``<lib_name>_common`` install. For
# libraries whose migrated sources went through the ep_ symbol-
# privatization pass (PRIVATIZED_LIBRARIES, emitted by ``migrator
# stage`` into target_config.cmake — task 44), the commons carry the
# hermetic ep_ engine: they install as ``libep<lib>_common-<tag>.a``
# under package ``eplinalgCommonEp<Lib>`` so they can never be mistaken
# for a pristine Netlib commons. The CMake target itself keeps its
# generic ``<lib>_common`` name (and thus the exported
# ``eplinalg::<lib>_common`` target name) — no pristine commons package
# exists to collide with, since the std stack's pristine engine is
# folded whole into the std archives. <base_var> is set to "" for the
# non-privatized (pristine-named) case.
function(_eplinalg_common_pkg lib_name pkg_var base_var)
    if("${lib_name}" IN_LIST PRIVATIZED_LIBRARIES)
        _eplinalg_pkg_name(CommonEp ${lib_name} _pkg)
        set(${base_var} "ep${lib_name}_common" PARENT_SCOPE)
    else()
        _eplinalg_pkg_name(Common ${lib_name} _pkg)
        set(${base_var} "" PARENT_SCOPE)
    endif()
    set(${pkg_var} "${_pkg}" PARENT_SCOPE)
endfunction()

# _return_if_already_installed(<key>): once-per-configure latch for the
# shared-package installers — several precision libs can trigger the
# same shared install in one configure; only the first wins. A macro,
# so the return() unwinds the CALLING function.
macro(_return_if_already_installed key)
    get_property(_done_once GLOBAL PROPERTY ${key})
    if(_done_once)
        return()
    endif()
    set_property(GLOBAL PROPERTY ${key} TRUE)
endmacro()

# _append_linked_bridge_deps(<target> <out_list>): append whichever
# first-party MPI bridge packages (multifloats_mpi(_f) for m/w,
# quad_mpi(_f) for q/x — each installed as its own Config package in
# the NEEDS_* blocks at the end of this file) <target> actually links.
# A generated Targets file that references eplinalg::<bridge> without
# the matching find_dependency leaves the imported target undefined at
# consumer time. Reading the target's real LINK_LIBRARIES beats
# re-deriving the per-site NEEDS_* guards.
function(_append_linked_bridge_deps target out_list)
    set(_deps ${${out_list}})
    get_target_property(_ll ${target} LINK_LIBRARIES)
    if(_ll)
        foreach(_b multifloats_mpi multifloats_mpi_f quad_mpi quad_mpi_f)
            if(TARGET ${_b} AND "${_b}" IN_LIST _ll)
                list(APPEND _deps ${_b})
            endif()
        endforeach()
    endif()
    set(${out_list} "${_deps}" PARENT_SCOPE)
endfunction()

# install_library_headers(<lib_name>): install any ``*.h`` headers
# under ``${lib_name}/src/`` to ``include/${lib_name}/`` and extend
# every related target's INTERFACE include directories so consumers
# linking against the installed library pick up the include path via
# ``find_package``. Per-library subdirs are kept as a defensive
# convention against header-name clashes across libraries (PBLAS and
# the ScaLAPACK C layer both carry an internal ``pblas.h`` with
# different contents, but the latter's internal headers are never
# installed — no two installed libraries share a header basename).
#
# BLACS is excluded: ``Bdef.h`` and ``Bconfig.h`` are internal
# config headers (no user-facing C API ships with upstream BLACS —
# callers write their own ``extern void Cblacs_*`` declarations).
# Bdef.h additionally defines ``QCOMPLEX`` with field names that
# collide with xblas/blas_enum.h's ``QCOMPLEX`` when both are
# included in the same translation unit. Skipping the install avoids
# the clash without changing any source.
set(_HEADER_INSTALL_SKIP blacs)
function(install_library_headers lib_name)
    if("${lib_name}" IN_LIST _HEADER_INSTALL_SKIP)
        return()
    endif()
    set(_src ${CMAKE_CURRENT_SOURCE_DIR}/${lib_name}/src)
    file(GLOB _hdrs ${_src}/*.h)
    if(NOT _hdrs)
        return()
    endif()
    foreach(_t ${LIB_PAIR_PREFIX}${lib_name} ${lib_name} ${lib_name}_common)
        if(TARGET ${_t})
            target_include_directories(${_t}
                INTERFACE $<INSTALL_INTERFACE:include/${lib_name}>)
        endif()
    endforeach()
    install(DIRECTORY ${_src}/
        DESTINATION include/${lib_name}
        FILES_MATCHING PATTERN "*.h")

    # Multifloats (m/w) prefixed sibling headers (e.g. ``mwpblas.h``)
    # #include "multifloats_bridge.h" for the float64x2 / cmplxDD element
    # types. Ship the bridge next to them so an installed ``mw*`` header
    # resolves for a C or C++ consumer (plain-data types below C++17, the
    # full operator API from C++17 on). (The ``<multifloats.h>`` the bridge
    # pulls in for C and C++17 comes from the separately-installed
    # ``multifloats`` package.) Guarded on the presence of an ``mw*``
    # sibling so the bridge only lands in the mw build's include dirs.
    file(GLOB _mw_siblings ${_src}/mw*.h)
    set(_mf_bridge
        ${CMAKE_CURRENT_SOURCE_DIR}/runtime/multifloats-mpi/multifloats_bridge.h)
    if(_mw_siblings AND EXISTS ${_mf_bridge})
        install(FILES ${_mf_bridge} DESTINATION include/${lib_name})
    endif()
endfunction()

# Install the standard-precision archive ``lib_name`` (e.g. ``blas``,
# ``lapack``) into its own package ``eplinalgStd<LibName>``. The archive
# is byte-identical across per-precision build invocations (vanilla
# Netlib sources, no real-promotion flag, no precision-specific
# defines), so re-installing on top of an existing prefix overwrites
# matching content — which is exactly what consumers want: one
# ``eplinalg::blas`` target shared by ``find_package(qxblas)``,
# ``find_package(eyblas)``, ``find_package(mwblas)``, ... avoiding the
# multi-target redefinition that bundling the std archive in each
# per-precision export used to cause.
function(_install_standard_archive lib_name)
    if(NOT TARGET ${lib_name})
        return()
    endif()
    _eplinalg_pkg_name(Std ${lib_name} _pkg)
    set(_export "${_pkg}Targets")
    _return_if_already_installed(_FC_STD_INSTALLED_${_pkg})

    _eplinalg_mpi_install_arg(${lib_name} _mpi_arg)

    # Walk the std archive's INTERFACE_LINK_LIBRARIES for std-sibling
    # references (e.g. ``lapack`` PUBLIC-links ``blas``) so the
    # generated eplinalgStd<Lib>Config does find_dependency on the other
    # std packages it transitively needs.
    set(_std_deps "")
    get_target_property(_ifl ${lib_name} INTERFACE_LINK_LIBRARIES)
    if(_ifl)
        foreach(_d IN LISTS _ifl)
            if(TARGET "${_d}")
                _eplinalg_pkg_name(Std "${_d}" _dep_pkg)
                if(NOT "${_dep_pkg}" STREQUAL "${_pkg}")
                    list(APPEND _std_deps "${_dep_pkg}")
                endif()
            endif()
        endforeach()
    endif()

    _install_target_and_modules(${lib_name}
        EXPORT ${_export}
        NAMESPACE eplinalg::
        ${_mpi_arg}
        DEPENDS ${_std_deps})
endfunction()

# ── Shared arith-agnostic packages ───────────────────────────────────
# The full 10-arithmetic release is built from three separately-migrated
# trees (kind10→e/y, kind16→q/x, multifloats→m/w) installed into one
# prefix. Every tree ALSO rebuilds the identical arith-agnostic shared
# targets (the ``*_common`` archives, the genuine s/c/d/z solvers, the
# ordering libraries). If each tree bundles those into its OWN typed
# export set, the generated ``*Targets.cmake`` collide at find_package
# time ("Some (but not all) targets in this export set were already
# defined") and the release cannot be find_package'd for all ten
# precisions at once. So — mirroring ``_install_standard_archive``
# for the Netlib archives — each shared target is exported ONCE, in its
# own package, and the precision Configs ``find_dependency`` it. The
# content-driven archive filenames make the three trees emit
# byte-identical ``.a`` files, so the shared package is a genuine
# last-writer-wins no-op on re-install.

# Install ``${lib_name}_common`` into its own eplinalgCommon<Lib> package
# (once per configure). MPI-tagged for the MPI-dependent libraries.
# mumps_common PUBLIC-links the ordering leaves, so its Config
# find_dependency's the ordering package.
function(_install_shared_common lib_name)
    set(_ct "${lib_name}_common")
    if(NOT TARGET ${_ct})
        return()
    endif()
    _eplinalg_common_pkg(${lib_name} _pkg _out_base)
    _return_if_already_installed(_FC_COMMON_INSTALLED_${_pkg})

    set(_base_arg "")
    if(_out_base)
        set(_base_arg OUTPUT_BASE ${_out_base})
    endif()

    _eplinalg_mpi_install_arg(${lib_name} _mpi_arg)
    set(_deps "")
    # No WITH_GENUINE here — see _append_mumps_deps.
    _append_mumps_deps(${lib_name} _deps)

    # C ``_common`` archives built in multifloats mode PUBLIC-link the
    # multifloats_mpi bridge (see add_migrated_c_library's dual-interface
    # block); mumps_common likewise reaches the first-party bridges.
    _append_linked_bridge_deps(${_ct} _deps)

    _install_target_and_modules(${_ct}
        EXPORT ${_pkg}Targets
        NAMESPACE eplinalg::
        ${_mpi_arg}
        ${_base_arg}
        DEPENDS ${_deps})
endfunction()

# Install the sequential MUMPS ordering leaf archives (pord/metis/
# scotch/esmumps) into a single eplinalgOrdering package (once per
# configure). These are pure-C leaf archives whose OUTPUT_NAMEs are
# baked at target creation (``libpord_mumps.a`` …), hence
# KEEP_OUTPUT_NAME: only the cmake package machinery applies, not the
# rename. Being pure C they carry no compiler tag and, with PT-Scotch
# split out (below), no MPI flavor tag either — so
# fortran_install_library takes its untagged path and emits a single
# eplinalgOrderingTargets.cmake plus a Config with no consumer-side
# detection, which is exactly the shape this package needs.
#
# It used to hand-write that export and a two-line Config whose entire
# body was one include() of the Targets file — no CMakeFindDependencyMacro,
# no find_dependency hook. That was harmless only for as long as these
# archives referenced nothing outside the export set; a single new
# transitive dependency would have dangled at consumer time with no
# diagnostic. Going through the shared generator removes the special
# case rather than re-auditing it.
#
# mumps_common and the genuine/typed solvers reach these via
# find_dependency(eplinalgOrdering).
#
# The MPI-ABI-bound ptscotch deliberately lives OUTSIDE this package
# (see _install_ptscotch_package): eplinalgOrdering's single untagged
# Targets file is overwritten by every flavor installed into a shared
# prefix, so its content must be flavor-independent — a seq
# (MUMPS_LIBSEQ_RELEASE) install has no ptscotch and would clobber the
# target out of every real-MPI flavor's package.
function(_install_ordering_package)
    if(NOT TARGET pord AND NOT TARGET scotch AND NOT TARGET metis)
        return()
    endif()
    _return_if_already_installed(_FC_ORDERING_INSTALLED)

    foreach(_t pord metis scotch esmumps)
        if(TARGET ${_t})
            fortran_install_library(${_t}
                EXPORT eplinalgOrderingTargets
                NAMESPACE eplinalg::
                KEEP_OUTPUT_NAME)
        endif()
    endforeach()

    # Public headers, so consumers can call the ordering APIs directly
    # (metis.h already declares the renamed METIS_MUMPS_* entry points;
    # scotch.h declares bare SCOTCH_* — include scotch_rename_mumps.h
    # (or scotch_rename_pt_mumps.h for PT-Scotch) alongside it to bind
    # to the _mumps-suffixed archive symbols). The include/<lib>_mumps
    # dirs mirror the _mumps archive filename tag: these headers must
    # never shadow a system metis.h/scotch.h on a consumer's include
    # path. The matching INSTALL_INTERFACE include dirs are attached at
    # target creation in EplinalgMumps.cmake. ptscotch.h/ptscotchf.h
    # ship with the sequential Scotch headers unconditionally — they are
    # pre-generated, MPI-ABI-independent files, keeping this package's
    # content flavor-independent (a seq install has no ptscotch target
    # yet must not strip the headers out of a shared prefix).
    if(TARGET pord)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/_mumps_pord_include/
            DESTINATION include/pord_mumps
            FILES_MATCHING PATTERN "*.h")
    endif()
    if(TARGET metis)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/_mumps_metis_include/
            DESTINATION include/metis_mumps
            FILES_MATCHING PATTERN "*.h")
    endif()
    if(TARGET scotch)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/_mumps_scotch_include/
            DESTINATION include/scotch_mumps
            FILES_MATCHING PATTERN "*.h")
    endif()
    if(TARGET esmumps)
        # Upstream Scotch installs esmumps's library.h renamed to
        # esmumps.h (the in-tree esmumps.h is an internal INT-typed
        # prototype file); library.h declares esmumps/esmumpsv/
        # esmumps_strat1 in terms of scotch.h's SCOTCH_Num.
        install(FILES ${CMAKE_CURRENT_SOURCE_DIR}/_mumps_scotch_esmumps/library.h
            DESTINATION include/scotch_mumps
            RENAME esmumps.h)
    endif()
endfunction()

# Install the MPI-ABI-bound ptscotch archive into its own
# flavor-tagged eplinalgPtscotch package (once per configure). Unlike
# the sequential ordering leaves it differs per MPI flavor, so it goes
# through fortran_install_library to get the per-tag Targets/deps files
# that let several flavors coexist in one prefix. KEEP_OUTPUT_NAME:
# the archive filename (libptscotch_mumps-<MPI_TAG>.a) was already
# baked at target creation. ptscotch PUBLIC-links scotch — hence the
# eplinalgOrdering transparent dep. Never present in a seq
# (MUMPS_LIBSEQ_RELEASE) build, which forces PT-Scotch off.
function(_install_ptscotch_package)
    if(NOT TARGET ptscotch)
        return()
    endif()
    _return_if_already_installed(_FC_PTSCOTCH_INSTALLED)

    fortran_install_library(ptscotch
        EXPORT eplinalgPtscotchTargets
        NAMESPACE eplinalg::
        MPI KEEP_OUTPUT_NAME
        DEPENDS eplinalgOrdering)
endfunction()

# Install the genuine single+double MUMPS solvers (dzmumps/scmumps +
# their RESCAN umbrellas) into eplinalgGenuineMumps (once per configure).
# They PUBLIC-link the shared mumps_common → find_dependency(eplinalgCommonMumps).
function(_install_genuine_mumps)
    if(NOT TARGET dzmumps AND NOT TARGET scmumps)
        return()
    endif()
    _return_if_already_installed(_FC_GENUINE_INSTALLED)

    foreach(_g dzmumps scmumps)
        if(TARGET ${_g})
            _install_target_and_modules(${_g}
                EXPORT eplinalgGenuineMumpsTargets
                NAMESPACE eplinalg:: MPI
                DEPENDS eplinalgCommonMumps)
        endif()
    endforeach()
    foreach(_gf dzmumps_full scmumps_full)
        if(TARGET ${_gf})
            install(TARGETS ${_gf} EXPORT eplinalgGenuineMumpsTargets)
        endif()
    endforeach()
endfunction()

# _install_shared_packages(<lib_name>): install every arith-agnostic
# package <lib_name> contributes, in dependency order. For all but
# MUMPS that is just <lib>_common; MUMPS adds the ordering leaves and
# the PT-Scotch increment ahead of it (eplinalgCommonMumps'
# find_dependency list names both) and the genuine s/c/d/z solvers
# after it (eplinalgGenuineMumps find_dependency's eplinalgCommonMumps).
#
# The three MUMPS calls used to sit inline in _install_library_pair,
# straddling _install_shared_common — an ordering constraint stated
# nowhere and easy to lose in an edit. They live here, in one function
# whose only job is that ordering, so the generic path has a single
# call and adding a fourth shared MUMPS package is a one-site change.
function(_install_shared_packages lib_name)
    if("${lib_name}" STREQUAL "mumps")
        _install_ordering_package()
        _install_ptscotch_package()
    endif()
    _install_shared_common(${lib_name})
    if("${lib_name}" STREQUAL "mumps")
        _install_genuine_mumps()
    endif()
endfunction()

# _append_mumps_deps(<lib_name> <out_list> [WITH_GENUINE]): append the
# packages a MUMPS Config must find_dependency() beyond the generic set
# — the ordering leaves, and the MPI-tagged PT-Scotch increment when
# this flavor has one. A no-op for every other library, so the generic
# install path calls it unconditionally.
#
# WITH_GENUINE is what keeps the two call sites distinct: the precision
# Configs also name eplinalgGenuineMumps, for consumer convenience —
# the typed archive does not link the genuine solvers. eplinalgCommonMumps
# does not name it, and must not: mumps_common is what the genuine
# solvers link, so listing it there would close a find_dependency cycle.
function(_append_mumps_deps lib_name out_list)
    cmake_parse_arguments(_AMD "WITH_GENUINE" "" "" ${ARGN})
    if(NOT "${lib_name}" STREQUAL "mumps")
        return()
    endif()
    set(_deps ${${out_list}})
    if(TARGET pord OR TARGET scotch OR TARGET metis)
        list(APPEND _deps eplinalgOrdering)
    endif()
    # mumps_common references eplinalg::ptscotch only in real-MPI
    # flavors; the per-tag deps file records it for exactly those.
    if(TARGET ptscotch)
        list(APPEND _deps eplinalgPtscotch)
    endif()
    if(_AMD_WITH_GENUINE AND (TARGET dzmumps OR TARGET scmumps))
        list(APPEND _deps eplinalgGenuineMumps)
    endif()
    set(${out_list} "${_deps}" PARENT_SCOPE)
endfunction()

function(_install_library_pair lib_name)
    set(_precision_target "${LIB_PAIR_PREFIX}${lib_name}")
    set(_common_target "${lib_name}_common")
    set(_export "${_precision_target}Targets")

    if(NOT TARGET ${_precision_target})
        return()
    endif()

    _eplinalg_mpi_install_arg(${lib_name} _install_mpi_arg)
    if("${lib_name}" IN_LIST _MPI_REQUIRED_LIBS)
        # MPI-requiring libs only compile when MPI is available; the
        # target exists but the build never produces an archive file,
        # which would later cause cmake --install to fail with "file
        # INSTALL cannot find ...". Skip install when MPI is missing —
        # the same gate that tests/blacs/pblas/scalapack subdirs apply.
        if(NOT MPI_C_FOUND OR NOT MPI_Fortran_FOUND)
            return()
        endif()
    endif()

    # Install per-library headers and extend the targets' install-time
    # include directories before the export captures them.
    install_library_headers(${lib_name})

    # Install the std archive into its own export FIRST. Required so
    # install(EXPORT ${_export}) below can resolve the precision
    # target's PUBLIC link to ``${lib_name}`` (the std archive) as a
    # cross-export reference ``eplinalg::${lib_name}`` — without this,
    # CMake fails with "target X not in any export set".
    _install_standard_archive(${lib_name})

    # Factor the shared arith-agnostic targets into their own packages
    # BEFORE the precision export is written, so its INTERFACE
    # references (eplinalg::${lib}_common, eplinalg::pord, …) resolve as
    # cross-export references into those standalone packages rather than
    # being bundled into — and colliding across — the typed export sets.
    _install_shared_packages(${lib_name})

    # If the std archive exists, its package is a transparent dep of
    # the precision Config so consumers only need find_package(qxblas)
    # and ``eplinalg::blas`` resolves automatically.
    set(_precision_deps "")
    if(TARGET ${lib_name} AND NOT "${lib_name}" STREQUAL "${_precision_target}")
        _eplinalg_pkg_name(Std ${lib_name} _std_pkg)
        list(APPEND _precision_deps "${_std_pkg}")
    endif()

    # A subset of precision targets (the blacs / scalapack / mumps
    # sections) PUBLIC-link the first-party MPI bridges —
    # multifloats_mpi(_f) for the m/w double-double MPI ops, quad_mpi(_f)
    # for the q/x __float128 ops. Each bridge is installed as its own
    # Config package (see the NEEDS_MULTIFLOATS / NEEDS_QUAD_MPI install
    # blocks below). Whichever bridge the precision target actually links
    # must be a find_dependency of its Config, else the generated typed
    # Targets file carries an ``eplinalg::multifloats_mpi`` (etc.)
    # INTERFACE_LINK_LIBRARIES entry that resolves to an undefined
    # imported target when a consumer links the package. Read the target's
    # real LINK_LIBRARIES (bare target names) rather than re-deriving the
    # per-site NEEDS_* guards.
    _append_linked_bridge_deps(${_precision_target} _precision_deps)

    # The precision archive PUBLIC-links its ``_common`` (factored into
    # eplinalgCommon<Lib>, or eplinalgCommonEp<Lib> for the privatized
    # ep commons), so its Config find_dependency's it.
    if(TARGET ${_common_target})
        _eplinalg_common_pkg(${lib_name} _common_pkg _unused_base)
        list(APPEND _precision_deps ${_common_pkg})
    endif()

    # MUMPS precision archives additionally reach the ordering leaves
    # (${LIB_PAIR_PREFIX}mumps PUBLIC-links ptscotch directly, and
    # mumps_common the rest), and — for consumer convenience — the
    # genuine s/c/d/z solver package.
    _append_mumps_deps(${lib_name} _precision_deps WITH_GENUINE)

    # Install the precision-specific archive. fortran_install_library
    # writes ${_export}'s Config.cmake on this first call, emitting a
    # find_dependency() for each transparent package in _precision_deps.
    _install_target_and_modules(${_precision_target}
        EXPORT ${_export}
        NAMESPACE eplinalg::
        ${_install_mpi_arg}
        DEPENDS ${_precision_deps})

    # The MUMPS typed umbrella (${LIB_PAIR_PREFIX}mumps_full — a RESCAN
    # wrapper over the typed solver + shared mumps_common) is
    # precision-specific, so it stays in the typed export. The shared C
    # runtime (mumps_common), the ordering leaves and the genuine solvers
    # were already factored into their standalone packages above.
    if("${lib_name}" STREQUAL "mumps" AND TARGET ${LIB_PAIR_PREFIX}mumps_full)
        install(TARGETS ${LIB_PAIR_PREFIX}mumps_full EXPORT ${_export})
    endif()
endfunction()

if(NOT BASELINE_BUILD)
    foreach(_lib ${STAGED_LIBRARIES})
        _install_library_pair(${_lib})
    endforeach()
endif()

# MUMPS additionally ships C-API entry-point headers in three layers:
#
#   1. ``_mumps_upstream_include/*.h`` — upstream's dmumps_c.h,
#      zmumps_c.h, dmumps_struc.h, mumps_compat.h and the plain-
#      ``double`` mumps_c_types.h (extended, not overwritten, below).
#   2. ``tests/mumps/c/include/mumps_int_def.h`` — fixed 32-bit
#      MUMPS_INT stub (upstream's is generated from a .in template).
#   3. ``tests/mumps/target_${TARGET_NAME}/c/include/*.h`` — the
#      standalone wrappers ``qmumps_c.h`` / ``xmumps_c.h`` (each carries
#      its own widened widths inline; a consumer ``#include <qmumps_c.h>``
#      needs only layers 1-2 for mumps_compat.h / mumps_int_def.h) plus
#      ``mumps_c_types_extended.h`` — the bridge-only force-include that
#      #includes the upstream mumps_c_types.h from layer 1 and overrides
#      its ``double`` widths. The extended header is shipped for
#      completeness/rebuilds; consumers of the wrappers do not include it.
if(NOT BASELINE_BUILD AND TARGET ${LIB_PAIR_PREFIX}mumps)
    if(IS_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/_mumps_upstream_include)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/_mumps_upstream_include/
            DESTINATION include/mumps
            FILES_MATCHING PATTERN "*.h")
    endif()
    if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tests/mumps/c/include/mumps_int_def.h)
        install(FILES ${CMAKE_CURRENT_SOURCE_DIR}/tests/mumps/c/include/mumps_int_def.h
            DESTINATION include/mumps)
    endif()
    if(IS_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests/mumps/target_${TARGET_NAME}/c/include)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests/mumps/target_${TARGET_NAME}/c/include/
            DESTINATION include/mumps
            FILES_MATCHING PATTERN "*.h")
    endif()
endif()

if(NEEDS_MULTIFLOATS)
    # The double-double *Fortran* module ``multifloatsf`` (module name
    # ``multifloats``, symbols ``__multifloats_MOD_*``) is a genuine link
    # dependency of every m/w Fortran archive: those archives leave the
    # module procedures as *undefined* references (we link it BUILD_INTERFACE
    # so they compile against its .mod, but the symbols are NOT baked in the
    # way the header-only C++ core is). A find_package consumer therefore has
    # to link libmultifloatsf itself, so it must be installed as its own
    # package. The FetchContent'd multifloats sub-build gates its own install
    # off (MULTIFLOATSF_INSTALL_PRECOMPILED_MOD, and it is EXCLUDE_FROM_ALL),
    # so we install the target from here. Non-MPI, clean interface (PRIVATE
    # includes only), so no DEPENDS / MPI tag. Built on demand as a link
    # dependency of the m/w targets (which ARE in ALL), so the archive exists
    # by install time despite EXCLUDE_FROM_ALL.
    # The C++ double-double *core* ``multifloats`` (extern "C" adddd / cadddd /
    # sindd / csqrtdd … from multifloats_math.cc) is a genuine link dependency:
    # the Fortran module procedures in libmultifloatsf call straight into these
    # C-ABI functions, and they are NOT baked into any m/w archive (only
    # header-instantiated template ops are). The FetchContent'd sub-build already
    # installs it as package ``multifloats`` under namespace ``multifloats::``
    # (add_subdirectory EXCLUDE_FROM_ALL excludes it from the default *build*
    # target, but the sub-build's install() rules still run), so we do NOT
    # re-install it here — doing so would place ``multifloats`` in a second
    # export set and break install(EXPORT multifloatsfTargets), which requires
    # its dependency to live in exactly one. We only wire multifloatsf's Config
    # to find it (below).

    # When the C++ core came from the binary release, the sub-build that used
    # to self-install it is gone — so WE install it into our prefix, otherwise
    # downstream find_package(multifloats) (emitted as find_dependency by
    # multifloatsfConfig below) finds nothing. Install ONLY the portable
    # non-LTO core and a nolto-only Config (omit the lto-* target files) so
    # every consumer resolves multifloats::multifloats to the COMDAT-foldable
    # libmultifloats-nolto.a regardless of its compiler — matching how we
    # linked it here. DESTINATION is the literal ``lib`` the release's own
    # Targets file hardcodes for _IMPORT_PREFIX (not CMAKE_INSTALL_LIBDIR),
    # and ``lib/cmake`` is always on CMake's find_package search path.
    if(MULTIFLOATS_BINARY_PREFIX)
        install(FILES "${MULTIFLOATS_BINARY_PREFIX}/lib/libmultifloats-nolto.a"
            DESTINATION lib)
        install(DIRECTORY "${MULTIFLOATS_BINARY_PREFIX}/include/"
            DESTINATION include)
        install(FILES
            "${MULTIFLOATS_BINARY_PREFIX}/lib/cmake/multifloats/multifloatsConfig.cmake"
            "${MULTIFLOATS_BINARY_PREFIX}/lib/cmake/multifloats/multifloatsConfigVersion.cmake"
            "${MULTIFLOATS_BINARY_PREFIX}/lib/cmake/multifloats/multifloatsTargets-nolto.cmake"
            "${MULTIFLOATS_BINARY_PREFIX}/lib/cmake/multifloats/multifloatsTargets-nolto-release.cmake"
            DESTINATION lib/cmake/multifloats)
    endif()

    if(TARGET multifloatsf)
        # multifloatsf's exported interface references multifloats::multifloats
        # (PUBLIC-linked C++ core), so emit find_dependency(multifloats) into its
        # Config — otherwise find_package(multifloatsf) fails with "imported
        # targets referenced, but missing: multifloats::multifloats".
        _install_target_and_modules(multifloatsf EXPORT multifloatsfTargets NAMESPACE eplinalg:: DEPENDS multifloats)
    endif()

    # multifloats_mpi's C objects register the custom MPI ops and are
    # MPI-ABI-bound → flavor tag. multifloats_mpi_f is a single Fortran
    # binding shim with no MPI references of its own → compiler tag
    # only (auto-detected); it PUBLIC-links multifloats_mpi, so its
    # Targets file references eplinalg::multifloats_mpi — emit the
    # matching find_dependency into its Config so a consumer that loads
    # only multifloats_mpi_f still resolves the base bridge.
    if(TARGET multifloats_mpi)
        _install_target_and_modules(multifloats_mpi EXPORT multifloats_mpiTargets NAMESPACE eplinalg:: MPI)
    endif()
    if(TARGET multifloats_mpi_f)
        _install_target_and_modules(multifloats_mpi_f EXPORT multifloats_mpi_fTargets NAMESPACE eplinalg:: DEPENDS multifloats_mpi)
    endif()
endif()

if(NEEDS_QUAD_MPI)
    # quad_mpi's C objects register the custom MPI ops and are
    # MPI-ABI-bound → flavor tag. quad_mpi_f is a single Fortran binding
    # shim with no MPI references of its own → compiler tag only
    # (auto-detected); it PUBLIC-links quad_mpi, so its Targets file
    # references eplinalg::quad_mpi — emit find_dependency(quad_mpi)
    # into its Config so loading only quad_mpi_f still resolves the
    # base bridge.
    if(TARGET quad_mpi)
        _install_target_and_modules(quad_mpi EXPORT quad_mpiTargets NAMESPACE eplinalg:: MPI)
    endif()
    if(TARGET quad_mpi_f)
        _install_target_and_modules(quad_mpi_f EXPORT quad_mpi_fTargets NAMESPACE eplinalg:: DEPENDS quad_mpi)
    endif()
endif()
