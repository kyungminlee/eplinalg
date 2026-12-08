! Error-path coverage for the migrated ZMUMPS: each bad input is handed
! to the solver itself and INFOG(1) is checked against the code MUMPS
! 5.9.2 returns for it (unchanged from 5.9.1).
!
!   N < 1                          -16
!   NNZ < 1                         -2
!   IRN shorter than NNZ           -22
!   IRN(1) / JCN(1) out of range    +1   (warning: the entry is ignored
!                                         and the solve goes on)
!
! One instance is reused throughout: JOB=-1 once, then one JOB=6 per
! case with a single field made invalid and restored afterwards, and a
! final valid JOB=6 that must still succeed after all the rejections.
! (MUMPS 5.8.2 crashed on these inputs; see doc/upstream-bugs/mumps.md.)

program test_zmumps_errors
    use prec_kinds,            only: ep
    use prec_report,           only: report_init, report_case, &
                                     report_finalize, report_check_status
    use test_data_mumps,       only: gen_dense_problem_z, dense_to_triplet_z
    use target_mumps,          only: target_name, zmumps_struc, target_xmumps, &
                                     q2t_c
    use mpi
    implicit none

    integer            :: ierr, nz, saved_n
    integer(8)         :: saved_nnz
    integer            :: saved_irn1, saved_jcn1
    integer, parameter :: n = 4
    complex(ep), allocatable :: A(:,:), x_true(:), b(:)
    integer,  allocatable :: irn(:), jcn(:)
    complex(ep), allocatable :: A_trip(:)
    type(zmumps_struc) :: id
    integer, pointer :: full_irn(:)

    call MPI_INIT(ierr)
    call report_init('test_zmumps_errors', target_name)

    call gen_dense_problem_z(n, A, x_true, b, seed = 7919)
    call dense_to_triplet_z(A, irn, jcn, A_trip, nz)

    id%COMM = MPI_COMM_WORLD
    id%PAR  = 1
    id%SYM  = 0
    id%JOB  = -1
    call target_xmumps(id)
    if (id%INFOG(1) < 0) then
        write(*, '(a,i0)') 'JOB=-1 failed, INFOG(1)=', id%INFOG(1)
        error stop 1
    end if
    id%ICNTL(1:3) = -1
    id%ICNTL(4)   = 0

    id%N    = n
    id%NNZ  = int(nz, kind=8)
    allocate(id%IRN(nz));  id%IRN = irn
    allocate(id%JCN(nz));  id%JCN = jcn
    allocate(id%A(nz));    id%A   = q2t_c(A_trip)
    allocate(id%RHS(n))

    saved_n    = id%N
    saved_nnz  = id%NNZ
    saved_irn1 = id%IRN(1)
    saved_jcn1 = id%JCN(1)

    id%N = -1
    call solve_expect('bad_n_neg',  -16)
    id%N = 0
    call solve_expect('bad_n_zero', -16)
    id%N = saved_n

    id%NNZ = -3_8
    call solve_expect('bad_nnz_neg',  -2)
    id%NNZ = 0_8
    call solve_expect('bad_nnz_zero', -2)
    id%NNZ = saved_nnz

    id%IRN(1) = saved_n + 5
    call solve_expect('bad_irn_high', 1)
    id%IRN(1) = 0
    call solve_expect('bad_irn_zero', 1)
    id%IRN(1) = saved_irn1

    id%JCN(1) = saved_n + 3
    call solve_expect('bad_jcn_high', 1)
    id%JCN(1) = 0
    call solve_expect('bad_jcn_zero', 1)
    id%JCN(1) = saved_jcn1

    ! IRN one entry shorter than NNZ says.
    full_irn => id%IRN
    nullify(id%IRN)
    allocate(id%IRN(nz - 1));  id%IRN = full_irn(1:nz-1)
    call solve_expect('size_mismatch_irn', -22)
    deallocate(id%IRN)
    id%IRN => full_irn
    nullify(full_irn)

    call solve_expect('valid_ok', 0)

    deallocate(id%IRN, id%JCN, id%A, id%RHS)
    nullify(id%IRN, id%JCN, id%A, id%RHS)
    id%JOB = -2
    call target_xmumps(id)

    deallocate(A, x_true, b, irn, jcn, A_trip)

    call report_finalize()
    call MPI_FINALIZE(ierr)
    call report_check_status()

contains

    ! One JOB=6 on the instance as it stands; INFOG(1) must equal want.
    subroutine solve_expect(label, want)
        character(len=*), intent(in) :: label
        integer, intent(in) :: want
        integer :: got
        real(ep) :: err, tol
        id%RHS = q2t_c(b)
        id%JOB = 6
        call target_xmumps(id)
        got = id%INFOG(1)
        ! Encode pass/fail into the report's err vs tol comparison so the
        ! existing prec_report machinery flags failures uniformly.
        if (got == want) then
            err = 0.0_ep
        else
            err = 1.0_ep
        end if
        tol = 0.5_ep
        call report_case(label, err, tol)
        if (got /= want) then
            write(*, '(a,a,a,i0,a,i0,a,i0)') 'solve_expect(', label, &
                '): INFOG(1) = ', got, ' want ', want, &
                ', INFOG(2) = ', id%INFOG(2)
        end if
    end subroutine solve_expect

end program test_zmumps_errors
