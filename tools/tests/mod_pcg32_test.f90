!> Unit tests for mod_pcg32 and mod_pcg32_rng jump-ahead functionality
module mod_pcg32_test
  use fruit
  use iso_c_binding, only: c_int64_t
  use mod_pcg32, only: pcg_state_setseq_64, pcg32_srandom_r, &
                       pcg32_random_double_r, pcg32_jumpahead
  use mod_pcg32_rng, only: pcg32_rng
  implicit none
  private
  public :: run_fruit_pcg32

contains

  subroutine run_fruit_pcg32()
    implicit none
    write(*,'(/A)') "  ... setting-up: pcg32"
    write(*,'(/A)') "  ... running: pcg32"
    call run_test_case(test_pcg32_jumpahead_forward, 'test_pcg32_jumpahead_forward')
    call run_test_case(test_pcg32_jumpahead_roundtrip, 'test_pcg32_jumpahead_roundtrip')
    call run_test_case(test_pcg32_rng_multidim_jump_ahead, 'test_pcg32_rng_multidim_jump_ahead')
    call run_test_case(test_pcg32_rng_mpi_superblock_pattern, 'test_pcg32_rng_mpi_superblock_pattern')
    call run_test_case(test_pcg32_rng_init_errors, 'test_pcg32_rng_init_errors')
    write(*,'(/A)') "  ... tearing-down: pcg32"
  end subroutine run_fruit_pcg32

  !> Verify low-level pcg32_jumpahead(rng, n) matches n sequential forward draws
  subroutine test_pcg32_jumpahead_forward()
    implicit none
    type(pcg_state_setseq_64) :: rng_step, rng_jump
    integer, parameter :: steps(4) = [0, 1, 7, 1000]
    integer :: k, i, n
    real*8 :: v1, v2

    do k = 1, size(steps)
      n = steps(k)
      call pcg32_srandom_r(rng_step, 42_c_int64_t, 54_c_int64_t)
      call pcg32_srandom_r(rng_jump, 42_c_int64_t, 54_c_int64_t)

      do i = 1, n
        v1 = pcg32_random_double_r(rng_step)
      end do
      call pcg32_jumpahead(rng_jump, n)

      call assert_true(rng_step%state == rng_jump%state, &
        'pcg32_jumpahead state must match sequential draws')
      call assert_true(rng_step%inc == rng_jump%inc, &
        'pcg32_jumpahead inc must remain unchanged')

      do i = 1, 5
        v1 = pcg32_random_double_r(rng_step)
        v2 = pcg32_random_double_r(rng_jump)
        call assert_equals(v1, v2, 0.d0, 'subsequent draws must match exactly')
      end do
    end do
  end subroutine test_pcg32_jumpahead_forward

  !> Verify forward then backward jumpahead restores exact state (32-bit and 64-bit overloads)
  subroutine test_pcg32_jumpahead_roundtrip()
    implicit none
    type(pcg_state_setseq_64) :: rng_ref, rng_test
    real*8 :: v1, v2

    call pcg32_srandom_r(rng_ref, 12345_c_int64_t, 7_c_int64_t)
    call pcg32_srandom_r(rng_test, 12345_c_int64_t, 7_c_int64_t)

    call pcg32_jumpahead(rng_test, 250)
    call pcg32_jumpahead(rng_test, -250)
    call assert_true(rng_ref%state == rng_test%state, &
      '32-bit forward then backward jumpahead must restore state')

    call pcg32_jumpahead(rng_test, 5000000000_c_int64_t)
    call pcg32_jumpahead(rng_test, -5000000000_c_int64_t)
    call assert_true(rng_ref%state == rng_test%state, &
      '64-bit forward then backward jumpahead must restore state')

    v1 = pcg32_random_double_r(rng_ref)
    v2 = pcg32_random_double_r(rng_test)
    call assert_equals(v1, v2, 0.d0, 'roundtrip draw must match')
  end subroutine test_pcg32_jumpahead_roundtrip

  !> Verify pcg32_rng%jump_ahead(delta) skips delta n_dims-vector draws (not delta scalars)
  subroutine test_pcg32_rng_multidim_jump_ahead()
    implicit none
    integer, parameter :: n_dims = 8
    integer, parameter :: steps(4) = [0, 1, 5, 100]
    type(pcg32_rng) :: rng_seq, rng_jump
    real*8 :: v_seq(n_dims), v_jump(n_dims)
    integer :: k, i, n, ifail

    do k = 1, size(steps)
      n = steps(k)
      rng_seq = pcg32_rng()
      rng_jump = pcg32_rng()
      call rng_seq%initialize(n_dims, 98765, 1, 1, ifail)
      call assert_equals(0, ifail, 'initialize rng_seq must succeed')
      call rng_jump%initialize(n_dims, 98765, 1, 1, ifail)
      call assert_equals(0, ifail, 'initialize rng_jump must succeed')

      do i = 1, n
        call rng_seq%next(v_seq)
      end do
      call rng_jump%jump_ahead(n)

      do i = 1, 4
        call rng_seq%next(v_seq)
        call rng_jump%next(v_jump)
        call assert_equals(v_seq, v_jump, n_dims, 0.d0, &
          'pcg32_rng%jump_ahead(n) must skip exactly n vector calls of size n_dims')
      end do
    end do
  end subroutine test_pcg32_rng_multidim_jump_ahead

  !> Reproduce exact MPI superblock pattern used in mod_initialiser_functions.f90:713
  !! and mod_import_experimental_dist.f90:222 across 4 ranks and 3 variable-size blocks.
  !! Verifies 0% stream overlap across ranks/iterations and exact single-rank equivalence.
  subroutine test_pcg32_rng_mpi_superblock_pattern()
    implicit none
    integer, parameter :: n_dims = 8
    integer, parameter :: n_mpi = 4
    integer, parameter :: n_iters = 3
    integer, parameter :: blocksizes(n_iters) = [100, 64, 37]
    integer, parameter :: seed = 13579
    type(pcg32_rng) :: rng_ref
    type(pcg32_rng) :: rng_rank(0:n_mpi-1)
    real*8, allocatable :: ref_block(:,:), rank_block(:,:)
    integer :: it, my_id, i, bsize, prev_bsize, ifail, n_mismatches

    call rng_ref%initialize(n_dims, seed, 1, 1, ifail)
    call assert_equals(0, ifail, 'initialize rng_ref must succeed')
    do my_id = 0, n_mpi - 1
      call rng_rank(my_id)%initialize(n_dims, seed, 1, 1, ifail)
      call assert_equals(0, ifail, 'initialize rng_rank must succeed')
    end do

    prev_bsize = 0
    n_mismatches = 0
    do it = 1, n_iters
      bsize = blocksizes(it)
      allocate(ref_block(n_dims, bsize), rank_block(n_dims, bsize))
      do my_id = 0, n_mpi - 1
        ! Sequential reference for this rank's slice of the superblock
        do i = 1, bsize
          call rng_ref%next(ref_block(:, i))
        end do
        ! Exact jump_ahead formula from mod_initialiser_functions.f90:713,1121
        call rng_rank(my_id)%jump_ahead((n_mpi - my_id - 1)*prev_bsize + my_id*bsize)
        do i = 1, bsize
          call rng_rank(my_id)%next(rank_block(:, i))
        end do
        n_mismatches = n_mismatches + count(abs(ref_block - rank_block) .gt. 0.d0)
      end do
      deallocate(ref_block, rank_block)
      prev_bsize = bsize
    end do

    call assert_equals(0, n_mismatches, &
      'MPI superblock pcg32_rng streams must match sequential reference with zero overlap')
  end subroutine test_pcg32_rng_mpi_superblock_pattern

  !> Verify error codes returned by initialize_pcg32_rng
  subroutine test_pcg32_rng_init_errors()
    implicit none
    type(pcg32_rng) :: rng
    integer :: ifail

    call rng%initialize(0, 42, 1, 1, ifail)
    call assert_equals(1, ifail, 'n_dims <= 0 must return ifail = 1')

    call rng%initialize(8, 0, 1, 1, ifail)
    call assert_equals(2, ifail, 'seed == 0 must return ifail = 2')
  end subroutine test_pcg32_rng_init_errors

end module mod_pcg32_test
