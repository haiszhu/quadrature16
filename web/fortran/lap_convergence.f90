! Laplace convergence example of examples/run_figure2_w16.m: error on the 21^3 interior grid.
! Meshes k x 2k (np = 2 mp).
! Usage: lap_convergence [mpmax]   meshes k x 2k, k = 2..mpmax (default 8)
!        lap_convergence mp np     the mesh mp x np only
! One row per mesh: mp x np, N, GMRES iterations and relative residual, number of targets,
! max and relative interior error, times of the near/self weights, GMRES and evaluation.
#ifdef __GFORTRAN__
#define ARGK 8
#else
#define ARGK 4
#endif

program lap_convergence
  use lap_demo_mod, only: setup_tables, run_case
  implicit none
  integer(8) :: k,mp,np
  character(len=32) :: arg
  mp=8; np=0
  if (command_argument_count()>=1) then
    call get_command_argument(int(1,ARGK),arg)
    read(arg,*) mp
  endif
  if (command_argument_count()>=2) then
    call get_command_argument(int(2,ARGK),arg)
    read(arg,*) np
  endif
  call setup_tables()
  print '(a)','mp x np        N  its    relres  targs    max err    rel err   t_near  t_solve   t_eval'
  if (np>0) then
    call run_case(mp,np)
  else
    do k=2,mp
      call run_case(k,2*k)
    enddo
  endif
end program lap_convergence
