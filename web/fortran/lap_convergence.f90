! Laplace convergence example of examples/run_figure2_w16_generic.m: meshes p x p, relative L2 error of u
! at the 40 targets on the circle of tube centres.
! Usage: lap_convergence [pmax]   meshes p x p, p = 2..pmax (default 8)
!        lap_convergence mp np    the mesh mp x np only
! One row per mesh: mp x np, N, GMRES iterations and relative residual, relative L2 error,
! times of the near/self weights, GMRES and evaluation.
#ifdef __GFORTRAN__
#define ARGK 8
#else
#define ARGK 4
#endif

program lap_convergence
  use lap_demo_mod, only: setup_tables, run_case
  implicit none
  integer(8) :: p,mp,np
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
  print '(a)','mp x np        N  its    relres     relL2   t_near  t_solve   t_eval'
  if (np>0) then
    call run_case(mp,np)
  else
    do p=2,mp
      call run_case(p,p)
    enddo
  endif
end program lap_convergence
