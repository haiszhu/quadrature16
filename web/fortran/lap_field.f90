! Field evaluation example: the Laplace solve of lap_convergence, then u = D mu at the interior targets of
! examples/run_figure2_w16.m (21^3 grid, points inside the torus), with the exact solution at each point.
! Output lines (besides the '# ' progress lines):
!   G m mp np                           number of points, mesh
!   P x y z u u_exact                   one per point
!   R N its relres m max_err t_near t_solve t_eval
! Usage: lap_field [mp np]   (default 4 8)
#ifdef __GFORTRAN__
#define ARGK 8
#else
#define ARGK 4
#endif

program lap_field
  use lap_demo_mod, only: setup_tables, solve_dirichlet, interior_targets, evaluate, u_exact, mu, N
  implicit none
  integer(8) :: mp,np,k,m,iters,c0,c1,rate
  real(8), allocatable :: targs(:,:),u(:)
  real(8) :: relres,t_near,t_solve,t_eval,max_err,uex
  character(len=32) :: arg

  mp=4; np=8
  if (command_argument_count()>=2) then
    call get_command_argument(int(1,ARGK),arg)
    read(arg,*) mp
    call get_command_argument(int(2,ARGK),arg)
    read(arg,*) np
  endif

  call setup_tables()
  call solve_dirichlet(mp,np,iters,relres,t_near,t_solve)
  call interior_targets(targs,m)
  allocate(u(m))
  print '(a,i0,a)','# interior evaluation at ',m,' targets'
  call system_clock(c0,rate)
  call evaluate(mu,targs,m,u)
  call system_clock(c1)
  t_eval=real(c1-c0,8)/real(rate,8)

  print '(a,3(1x,i0))','G',m,mp,np
  max_err=0.0d0
  do k=1,m
    uex=u_exact(targs(:,k))
    max_err=max(max_err,abs(u(k)-uex))
    print '(a,3(1x,f8.4),2(1x,es24.16))','P',targs(:,k),u(k),uex
  enddo
  print '(a,1x,i0,1x,i0,1x,es10.3,1x,i0,1x,es10.3,3(1x,f9.3))','R',N,iters,relres,m, &
      max_err,t_near,t_solve,t_eval
end program lap_field
