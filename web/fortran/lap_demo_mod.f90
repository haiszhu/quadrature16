! Shared part of the web examples (lap_convergence, lap_field): the Laplace problem of
! examples/run_figure2_w16.m without MATLAB.
! Torus a=2, b=1 (orig=-16), mp x np GL16 panels. Interior Dirichlet data u = 1/|x-r1| - 1/|x-r2|,
! r1, r2 at distance src_radius from the axis in the plane z = 0 (the example's angles).
! (I + AD) mu = 2 g by GMRES (matrix-free, far field by direct summation); u = D mu at off-surface targets.
!   AD: near/self rows from quadSD_w16 (onsurface_comp=1), far rows -2*Lap3dDLPmat.
!   u : near rows 0.5*WD (onsurface_comp=0, i.e. -Lap3dDLPmat_w16), far rows -Lap3dDLPmat.
! Geometry of a panel: Legendre interpolant X_h of the GL16 node positions; C_Xi, C_Xij are the
! derivatives of X_h and C_X_fit is X_h with a_00 = 0 (in place of compute_geometry_fit).

module lap_demo_mod
  use surfquadr, only: compute_gauss_legendre, compute_legendre_values
  use, intrinsic :: iso_c_binding, only: c_bool
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  real(8), parameter :: pi=3.14159265358979323846d0, a_tor=2.0d0, b_tor=1.0d0, orig=-16.0d0
  integer(8), parameter :: n16=256

  ! GL16 tables
  real(8) :: g16(16),w16(16),Vt(16,16),Vinv(16,16),Dm(16,16)
  ! Surface: nodes, unit normals, weights; panel geometry
  integer(8) :: mp,np,npan,N
  real(8), allocatable :: sx(:,:),snx(:,:),sw(:),center(:,:)
  real(8), allocatable :: C_X(:,:,:,:),C_Xi(:,:,:,:,:),C_Xij(:,:,:,:,:),C_X_fit(:,:,:,:)
  ! Near/self correction of AD: panel k owns rows near_idx(ptr(k):ptr(k+1)-1) and the weight block
  ! nearW(:,ptr(k):ptr(k+1)-1), one column of 256 weights per row.
  integer(8), allocatable :: near_ptr(:),near_idx(:)
  real(8), allocatable :: nearW(:,:)
  ! Density of the last solve_dirichlet
  real(8), allocatable :: mu(:)
  ! Distance of the two point sources of u_exact from the torus axis, as in examples/run_figure2_w16.m
  ! (1 from the outer equator).
  real(8) :: src_radius=4.0d0

contains

  subroutine setup_tables()
    integer(8) :: i,k,j
    call compute_gauss_legendre(16_8,g16,w16)
    call compute_legendre_values(15_8,g16,p=Vt)
    do i=1,16
      do k=1,16
        Vinv(k,i)=(real(k-1,8)+0.5d0)*w16(i)*Vt(i,k)    ! V^-1 = diag(m+1/2) V^T diag(w)
      enddo
    enddo
    Dm=0.0d0                                          ! d/dz P_n = sum_m Dm(m+1,n+1) P_m
    do k=1,15
      do j=k-1,0,-2
        Dm(j+1,k+1)=real(2*j+1,8)
      enddo
    enddo
  end subroutine setup_tables

  pure function torus_x(theta,phi) result(x)
    real(8), intent(in) :: theta,phi
    real(8) :: x(3)
    x=[(a_tor+b_tor*cos(theta))*cos(phi),(a_tor+b_tor*cos(theta))*sin(phi),b_tor*sin(theta)]
  end function torus_x

  pure function cross(p,q) result(r)
    real(8), intent(in) :: p(3),q(3)
    real(8) :: r(3)
    r=[p(2)*q(3)-p(3)*q(2),p(3)*q(1)-p(1)*q(3),p(1)*q(2)-p(2)*q(1)]
  end function cross

  pure function u_exact(x) result(u)
    real(8), intent(in) :: x(3)
    real(8) :: u,alpha,r1(3),r2(3)
    alpha=46.0d0*pi/180.0d0
    r1=src_radius*[cos(alpha),sin(alpha),0.0d0]
    r2=src_radius*[-sin(alpha),cos(alpha),0.0d0]
    u=1.0d0/norm2(x-r1)-1.0d0/norm2(x-r2)
  end function u_exact

  subroutine build_surface()
    ! Panel k=i+mp*(j-1): theta=(u+orig-1+2i)*pi/mp (u fastest), phi=(v+orig-1+2j)*pi/np.
    integer(8) :: i,j,k,iu,jv,node,c,c0
    real(8) :: F(16,16),A(16,16),E(16,16),Xu(3,n16),Xv(3,n16),nrm(3)
    npan=mp*np
    N=n16*npan
    if (allocated(sx)) deallocate(sx,snx,sw,center,C_X,C_Xi,C_Xij,C_X_fit)
    allocate(sx(3,N),snx(3,N),sw(N),center(3,npan))
    allocate(C_X(16,16,3,npan),C_Xi(16,16,3,2,npan),C_Xij(16,16,3,3,npan),C_X_fit(16,16,3,npan))
    do j=1,np
      do i=1,mp
        k=i+mp*(j-1)
        c0=n16*(k-1)
        do jv=1,16
          do iu=1,16
            node=c0+iu+16*(jv-1)
            sx(:,node)=torus_x((g16(iu)+orig-1.0d0+2.0d0*i)*pi/mp,(g16(jv)+orig-1.0d0+2.0d0*j)*pi/np)
          enddo
        enddo
        do c=1,3
          center(c,k)=sum(sx(c,c0+1:c0+n16))/real(n16,8)
        enddo
        do c=1,3
          F=reshape(sx(c,c0+1:c0+n16)-center(c,k),[16,16])
          C_X(:,:,c,k)=matmul(Vinv,matmul(F,transpose(Vinv)))
          A=C_X(:,:,c,k)
          A(1,1)=0.0d0
          C_X_fit(:,:,c,k)=A
          C_Xi(:,:,c,1,k)=matmul(Dm,A)
          C_Xi(:,:,c,2,k)=matmul(A,transpose(Dm))
          C_Xij(:,:,c,1,k)=matmul(Dm,matmul(Dm,A))
          C_Xij(:,:,c,2,k)=matmul(Dm,matmul(A,transpose(Dm)))
          C_Xij(:,:,c,3,k)=matmul(matmul(A,transpose(Dm)),transpose(Dm))
          E=matmul(Vt,matmul(C_Xi(:,:,c,1,k),transpose(Vt)))
          Xu(c,:)=reshape(E,[n16])
          E=matmul(Vt,matmul(C_Xi(:,:,c,2,k),transpose(Vt)))
          Xv(c,:)=reshape(E,[n16])
        enddo
        do jv=1,16
          do iu=1,16
            node=iu+16*(jv-1)
            nrm=cross(Xv(:,node),Xu(:,node))           ! outward
            sw(c0+node)=norm2(nrm)*w16(iu)*w16(jv)
            snx(:,c0+node)=nrm/norm2(nrm)
          enddo
        enddo
      enddo
    enddo
  end subroutine build_surface

  subroutine select_near(k,m,tx,inside)
    ! prepare_quadSD_targets_w16: inside(i) = target i is near/self for panel k.
    integer(8), intent(in) :: k,m
    real(8), intent(in) :: tx(3,m)
    logical(c_bool), intent(out) :: inside(m)
    logical(c_bool), allocatable :: outside(:)
    real(8), allocatable :: txc(:,:),xyz(:,:)
    real(8) :: sxc(3,n16),xc(3),rt0(3),rp0(3),e1(3),e2(3),e3(3),r(3),d16,d128,lambda1
    integer(8) :: i
    external :: prepare_quadSD_targets_w16
    allocate(outside(m),txc(3,m),xyz(3,m))
    do i=1,m
      txc(:,i)=tx(:,i)-center(:,k)
    enddo
    do i=1,n16
      sxc(:,i)=sx(:,n16*(k-1)+i)-center(:,k)
    enddo
    inside=.false._c_bool; outside=.false._c_bool
    call prepare_quadSD_targets_w16(m,txc,n16,sxc,C_X(:,:,:,k),C_Xi(:,:,:,:,k),[0.0d0,0.0d0],[1.0d0,1.0d0], &
        inside,outside,xc,rt0,rp0,e1,e2,e3,r,xyz,d16,d128,lambda1)
  end subroutine select_near

  subroutine panel_dlp(k,m,tx,tnx,onsurface,target_idx,t0_in,h_in,WD,nbad)
    ! quadSD_w16, DLP only: WD(m,256) for the m targets tx of panel k. t0_in, h_in: known parameter point and
    ! height of each target (NaN: quadSD_w16 projects the target).
    integer(8), intent(in) :: k,m,onsurface,target_idx(m)
    real(8), intent(in) :: tx(3,m),tnx(3,m),t0_in(2,m),h_in(m)
    real(8), intent(out) :: WD(m,n16)
    integer(8), intent(out) :: nbad
    real(8) :: t0(2,m),h(m),tau0(2,m),WS_d(1,1),WSn_d(1,1,1),WDn_d(1,1,1,1),work(1),xb(3,1),tcen(2),tsca(2),nan
    real(8), allocatable :: cxb(:,:,:,:),cxpb(:,:,:,:,:),cxppb(:,:,:,:,:)
    integer(8) :: cols(n16),other(m),if_h0(m),ier(m),i,c0
    integer(8), allocatable :: cols_typeb(:,:)
    external :: quadSD_w16
    allocate(cxb(16,16,3,2),cxpb(16,16,3,2,2),cxppb(16,16,3,3,2),cols_typeb(2304,2))
    cxb=0.0d0; cxpb=0.0d0; cxppb=0.0d0; cols_typeb=0_8
    nan=ieee_value(0.0d0,ieee_quiet_nan)
    t0=t0_in; h=h_in; tau0=nan
    WS_d=0.0d0; WSn_d=0.0d0; WDn_d=0.0d0; work=0.0d0; xb=0.0d0; tcen=0.0d0; tsca=0.0d0
    WD=0.0d0
    do i=1,n16
      cols(i)=i
    enddo
    other=0_8
    if_h0=onsurface
    ier=0_8
    c0=n16*(k-1)
    call quadSD_w16(m,tx,tnx,n16,sx(:,c0+1:c0+n16),snx(:,c0+1:c0+n16),WS_d,WD,WSn_d,WDn_d,t0,h, &
        sw(c0+1:c0+n16),center(:,k),C_X(:,:,:,k),C_Xi(:,:,:,:,k),C_Xij(:,:,:,:,k),C_X_fit(:,:,:,k), &
        cols,target_idx,other,onsurface,0_8,0_8,xb,cols_typeb,cxb,cxpb,cxppb,tcen,tsca,tau0,if_h0, &
        0_8,1_8,0_8,0_8,0_8,work,ier)
    nbad=count(ier/=0_8)
  end subroutine panel_dlp

  subroutine build_near()
    ! Near/self rows of AD for every panel; quadSD_w16 weights, stored per row. As in
    ! examples/run_figure2_w16_generic.m, each surface target gets its parameter point relative to the source
    ! panel, t0 = (u,v) + 2*(panel offset, wrapped periodically), and h = 0, so no projection is needed.
    integer(8) :: k,i,m,p,total,nbad,bad,kt,l,i0,j0
    logical(c_bool), allocatable :: inside(:,:)
    integer(8), allocatable :: idx(:),tidx(:)
    real(8), allocatable :: WD(:,:),t0(:,:),h(:)
    real(8) :: di,dj
    if (allocated(near_ptr)) deallocate(near_ptr,near_idx,nearW)
    allocate(inside(N,npan),near_ptr(npan+1))
    near_ptr(1)=1
    do k=1,npan
      call select_near(k,N,sx,inside(:,k))
      near_ptr(k+1)=near_ptr(k)+count(inside(:,k))
    enddo
    total=near_ptr(npan+1)-1
    allocate(near_idx(total),nearW(n16,total))
    bad=0
    do k=1,npan
      m=near_ptr(k+1)-near_ptr(k)
      allocate(idx(m),tidx(m),WD(m,n16),t0(2,m),h(m))
      i0=mod(k-1,mp)+1; j0=(k-1)/mp+1
      p=0
      do i=1,N
        if (.not.inside(i,k)) cycle
        p=p+1
        idx(p)=i
        tidx(p)=0
        kt=(i-1)/n16+1
        if (kt==k) tidx(p)=i-n16*(k-1)   ! node of this panel
        l=i-n16*(kt-1)
        di=modulo(real(mod(kt-1,mp)+1-i0,8)+0.5d0*mp,real(mp,8))-0.5d0*mp
        dj=modulo(real((kt-1)/mp+1-j0,8)+0.5d0*np,real(np,8))-0.5d0*np
        t0(:,p)=[g16(mod(l-1,16_8)+1)+2.0d0*di,g16((l-1)/16+1)+2.0d0*dj]
        h(p)=0.0d0
      enddo
      call panel_dlp(k,m,sx(:,idx),snx(:,idx),1_8,tidx,t0,h,WD,nbad)
      bad=bad+nbad
      do p=1,m
        near_idx(near_ptr(k)+p-1)=idx(p)
        nearW(:,near_ptr(k)+p-1)=WD(p,:)
      enddo
      deallocate(idx,tidx,WD,t0,h)
    enddo
    if (bad>0) print '(a,i0,a)','  warning: ',bad,' near/self rows with ier/=0'
  end subroutine build_near

  subroutine apply_A(v,y)
    ! y = (I + AD) v: far rows 2*(1/4pi)(y-x).n/|x-y|^3 w, near/self rows from nearW.
    real(8), intent(in) :: v(N)
    real(8), intent(out) :: y(N)
    logical, allocatable :: mark(:)
    real(8) :: q(3,n16),ys(3,n16),d(3),r2,acc
    integer(8) :: k,i,j,p,c0
    allocate(mark(N))
    mark=.false.
    y=v
    do k=1,npan
      c0=n16*(k-1)
      do j=1,n16
        q(:,j)=snx(:,c0+j)*sw(c0+j)*v(c0+j)/(2.0d0*pi)
        ys(:,j)=sx(:,c0+j)
      enddo
      do p=near_ptr(k),near_ptr(k+1)-1
        mark(near_idx(p))=.true.
      enddo
      do i=1,N
        if (mark(i)) cycle
        acc=0.0d0
        do j=1,n16
          d=ys(:,j)-sx(:,i)
          r2=d(1)*d(1)+d(2)*d(2)+d(3)*d(3)
          acc=acc+(d(1)*q(1,j)+d(2)*q(2,j)+d(3)*q(3,j))/(r2*sqrt(r2))
        enddo
        y(i)=y(i)+acc
      enddo
      do p=near_ptr(k),near_ptr(k+1)-1
        i=near_idx(p)
        mark(i)=.false.
        y(i)=y(i)+dot_product(nearW(:,p),v(c0+1:c0+n16))
      enddo
    enddo
  end subroutine apply_A

  subroutine gmres(b,x,tol,maxit,iters,relres)
    ! GMRES without restart (modified Gram-Schmidt, Givens rotations), x0 = 0.
    real(8), intent(in) :: b(N),tol
    integer(8), intent(in) :: maxit
    real(8), intent(out) :: x(N),relres
    integer(8), intent(out) :: iters
    real(8), allocatable :: V(:,:),H(:,:),cs(:),sn(:),g(:),yk(:),w(:)
    real(8) :: beta,t
    integer(8) :: j,i
    allocate(V(N,maxit+1),H(maxit+1,maxit),cs(maxit),sn(maxit),g(maxit+1),yk(maxit),w(N))
    beta=norm2(b)
    V(:,1)=b/beta
    g=0.0d0; g(1)=beta; H=0.0d0
    iters=0
    relres=1.0d0
    do j=1,maxit
      call apply_A(V(:,j),w)
      do i=1,j
        H(i,j)=dot_product(V(:,i),w)
        w=w-H(i,j)*V(:,i)
      enddo
      H(j+1,j)=norm2(w)
      if (H(j+1,j)>0.0d0) V(:,j+1)=w/H(j+1,j)
      do i=1,j-1
        t=cs(i)*H(i,j)+sn(i)*H(i+1,j)
        H(i+1,j)=-sn(i)*H(i,j)+cs(i)*H(i+1,j)
        H(i,j)=t
      enddo
      t=sqrt(H(j,j)**2+H(j+1,j)**2)
      cs(j)=H(j,j)/t; sn(j)=H(j+1,j)/t
      H(j,j)=t; H(j+1,j)=0.0d0
      g(j+1)=-sn(j)*g(j); g(j)=cs(j)*g(j)
      iters=j
      relres=abs(g(j+1))/beta
      if (relres<=tol) exit
    enddo
    do i=iters,1,-1
      yk(i)=(g(i)-dot_product(H(i,i+1:iters),yk(i+1:iters)))/H(i,i)
    enddo
    x=0.0d0
    do i=1,iters
      x=x+yk(i)*V(:,i)
    enddo
  end subroutine gmres

  subroutine interior_targets(targs,m)
    ! The 21^3 grid of run_figure2_w16.m, points inside the torus by a margin 1e-4*b.
    real(8), allocatable, intent(out) :: targs(:,:)
    integer(8), intent(out) :: m
    real(8) :: xg(21),yg(21),zg(21),p(3),tmp(3,9261)
    integer(8) :: i,j,k
    do i=1,21
      xg(i)=(a_tor-2.0d0*b_tor)+4.0d0*b_tor*real(i-1,8)/20.0d0
      yg(i)=-2.0d0*b_tor+4.0d0*b_tor*real(i-1,8)/20.0d0
      zg(i)=-b_tor+2.0d0*b_tor*real(i-1,8)/20.0d0
    enddo
    m=0
    do k=1,21
      do j=1,21
        do i=1,21
          p=[xg(j),yg(i),zg(k)]
          if ((sqrt(p(1)**2+p(2)**2)-a_tor)**2+p(3)**2<(b_tor-1.0d-4*b_tor)**2) then
            m=m+1
            tmp(:,m)=p
          endif
        enddo
      enddo
    enddo
    allocate(targs(3,m))
    targs=tmp(:,1:m)
  end subroutine interior_targets

  subroutine evaluate(mu,targs,m,u)
    ! u = D mu at off-surface targets: near/self 0.5*WD, far (1/4pi)(y-x).n/|x-y|^3 w.
    integer(8), intent(in) :: m
    real(8), intent(in) :: mu(N),targs(3,m)
    real(8), intent(out) :: u(m)
    logical(c_bool), allocatable :: inside(:)
    integer(8), allocatable :: idx(:),tidx(:)
    real(8), allocatable :: WD(:,:),tn(:,:),t0(:,:),h(:)
    real(8) :: q(3,n16),d(3),r2,acc
    integer(8) :: k,i,j,p,mk,c0,nbad,bad
    allocate(inside(m))
    u=0.0d0
    bad=0
    do k=1,npan
      c0=n16*(k-1)
      call select_near(k,m,targs,inside)
      do j=1,n16
        q(:,j)=snx(:,c0+j)*sw(c0+j)*mu(c0+j)/(4.0d0*pi)
      enddo
      do i=1,m
        if (inside(i)) cycle
        acc=0.0d0
        do j=1,n16
          d=sx(:,c0+j)-targs(:,i)
          r2=d(1)*d(1)+d(2)*d(2)+d(3)*d(3)
          acc=acc+(d(1)*q(1,j)+d(2)*q(2,j)+d(3)*q(3,j))/(r2*sqrt(r2))
        enddo
        u(i)=u(i)+acc
      enddo
      mk=count(inside)
      if (mk==0) cycle
      allocate(idx(mk),tidx(mk),WD(mk,n16),tn(3,mk),t0(2,mk),h(mk))
      p=0
      do i=1,m
        if (.not.inside(i)) cycle
        p=p+1
        idx(p)=i
      enddo
      tidx=0_8
      tn=0.0d0
      t0=ieee_value(0.0d0,ieee_quiet_nan); h=t0(1,1)
      call panel_dlp(k,mk,targs(:,idx),tn,0_8,tidx,t0,h,WD,nbad)
      bad=bad+nbad
      do p=1,mk
        u(idx(p))=u(idx(p))+0.5d0*dot_product(WD(p,:),mu(c0+1:c0+n16))
      enddo
      deallocate(idx,tidx,WD,tn,t0,h)
    enddo
    if (bad>0) print '(a,i0,a)','  warning: ',bad,' near interior rows with ier/=0'
  end subroutine evaluate

  subroutine solve_dirichlet(mp_in,np_in,iters,relres,t_near,t_solve)
    ! Surface of mp_in x np_in panels, near/self rows of AD, (I + AD) mu = 2 g by GMRES (mu: module).
    integer(8), intent(in) :: mp_in,np_in
    real(8), intent(out) :: relres,t_near,t_solve
    integer(8), intent(out) :: iters
    real(8), allocatable :: g(:)
    integer(8) :: i,c0,c1,rate
    mp=mp_in; np=np_in
    call build_surface()
    if (allocated(mu)) deallocate(mu)
    allocate(g(N),mu(N))
    do i=1,N
      g(i)=u_exact(sx(:,i))
    enddo
    print '(a,i0,a,i0,a,i0,a)','# ',mp,' x ',np,' panels, N = ',N,': near/self weights'
    call system_clock(c0,rate)
    call build_near()
    call system_clock(c1)
    t_near=real(c1-c0,8)/real(rate,8)
    print '(a)','# GMRES'
    call system_clock(c0)
    call gmres(2.0d0*g,mu,1.0d-14,100_8,iters,relres)
    call system_clock(c1)
    t_solve=real(c1-c0,8)/real(rate,8)
  end subroutine solve_dirichlet

  subroutine circle_targets(targs)
    ! The 40 fixed interior targets of examples/run_figure2_w16_generic.m: the circle of tube centres
    ! (radius 2, z = 0) at angles -pi + 2 pi (i-1)/40, distance 1 from the surface.
    real(8), intent(out) :: targs(3,40)
    integer(8) :: i
    real(8) :: s2
    do i=1,40
      s2=-pi+2.0d0*pi*real(i-1,8)/40.0d0
      targs(:,i)=[a_tor*cos(s2),a_tor*sin(s2),0.0d0]
    enddo
  end subroutine circle_targets

  subroutine evaluate_gl26(mu,targs,m,u)
    ! u = D mu with a 26 x 26 Gauss rule on every panel of the exact torus, mu interpolated from the GL16
    ! nodes (examples/run_figure2_w16_generic.m): u(x) = (1/4pi) sum (y-x).n w mu / |y-x|^3.
    integer(8), intent(in) :: m
    real(8), intent(in) :: mu(N),targs(3,m)
    real(8), intent(out) :: u(m)
    real(8) :: g26(26),w26(26),P26(26,16),L(26,16),Mq(26,26),y(3),yu(3),yv(3),nw(3),d(3),r2,th,ph,ht,hp
    integer(8) :: k,i,j,a,b,c0,t
    call compute_gauss_legendre(26_8,g26,w26)
    call compute_legendre_values(15_8,g26,p=P26)
    L=matmul(P26,Vinv)                       ! values at GL26 from values at GL16
    ht=pi/mp; hp=pi/np
    u=0.0d0
    do j=1,np
      do i=1,mp
        k=i+mp*(j-1)
        c0=n16*(k-1)
        Mq=matmul(L,matmul(reshape(mu(c0+1:c0+n16),[16,16]),transpose(L)))
        do b=1,26
          do a=1,26
            th=(g26(a)+orig-1.0d0+2.0d0*i)*ht
            ph=(g26(b)+orig-1.0d0+2.0d0*j)*hp
            y=torus_x(th,ph)
            yu=ht*[-b_tor*sin(th)*cos(ph),-b_tor*sin(th)*sin(ph),b_tor*cos(th)]
            yv=hp*[-(a_tor+b_tor*cos(th))*sin(ph),(a_tor+b_tor*cos(th))*cos(ph),0.0d0]
            nw=cross(yv,yu)*w26(a)*w26(b)*Mq(a,b)/(4.0d0*pi)
            do t=1,m
              d=y-targs(:,t)
              r2=d(1)*d(1)+d(2)*d(2)+d(3)*d(3)
              u(t)=u(t)+(d(1)*nw(1)+d(2)*nw(2)+d(3)*nw(3))/(r2*sqrt(r2))
            enddo
          enddo
        enddo
      enddo
    enddo
  end subroutine evaluate_gl26

  subroutine run_case(mp_in,np_in)
    ! Convergence example of examples/run_figure2_w16_generic.m: solve, then the relative L2 error of u at
    ! the 40 circle targets (GL26 evaluation). Prints one row
    ! "mp x np N its relres relL2 t_near t_solve t_eval".
    integer(8), intent(in) :: mp_in,np_in
    real(8) :: targs(3,40),u(40),uex(40)
    real(8) :: relres,rel_l2,t_near,t_solve,t_eval
    integer(8) :: i,iters,c0,c1,rate
    call solve_dirichlet(mp_in,np_in,iters,relres,t_near,t_solve)
    call circle_targets(targs)
    print '(a)','# evaluation at 40 targets'
    call system_clock(c0,rate)
    call evaluate_gl26(mu,targs,40_8,u)
    call system_clock(c1)
    t_eval=real(c1-c0,8)/real(rate,8)
    do i=1,40
      uex(i)=u_exact(targs(:,i))
    enddo
    rel_l2=norm2(u-uex)/norm2(uex)
    print '(i3,a,i3,i8,i5,es10.2,es11.3,3f9.2)',mp,' x',np,N,iters,relres,rel_l2,t_near,t_solve,t_eval
  end subroutine run_case

end module lap_demo_mod
