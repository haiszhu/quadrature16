! Minimal BLAS/LAPACK for quadrature16: dgemm, dgemv (reference BLAS loop order), dgesv (unblocked LU with
! partial pivoting), dgels ('N', m>=n, Householder QR), dgesvd ('A','A', m=n, one-sided Jacobi).
! Integer width follows the compiler flag (-fdefault-integer-8 -> ILP64).

subroutine dgemm(transa,transb,m,n,k,alpha,A,lda,B,ldb,beta,C,ldc)
  implicit none
  character(len=1), intent(in) :: transa,transb
  integer, intent(in) :: m,n,k,lda,ldb,ldc
  real(8), intent(in) :: alpha,beta,A(lda,*),B(ldb,*)
  real(8), intent(inout) :: C(ldc,*)
  integer :: i,j,l
  logical :: nota,notb
  real(8) :: temp
  nota=transa=='N' .or. transa=='n'
  notb=transb=='N' .or. transb=='n'
  if (m==0 .or. n==0 .or. ((alpha==0.0d0 .or. k==0) .and. beta==1.0d0)) return
  if (alpha==0.0d0) then
    do j=1,n
      do i=1,m
        if (beta==0.0d0) then
          C(i,j)=0.0d0
        else
          C(i,j)=beta*C(i,j)
        endif
      enddo
    enddo
    return
  endif
  if (notb) then
    if (nota) then
      do j=1,n
        if (beta==0.0d0) then
          do i=1,m
            C(i,j)=0.0d0
          enddo
        else if (beta/=1.0d0) then
          do i=1,m
            C(i,j)=beta*C(i,j)
          enddo
        endif
        do l=1,k
          temp=alpha*B(l,j)
          do i=1,m
            C(i,j)=C(i,j)+temp*A(i,l)
          enddo
        enddo
      enddo
    else
      do j=1,n
        do i=1,m
          temp=0.0d0
          do l=1,k
            temp=temp+A(l,i)*B(l,j)
          enddo
          if (beta==0.0d0) then
            C(i,j)=alpha*temp
          else
            C(i,j)=alpha*temp+beta*C(i,j)
          endif
        enddo
      enddo
    endif
  else
    if (nota) then
      do j=1,n
        if (beta==0.0d0) then
          do i=1,m
            C(i,j)=0.0d0
          enddo
        else if (beta/=1.0d0) then
          do i=1,m
            C(i,j)=beta*C(i,j)
          enddo
        endif
        do l=1,k
          temp=alpha*B(j,l)
          do i=1,m
            C(i,j)=C(i,j)+temp*A(i,l)
          enddo
        enddo
      enddo
    else
      do j=1,n
        do i=1,m
          temp=0.0d0
          do l=1,k
            temp=temp+A(l,i)*B(j,l)
          enddo
          if (beta==0.0d0) then
            C(i,j)=alpha*temp
          else
            C(i,j)=alpha*temp+beta*C(i,j)
          endif
        enddo
      enddo
    endif
  endif
end subroutine dgemm

subroutine dgemv(trans,m,n,alpha,A,lda,x,incx,beta,y,incy)
  implicit none
  character(len=1), intent(in) :: trans
  integer, intent(in) :: m,n,lda,incx,incy
  real(8), intent(in) :: alpha,beta,A(lda,*),x(*)
  real(8), intent(inout) :: y(*)
  integer :: i,j,ix,iy,jx,jy,kx,ky,lenx,leny
  real(8) :: temp
  if (m==0 .or. n==0 .or. (alpha==0.0d0 .and. beta==1.0d0)) return
  if (trans=='N' .or. trans=='n') then
    lenx=n; leny=m
  else
    lenx=m; leny=n
  endif
  kx=1; ky=1
  if (incx<0) kx=1-(lenx-1)*incx
  if (incy<0) ky=1-(leny-1)*incy
  if (beta/=1.0d0) then
    iy=ky
    do i=1,leny
      if (beta==0.0d0) then
        y(iy)=0.0d0
      else
        y(iy)=beta*y(iy)
      endif
      iy=iy+incy
    enddo
  endif
  if (alpha==0.0d0) return
  if (trans=='N' .or. trans=='n') then
    jx=kx
    do j=1,n
      temp=alpha*x(jx)
      iy=ky
      do i=1,m
        y(iy)=y(iy)+temp*A(i,j)
        iy=iy+incy
      enddo
      jx=jx+incx
    enddo
  else
    jy=ky
    do j=1,n
      temp=0.0d0
      ix=kx
      do i=1,m
        temp=temp+A(i,j)*x(ix)
        ix=ix+incx
      enddo
      y(jy)=y(jy)+alpha*temp
      jy=jy+incy
    enddo
  endif
end subroutine dgemv

subroutine dgesv(n,nrhs,A,lda,ipiv,B,ldb,info)
  ! LU with partial pivoting (dgetf2 order), then L and U solves (dgetrs, 'N').
  implicit none
  integer, intent(in) :: n,nrhs,lda,ldb
  real(8), intent(inout) :: A(lda,*),B(ldb,*)
  integer, intent(out) :: ipiv(*),info
  integer :: i,j,k,jp
  real(8) :: temp,amax
  info=0
  do j=1,n
    jp=j
    amax=abs(A(j,j))
    do i=j+1,n
      if (abs(A(i,j))>amax) then
        jp=i
        amax=abs(A(i,j))
      endif
    enddo
    ipiv(j)=jp
    if (A(jp,j)/=0.0d0) then
      if (jp/=j) then
        do k=1,n
          temp=A(j,k); A(j,k)=A(jp,k); A(jp,k)=temp
        enddo
      endif
      temp=1.0d0/A(j,j)
      do i=j+1,n
        A(i,j)=temp*A(i,j)
      enddo
    else if (info==0) then
      info=j
    endif
    do k=j+1,n
      temp=A(j,k)
      do i=j+1,n
        A(i,k)=A(i,k)-A(i,j)*temp
      enddo
    enddo
  enddo
  if (info/=0) return
  do k=1,nrhs
    do i=1,n
      jp=ipiv(i)
      if (jp/=i) then
        temp=B(i,k); B(i,k)=B(jp,k); B(jp,k)=temp
      endif
    enddo
    do j=1,n
      if (B(j,k)/=0.0d0) then
        do i=j+1,n
          B(i,k)=B(i,k)-B(j,k)*A(i,j)
        enddo
      endif
    enddo
    do j=n,1,-1
      if (B(j,k)/=0.0d0) then
        B(j,k)=B(j,k)/A(j,j)
        do i=1,j-1
          B(i,k)=B(i,k)-B(j,k)*A(i,j)
        enddo
      endif
    enddo
  enddo
end subroutine dgesv

subroutine dgels(trans,m,n,nrhs,A,lda,B,ldb,work,lwork,info)
  ! Least squares min|A x - b|, trans='N', m>=n, full rank: Householder QR (dgeqr2/dlarfg), Q^T b, R x = (Q^T b)(1:n).
  implicit none
  character(len=1), intent(in) :: trans
  integer, intent(in) :: m,n,nrhs,lda,ldb,lwork
  real(8), intent(inout) :: A(lda,*),B(ldb,*),work(*)
  integer, intent(out) :: info
  integer :: i,j,k
  real(8) :: alpha,beta,xnorm,tau,s
  info=0
  if (lwork==-1) then
    work(1)=1.0d0
    return
  endif
  if (m<n) then
    info=-2
    return
  endif
  do k=1,n
    ! Householder vector for A(k:m,k): v(1)=1, v(2:)=A(k+1:m,k), H = I - tau v v^T
    alpha=A(k,k)
    xnorm=0.0d0
    do i=k+1,m
      xnorm=xnorm+A(i,k)**2
    enddo
    xnorm=sqrt(xnorm)
    if (xnorm==0.0d0) then
      tau=0.0d0
    else
      beta=-sign(sqrt(alpha**2+xnorm**2),alpha)
      tau=(beta-alpha)/beta
      s=1.0d0/(alpha-beta)
      do i=k+1,m
        A(i,k)=s*A(i,k)
      enddo
      A(k,k)=beta
    endif
    if (tau/=0.0d0) then
      do j=k+1,n
        s=A(k,j)
        do i=k+1,m
          s=s+A(i,k)*A(i,j)
        enddo
        s=tau*s
        A(k,j)=A(k,j)-s
        do i=k+1,m
          A(i,j)=A(i,j)-s*A(i,k)
        enddo
      enddo
      do j=1,nrhs
        s=B(k,j)
        do i=k+1,m
          s=s+A(i,k)*B(i,j)
        enddo
        s=tau*s
        B(k,j)=B(k,j)-s
        do i=k+1,m
          B(i,j)=B(i,j)-s*A(i,k)
        enddo
      enddo
    endif
  enddo
  do k=1,n
    if (A(k,k)==0.0d0) then
      info=k
      return
    endif
  enddo
  do j=1,nrhs
    do k=n,1,-1
      B(k,j)=B(k,j)/A(k,k)
      do i=1,k-1
        B(i,j)=B(i,j)-B(k,j)*A(i,k)
      enddo
    enddo
  enddo
end subroutine dgels

subroutine dgesvd(jobu,jobvt,m,n,A,lda,S,U,ldu,VT,ldvt,work,lwork,info)
  ! jobu=jobvt='A', m=n: one-sided Jacobi (Hestenes) on the columns of A; A = U diag(S) VT, S descending.
  implicit none
  character(len=1), intent(in) :: jobu,jobvt
  integer, intent(in) :: m,n,lda,ldu,ldvt,lwork
  real(8), intent(inout) :: A(lda,*),work(*)
  real(8), intent(out) :: S(*),U(ldu,*),VT(ldvt,*)
  integer, intent(out) :: info
  integer :: i,j,p,q,sweep,imax
  real(8) :: V(n,n),alpha,beta,gamma,zeta,t,c,sn,wp,tol,smax
  logical :: rotated
  info=0
  if (lwork==-1) then
    work(1)=1.0d0
    return
  endif
  if (m/=n) then
    info=-3
    return
  endif
  V=0.0d0
  do i=1,n
    V(i,i)=1.0d0
  enddo
  tol=epsilon(1.0d0)
  do sweep=1,100
    rotated=.false.
    do p=1,n-1
      do q=p+1,n
        alpha=0.0d0; beta=0.0d0; gamma=0.0d0
        do i=1,m
          alpha=alpha+A(i,p)**2
          beta=beta+A(i,q)**2
          gamma=gamma+A(i,p)*A(i,q)
        enddo
        if (abs(gamma)<=tol*sqrt(alpha*beta)) cycle
        rotated=.true.
        zeta=(beta-alpha)/(2.0d0*gamma)
        t=sign(1.0d0,zeta)/(abs(zeta)+sqrt(1.0d0+zeta**2))
        c=1.0d0/sqrt(1.0d0+t**2)
        sn=c*t
        do i=1,m
          wp=A(i,p)
          A(i,p)=c*wp-sn*A(i,q)
          A(i,q)=sn*wp+c*A(i,q)
        enddo
        do i=1,n
          wp=V(i,p)
          V(i,p)=c*wp-sn*V(i,q)
          V(i,q)=sn*wp+c*V(i,q)
        enddo
      enddo
    enddo
    if (.not.rotated) exit
  enddo
  if (rotated) info=1
  do j=1,n
    S(j)=0.0d0
    do i=1,m
      S(j)=S(j)+A(i,j)**2
    enddo
    S(j)=sqrt(S(j))
  enddo
  ! Selection sort, descending; columns of A and V follow.
  do j=1,n-1
    imax=j
    smax=S(j)
    do i=j+1,n
      if (S(i)>smax) then
        imax=i
        smax=S(i)
      endif
    enddo
    if (imax/=j) then
      S(imax)=S(j); S(j)=smax
      do i=1,m
        wp=A(i,j); A(i,j)=A(i,imax); A(i,imax)=wp
      enddo
      do i=1,n
        wp=V(i,j); V(i,j)=V(i,imax); V(i,imax)=wp
      enddo
    endif
  enddo
  do j=1,n
    do i=1,m
      U(i,j)=A(i,j)/S(j)
    enddo
    do i=1,n
      VT(j,i)=V(i,j)
    enddo
  enddo
end subroutine dgesvd
