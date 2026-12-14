! Full quantum trace of Eq. (8), using the spin-conserving blocks of U in
! Eqs. (A2)-(A3). No random states, nuclear grouping or level truncation.
program qm
   use model
   implicit none
   integer, parameter :: batch=8
   type :: hamiltonian
      integer :: dim, initial
      integer, allocatable :: count(:), col(:,:)
      real(dp), allocatable :: diag(:), val(:,:)
   end type
   integer :: i
   do i=1,size(sizes)
      call solve(sizes(i))
   end do
contains
   subroutine solve(n)
      integer, intent(in) :: n
      type(hamiltonian) :: hu, hd
      integer :: p, k, start, m, j
      real(dp) :: radius, z, r(3,0:nt), b
      real(dp), allocatable :: cross(:,:), same(:,:)
      complex(dp), allocatable :: c(:)
      complex(dp) :: xy
      ! Bound |E| for H in Eq. (2). Group couplings of each sign as
      ! nested equal-coupling shells: S.J has eigenvalues J/2,-(J+1)/2.
      ! For either spectral edge only one sign needs the extra max|a|/2.
      radius=abs(field)/2 + sum(abs(a(:n)))/4 + maxval(abs(a(:n)))/2
      p=ceiling(radius*nt*dt)
      do while (abs(bessel_jn(p+1,radius*nt*dt)) > 1.e-15_dp)
         p=p+1
      end do
      allocate(cross(0:p,0:p),same(0:p,0:p),c(0:p))
      cross=0; same=0
      z=real(2**n,dp)
      write(output_unit,'(a,i0,a,i0)') 'QM n=',n,'  Chebyshev degree ',p
      ! k is the number of up nuclear spins. The first rows of both
      ! blocks enumerate the same nuclear configurations in the same order.
      do k=0,n
         call build(hu,n,k,1,radius)
         call build(hd,n,k,0,radius)
         if (hu%initial/=hd%initial) error stop 'Inconsistent blocks'
         !$omp parallel do schedule(dynamic) reduction(+:cross,same)
         do start=1,hu%initial,batch
            call moments(hu,hd,start,p,cross,same)
         end do
         !$omp end parallel do
         write(output_unit,'(a,i2,a,i2,a,i6,a,i6)') '  k=',k,'/',n,'  block sizes ',hu%dim,' and ',hd%dim
         flush(output_unit)
      end do
      if (max(abs(cross(0,0)-z),abs(same(0,0)-z))>1.e-7_dp) error stop 'Incomplete trace'

      ! exp(-i H t) = sum_m c_m(t) T_m(H/radius), with real T_m.
      ! Rxx+iRxy = Tr(U_uu^dagger U_dd)/(2 Z). A simultaneous flip in
      ! opposite directions in (A2) would violate conservation of total Mz.
      ! Unitarity reduces (A3) to ||U_uu||_F^2 / Z - 1/2.
      do j=0,nt
         b=radius*j*dt
         c(0)=bessel_j0(b)
         do m=1,p
            c(m)=2.0_dp*(0.0_dp,-1.0_dp)**m*bessel_jn(m,b)
         end do
         xy=dot_product(c,matmul(cross,c))/(2*z)
         r(1,j)=real(xy,dp)
         r(2,j)=aimag(xy)
         r(3,j)=real(dot_product(c,matmul(same,c)),dp)/z-0.5_dp
      end do
      call save_result('qm',n,r)
   end subroutine

   ! Store 2H/radius, including a_k/2 spin-exchange matrix elements
   ! before scaling. A set bit in mask means nuclear spin up.
   subroutine build(h,n,k,spin,radius)
      type(hamiltonian), intent(out) :: h
      integer, intent(in) :: n,k,spin
      real(dp), intent(in) :: radius
      integer :: mask, pass, s, j, irow, degree, other
      integer, allocatable :: index_of(:), state(:)
      real(dp) :: hz
      allocate(index_of(0:2**n-1),state(2**n))
      irow=0
      do pass=0,1
         s=ieor(spin,pass)
         do mask=0,2**n-1
            if (popcnt(mask)+s/=k+spin) cycle
            irow=irow+1
            index_of(mask)=irow
            state(irow)=mask
         end do
         if (pass==0) h%initial=irow
      end do
      h%dim=irow
      allocate(h%diag(irow),h%count(irow),h%col(n,irow),h%val(n,irow))
      do irow=1,h%dim
         mask=state(irow)
         s=merge(spin,1-spin,irow<=h%initial)
         hz=field
         degree=0
         do j=1,n
            hz=hz+merge(0.5_dp,-0.5_dp,btest(mask,j-1))*a(j)
            if (btest(mask,j-1) .eqv. (s==1)) cycle
            other=ieor(mask,ibset(0,j-1))
            degree=degree+1
            h%col(degree,irow)=index_of(other)
            h%val(degree,irow)=a(j)/radius
         end do
         h%diag(irow)=(2*s-1)*hz/radius
         h%count(irow)=degree
      end do
   end subroutine

   subroutine moments(hu,hd,start,p,cross,same)
      type(hamiltonian), intent(in) :: hu,hd
      integer, intent(in) :: start,p
      real(dp), intent(inout) :: cross(0:p,0:p),same(0:p,0:p)
      real(dp), allocatable :: u(:,:,:),d(:,:,:)
      integer :: last, length
      external :: dgemm
      last=min(start+batch-1,hu%initial)
      length=batch*last
      allocate(u(batch,last,0:p),d(batch,last,0:p))
      call expand(hu,start,last,p,u)
      call expand(hd,start,last,p,d)
      ! Sum over all pairs M',M once. Time dependence is applied later.
      call dgemm('T','N',p+1,p+1,length,1.0_dp,u,length,d,length,1.0_dp,cross,p+1)
      call dgemm('T','N',p+1,p+1,length,1.0_dp,u,length,u,length,1.0_dp,same,p+1)
   end subroutine

   subroutine expand(h,start,last,p,out)
      type(hamiltonian), intent(in) :: h
      integer, intent(in) :: start,last,p
      real(dp), intent(out) :: out(batch,last,0:p)
      real(dp), allocatable :: v(:,:,:)
      real(dp) :: row(batch)
      integer :: col,l,m,j,k,cur,old
      allocate(v(batch,h%dim,0:1))
      v=0
      do col=start,last
         v(col-start+1,col,0)=1
      end do
      out(:,:,0)=v(:,:last,0)
      do m=1,p
         cur=mod(m-1,2)
         old=1-cur
         ! T_m = 2 (H/radius) T_{m-1} - T_{m-2}; T_1 = H/radius.
         do j=1,h%dim
            row=h%diag(j)*v(:,j,cur)-v(:,j,old)
            do k=1,h%count(j)
               row=row+h%val(k,j)*v(:,h%col(k,j),cur)
            end do
            v(:,j,old)=row
         end do
         if (m==1) v(:,:,old)=0.5_dp*v(:,:,old)
         out(:,:,m)=v(:,:last,old)
      end do
      ! Each polynomial is symmetric. Retain one triangle and weight
      ! its off-diagonal entries by sqrt(2) for the two Gram matrices.
      do m=0,p
         out(:,:start-1,m)=sqrt(2.0_dp)*out(:,:start-1,m)
         do col=start,last
            l=col-start+1
            out(l,start:col-1,m)=sqrt(2.0_dp)*out(l,start:col-1,m)
            out(l,col+1:last,m)=0
         end do
      end do
   end subroutine
end program
