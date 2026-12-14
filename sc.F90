! Coupled classical electron and nuclear spins, Eqs. (30)-(32), Appendix 1.
program sc
   use model
   implicit none
   integer, parameter :: samples=1000000, width=64, tiles=125
   integer, parameter :: chunk=width*tiles
   real(dp), parameter :: spin=sqrt(0.75_dp), pi=acos(-1.0_dp)
   integer :: i,n,base,tile,ns
   integer, allocatable :: seed(:)
   real(dp) :: r(3,0:nt)
   real(dp), allocatable :: u(:,:,:,:), part(:,:,:)

   if (mod(samples,chunk)/=0) error stop 'Sample count must be divisible by chunk size'
   call random_seed(size=ns)
   allocate(seed(ns))
   seed=[(124106+104729*i,i=1,ns)]
   call random_seed(put=seed)

   ! Generate the random numbers serially and sum the blocks in order
   ! so that changing the number of OpenMP threads leaves the sample fixed.
   allocate(part(3,0:nt,tiles))
   do i=1,size(sizes)
      n=sizes(i)
      allocate(u(width,2,n,tiles))
      r=0
      do base=0,samples-1,chunk
         call random_number(u)
         !$omp parallel do schedule(static)
         do tile=1,tiles
            call propagate(n,base+(tile-1)*width,u(:,:,:,tile),part(:,:,tile))
         end do
         !$omp end parallel do
         do tile=1,tiles
            r=r+part(:,:,tile)
         end do
      end do
      deallocate(u)
      call save_result('sc',n,r/samples)
   end do

contains
   subroutine propagate(n,offset,random,out)
      integer, intent(in) :: n,offset
      real(dp), intent(in) :: random(width,2,n)
      real(dp), intent(out) :: out(3,0:nt)
      real(dp) :: electron(width,3),nuc(width,3,n),omega(width,3)
      real(dp) :: z0(width),x0(width),rho(width),phi(width),energy(width)
      real(dp) :: cs(width),sn(width),ax(width),angle,norm(width)
      real(dp) :: cn(width,n),snuc(width,n),an(width,n)
      integer :: j,k,l

      ! Integrate the electron azimuth analytically by axial symmetry.
      ! Use midpoints in cos(theta) for its remaining uniform coordinate.
      z0=spin*[(2.0_dp*(offset+l-0.5_dp)/samples-1,l=1,width)]
      x0=sqrt(spin**2-z0**2)
      electron(:,1)=x0
      electron(:,2)=0
      electron(:,3)=z0
      omega=0
      omega(:,3)=field
      do k=1,n
         nuc(:,3,k)=spin*(2*random(:,1,k)-1)
         rho=sqrt(spin**2-nuc(:,3,k)**2)
         phi=2*pi*random(:,2,k)
         nuc(:,1,k)=rho*cos(phi)
         nuc(:,2,k)=rho*sin(phi)
         omega=omega+a(k)*nuc(:,:,k)
         ! |S| is conserved, so the nuclear rotation angles are constant.
         angle=a(k)*spin*dt
         cn(:,k)=cos(angle)
         snuc(:,k)=sin(angle)/spin
         an(:,k)=(1-cos(angle))/spin**2
      end do
      energy=sum(omega*electron,dim=2)
      do j=0,nt
         ! Eq. (30) contains a factor of two. The azimuthal average
         ! supplies an additional factor of 1/2 for xx and xy.
         out(1,j)=dot_product(x0,electron(:,1))
         out(2,j)=dot_product(x0,electron(:,2))
         out(3,j)=2*dot_product(z0,electron(:,3))
         if (j==nt) exit

         if (j==0) call half_step(omega,cs,sn,ax)
         call rotate(electron,omega,cs,sn,ax)
         omega=0
         omega(:,3)=field
         do k=1,n
            call rotate(nuc(:,:,k),electron,cn(:,k),snuc(:,k),an(:,k))
            omega=omega+a(k)*nuc(:,:,k)
         end do
         call half_step(omega,cs,sn,ax)
         call rotate(electron,omega,cs,sn,ax)
      end do

      norm=sum(electron**2,dim=2)
      if (maxval(abs(norm-spin**2))>1.e-10_dp) error stop 'Electron spin drift'
      if (maxval(abs(sum(nuc**2,dim=2)-spin**2))>1.e-10_dp) error stop 'Nuclear spin drift'
      if (maxval(abs(sum(omega*electron,dim=2)-energy))>1.e-10_dp) error stop 'Energy drift'
   end subroutine

   subroutine half_step(omega,c,s,d)
      real(dp), intent(in) :: omega(width,3)
      real(dp), intent(out) :: c(width),s(width),d(width)
      real(dp) :: w(width)
      w=sqrt(sum(omega**2,dim=2))
      c=cos(0.5_dp*dt*w)
      ! The identity rotation applies when omega vanishes.
      w=max(w,epsilon(1.0_dp))
      s=sin(0.5_dp*dt*w)/w
      d=2*(sin(0.25_dp*dt*w)/w)**2
   end subroutine

   ! Rodrigues rotation for a batch of vectors, using unnormalised axes:
   ! v' = c v + s (b x v) + d (b.v) b.
   subroutine rotate(v,b,c,s,d)
      real(dp), intent(inout) :: v(width,3)
      real(dp), intent(in) :: b(width,3),c(width),s(width),d(width)
      real(dp) :: x(width),y(width),z(width),proj(width)
      x=v(:,1); y=v(:,2); z=v(:,3)
      proj=d*(b(:,1)*x+b(:,2)*y+b(:,3)*z)
      v(:,1)=c*x+s*(b(:,2)*z-b(:,3)*y)+proj*b(:,1)
      v(:,2)=c*y+s*(b(:,3)*x-b(:,1)*z)+proj*b(:,2)
      v(:,3)=c*z+s*(b(:,1)*y-b(:,2)*x)+proj*b(:,3)
   end subroutine
end program
