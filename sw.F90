! Schulten-Wolynes fixed Gaussian hyperfine field, Eqs. (14)-(15), (27)-(28).
program sw
   use model
   implicit none
   ! Four-point Gauss-Legendre rule on [-1,1] for the integral in (28).
   real(dp), parameter :: node(4) = [-0.8611363115940526_dp, -0.3399810435848563_dp, &
                                      0.3399810435848563_dp,  0.8611363115940526_dp]
   real(dp), parameter :: weight(4) = [0.3478548451374539_dp, 0.6521451548625461_dp, &
                                        0.6521451548625461_dp, 0.3478548451374539_dp]
   integer :: i,n,j
   real(dp) :: tau,w,h,t,f,x(4),c,s,g,r(3,0:nt)

   do i=1,size(sizes)
      n=sizes(i)
      tau=sqrt(8.0_dp/sum(a(:n)**2))   ! All I = 1/2.
      w=field*tau
      h=dt/tau
      f=0
      do j=0,nt
         t=j*h
         if (j>0) then
            x=t+0.5_dp*h*(node-1)
            f=f+0.5_dp*h*dot_product(weight,exp(-x*x)*sin(w*x))
         end if
         c=cos(w*t)
         s=sin(w*t)
         g=exp(-t*t)
         r(1,j)=(w*(2+g*((w*w-2)*c-2*w*t*s))-4*f)/(2*w**3)
         r(2,j)=g*(2*w*t*c+(w*w-2)*s)/(2*w**2)
         r(3,j)=(w*(w*w+4*g*c-4)+8*f)/(2*w**3)
      end do
      call save_result('sw',n,r)
   end do
end program
