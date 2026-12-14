! Manolopoulos and Hore, J. Chem. Phys. 139, 124106 (2013), Fig. 2.
module model
   use iso_fortran_env, only: dp => real64, output_unit
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   integer, parameter :: sizes(3) = [1, 4, 16], nt = 1200
   real(dp), parameter :: field = 0.5_dp, dt = 30.0_dp / nt
   ! Table I, in mT. An n-nucleus radical uses the first n entries.
   real(dp), parameter :: a(16) = [ &
      -0.999985_dp,  -0.7369246_dp, 0.511210_dp, -0.0826998_dp, &
       0.0655341_dp, -0.562082_dp, -0.905911_dp,  0.357729_dp,  &
       0.358593_dp,   0.869386_dp, -0.232996_dp,  0.0388327_dp, &
       0.661931_dp,  -0.930856_dp, -0.893077_dp,  0.0594001_dp ]
contains
   subroutine save_result(method, n, r)
      character(*), intent(in) :: method
      integer, intent(in) :: n
      real(dp), intent(in) :: r(3,0:nt)
      integer :: file, j
      character(80) :: path

      if (.not. all(ieee_is_finite(r))) error stop 'Non-finite correlation'
      if (maxval(abs(r(:,0)-[0.5_dp,0.0_dp,0.5_dp])) > 1.e-10_dp) error stop 'Wrong initial value'
      write(path,'(a,i0,a)') 'data/'//method//'_',n,'.dat'
      open(newunit=file, file=path, status='replace', action='write')
      write(file,'(a,i0,a,f4.2,a)') '# '//method//'  n=',n,'  B=',field,' mT'
      write(file,'(a)') '# t (mT^-1)              Rxx                   Rxy                   Rzz'
      do j=0,nt
         write(file,'(f9.5,3(1x,es22.14e3))') j*dt, r(:,j)
      end do
      close(file)
      write(output_unit,'(a)') 'Wrote '//trim(path)
      flush(output_unit)
   end subroutine
end module
