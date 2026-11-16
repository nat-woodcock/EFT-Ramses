program drv
  use amr_parameters
  use fv_ma_extradof
  implicit none
  real(dp) :: v(27), dx, g(3)
  integer :: n, k
  read(*,*) n
  do k = 1, n
     read(*,*) dx, v
     call fv_vertex_avg_grad(v, dx, g)
     write(*,'(3es25.16)') g
  end do
end program drv
