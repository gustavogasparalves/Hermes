program hermes

 implicit none
 integer, parameter :: n=2000001,np=100000,ni =100
 integer :: i
 real :: h,kappa,b,rt,v0
 real, dimension (n) :: x,y,vx,vy,gx,gy,t,r

  open(8, file = 't-x-r.dat', status = 'unknown')
  open(9, file = 'esp-fase-x.dat', status = 'unknown')
  open(10, file = 'esp-fase-y.dat', status = 'unknown')
  open(11, file = 'trajetoria.dat', status = 'unknown')
  h = 1.0/np
  kappa = 0.00011837
  rt=0.00004264
  b=150*rt
  v0=0.025500001
  print*,v0
  t(1) = 0.0
  x(1) = 0.52
  y(1) = 0.0
  r(1) = x(1)
  gx(1) = -kappa*x(1)/r(1)**3
  gy(1) = 0.0
  vx(1)=-v0*cos(asin(b/r(1)))
  vy(1)=v0*sin(b/r(1))
! algoritmo de verlet para posicao e velocidade

 do i = 1, n-1
  t(i+1) = i*h
  x(i+1) = x(i)+h*vx(i)+h*h*gx(i)/2.0
  y(i+1) = y(i)+h*vy(i)+h*h*gy(i)/2.0
  r(i+1) = sqrt(x(i+1)*x(i+1)+y(i+1)*y(i+1))
  gx(i+1) = -kappa*x(i+1)/r(i+1)**3
  gy(i+1) = -kappa*y(i+1)/r(i+1)**3
  vx(i+1) = vx(i)+h*(gx(i+1)+gx(i))/2.0
  vy(i+1) = vy(i)+h*(gy(i+1)+gy(i))/2.0
end do

 write (8,"(2f16.8)") (t(i),r(i), i=1,n,ni)
 write (9,"(2f16.8)") (x(i),vx(i), i=1,n,ni)
 write (10,"(2f16.8)") (y(i),vy(i), i=1,n,ni)
 write (11,"(2f16.8)") (x(i),y(i), i=1,n,ni)
 close(8)
 close(9)
 close(10)
 close(11)
end program hermes
