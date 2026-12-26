! Fixed-history interface for independent comparisons with reference.py.
program history_driver
  use Z2_NH_model_mod, only: make_trial, measure_midpoint
  use Z2_NH_sampling_mod, only: evaluate_history
  implicit none
  integer, parameter :: dp=kind(0.d0)
  integer :: n, nb, nt, p, status, i
  integer, allocatable :: bonds(:,:), z(:,:)
  real(dp), allocatable :: trial(:,:), green(:,:)
  real(dp) :: coupling,h(2),dt,logw,energies(3),density
  read(*,*) n,nb,nt,p
  read(*,*) coupling,h,dt
  allocate(bonds(2,nb),z(2*nb,nt),trial(n,p),green(n,n))
  do i=1,nb
    read(*,*) bonds(:,i)
  enddo
  do i=1,nt
    read(*,*) z(:,i)
  enddo
  call make_trial(trial)
  call evaluate_history(z,bonds,coupling,h,dt,trial,logw,green,status)
  if (status/=0) error stop 'Invalid or zero-weight test history'
  call measure_midpoint(z,bonds,coupling,h,dt,green,energies,density)
  write(*,'(*(es26.17e3,1x))') logw,energies,density,green
end program
