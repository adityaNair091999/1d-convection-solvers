program ftcs_mpi
implicit none
include 'mpif.h'

real :: del_x, leng, dt, cfl, u , t_ini, t_fin,c,z
double precision::time1,time2,time3,time4,sum_time_comn,sum_time_comp,time5,time6,total_time
integer :: rank,n,istart,iend ,ierr, grid_points,ran1,ran2,i,j,dest,sou,request,counter,counter2,size_of_no
integer :: status(MPI_STATUS_SIZE)
integer :: part
!integer, allocatable,dimension(:):: displs
double precision,allocatable, dimension(:) :: x_cord,final_x,num_final
double precision,allocatable, dimension(:,:) :: num

call mpi_init(ierr)
time1 = mpi_wtime()

call mpi_comm_rank(mpi_comm_world,rank,ierr)
call mpi_comm_size(mpi_comm_world,n,ierr)

u = 1.5
ran1 = -40.0D0; ran2 = 40.0D0
grid_points = 16000

leng = abs(ran1) + abs(ran2)
del_x = leng/(grid_points-1)

total_time = 0.0
cfl = 0.09
dt = cfl * del_x/u

part = grid_points/n

if(rank.eq.0) then
istart = (rank * part) + 1
iend = part * (rank + 1)
else if(rank.eq.n-1) then
istart = (rank * part) + 1
iend = grid_points
else
istart = (rank * part) + 1
iend = part * (rank + 1)
end if

allocate(x_cord(istart:iend))
allocate(num(istart-1:iend+1,1:2));num = 0.0D0
if(rank .eq. 0) then
allocate(num_final(1:grid_points));num_final = 0.0D0
allocate(final_x(1:grid_points));final_x = 0.0D0
end if

DO i = istart , iend
x_cord(i) = ran1 + (del_x * (i-1))

end DO

if(rank .eq. 0) then
x_cord(istart) = ran1
else if(rank .eq. n-1)then
x_cord(iend) = ran2
num(iend,1:2) = 1.0D0
end if

do i = istart,iend
num(i,1)=0.5D0*(SIGN(1.0,x_cord(i)) + 1.0D0)
end do

call MPI_BARRIER(MPI_COMM_WORLD,ierr)

t_fin = 10.0D0
t_ini = 0.0D0
counter = 0
sum_time_comn = 0
sum_time_comp = 0

do

call MPI_BARRIER(MPI_COMM_WORLD,ierr)
dt = min(dt,t_fin - t_ini)
time3 = mpi_wtime()
if(rank .eq. 0) then

call MPI_SENDRECV(num(iend,1),1,MPI_DOUBLE_PRECISION,(rank+1),rank,num(iend + 1,1)&
&,1,MPI_DOUBLE_PRECISION,(rank+1),(rank+3),MPI_COMM_WORLD,status,ierr)

else if (rank .gt. 0 .and. rank .lt. n-1) then

call MPI_SENDRECV(num(istart,1),1,MPI_DOUBLE_PRECISION,(rank-1),rank+2,num(istart - 1,1)&
&,1,MPI_DOUBLE_PRECISION,(rank-1),(rank-1),MPI_COMM_WORLD,status,ierr)
call MPI_SENDRECV(num(iend,1),1,MPI_DOUBLE_PRECISION,(rank+1),rank,num(iend + 1,1),1,&
&MPI_DOUBLE_PRECISION,(rank+1),(rank+3),MPI_COMM_WORLD,status,ierr)

else if(rank .eq. n-1) then

call MPI_SENDRECV(num(istart,1),1,MPI_DOUBLE_PRECISION,(rank-1),rank+2,num(istart - 1,1),1,&
&MPI_DOUBLE_PRECISION,(rank-1),(rank-1),MPI_COMM_WORLD,status,ierr)

end if
time4 = mpi_wtime()

sum_time_comn = sum_time_comn + (time4-time3)
counter = counter + 1
call MPI_BARRIER(MPI_COMM_WORLD,ierr)

time5 = mpi_wtime()
!print*
if(rank .eq. 0) then
do i = istart + 1, iend
num(i,2)=num(i,1)-((dt * u)/(2 * del_x))*(num(i+1,1)-num(i-1,1))
end do
else if (rank .gt. 0 .and. rank .lt. n-1)then
do i=istart,iend

num(i,2)=num(i,1)-((dt * u)/(2 * del_x))*(num(i+1,1)-num(i-1,1))
end do
else if(rank .eq. n-1)then
do i = istart,iend-1
num(i,2)=num(i,1)-((dt * u)/(2 * del_x))*(num(i+1,1)-num(i-1,1))
end do
end if

num(:,1)=num(:,2) !copy from intial time step
time6 = mpi_wtime()
!print*,"---------------------Computation -----------------------------"
sum_time_comp = sum_time_comp + (time6-time5)

counter = counter+1 !interation increment
t_ini = t_ini + dt !increment time

if (t_ini.ge.t_fin)then
exit
end if

end do

!counter = 1

call MPI_BARRIER(MPI_COMM_WORLD,ierr)
call MPI_BARRIER(MPI_COMM_WORLD,ierr)
call MPI_GATHER(num(istart:iend,1),part,mpi_double_precision,num_final,part,&
&mpi_double_precision,0,mpi_comm_world,ierr)
call MPI_GATHER(x_cord(istart:iend),part,mpi_double_precision,final_x,part,&
&mpi_double_precision,0,mpi_comm_world,ierr)

call mpi_barrier(mpi_comm_world,ierr)
if(rank .eq. 0) then
open(28,FILE = "Complete solution-2.dat",form = "Formatted",status = "replace")
do i = 1,grid_points

write(28,*)final_x(i), num_final(i)
end do
close(28)
end if

time2 = mpi_wtime()

call MPI_BARRIER(MPI_COMM_WORLD,ierr)

open(26,FILE = "Time.dat",form = "Formatted",status = "replace",position = "append"&
&,action = "write",access = "Sequential")
close(26)
do i = 0,n-1
if(rank .eq. i) then

open(26,FILE = "Time.dat",form = "Formatted",status = "old",position = "append",&
&action = "write",access = "Sequential")
write(26,*)"-------------------------------------------"
write(26,*)"Rank:",rank,"Total Time:",(time2-time1)
write(26,*)"Rank:",rank,"Communication Time:",sum_time_comn/(time2-time1)
write(26,*)"Rank:",rank,"Computation Time:",sum_time_comp/(time2-time1)
write(26,*)"-------------------------------------------"

close(26)
end if
call MPI_BARRIER(MPI_COMM_WORLD,ierr)
end do
call MPI_BARRIER(MPI_COMM_WORLD,ierr)
call mpi_finalize(ierr)
end
