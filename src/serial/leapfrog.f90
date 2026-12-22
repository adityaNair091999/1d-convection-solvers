program leapfrog
	implicit none 
	real :: del_x, leng, dt, cfl, u , t_ini, t_fin
	integer :: i, grid_points, t, ran1, ran2 , j, counter, counter2
	real, allocatable , dimension(:) ::  x_cord
	real, allocatable,  dimension(:,:) :: fin

	
	
	!Constant 
	u = 1.0

	ran1 = -40.0D0; ran2 = 40.0D0
	grid_points = 100
	
	leng = abs(ran1) + abs(ran2)
	del_x = leng/(grid_points-1)
	print*,del_x 
	
	cfl = 0.009
	dt = cfl * del_x/u

	counter2 = 0
	


	!allocation 
	allocate(x_cord(0:grid_points-1))
	allocate(fin(0:grid_points-1,1:3))

	!fin = 0.0D0
	fin(0,:) = 0.0D0
	fin(grid_points-1,:) = 1.0D0

	!x_cord = 0.0D0
	x_cord(0) = ran1
	x_cord(grid_points-1) = ran2 
	
	!loop for x coordinates
	DO i = 1 , grid_points - 2 
		x_cord(i) = x_cord(0) + (del_x * i)
	end DO

	!Initialization
	DO i=1,grid_points-2

		fin(i,2)=0.5D0*(SIGN(1.0,x_cord(i)) + 1.0D0)  !SIGN Function
	END DO
	fin(:,1) = fin(:,2)  ! first step: previous level = initial condition

	open(30,file="initial.dat", form="formatted",status="replace")
	DO i=0,grid_points-1
	WRITE(30,*)x_cord(i), fin(i,2)
	END DO

	!varibles for the loop
	t_fin = 20.0D0
	t_ini = 0.0D0
	counter = 0

	!discretization loop 
	

	

	do
		dt = min(dt,t_fin - t_ini)

		
		!Solving the descritized Equation
		do i=1,grid_points-2
		
			fin(i,3)=fin(i,1)-(dt*u/(2 * del_x))*(fin(i+1,2)-fin(i-1,2))

		end do
		
	
	
		fin(:,1)=fin(:,2)   !copy from intial time step	
		fin(:,2)=fin(:,3)
		counter = counter+1		!interation increment 
		
		
		t_ini = t_ini + dt	!increment time

		if (t_ini.ge.t_fin)then
			exit
		end if 

	end do
	 



	!final data file 
	open(90,file="final.dat", form="formatted",status="replace")
	DO i=0,grid_points-1
	WRITE(90,*)x_cord(i), fin(i,2)
	END DO
	close(90)
	
	

	
	

end program leapfrog
		




