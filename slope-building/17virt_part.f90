subroutine virt_part(itimestep, ntotal,nvirt,hsml,mass,x,vx,&
     &           rho,u,p,itype,dt)

!c----------------------------------------------------------------------
!c   Subroutine to determine the information of virtual particles
!c   Here only the Monaghan type virtual particles for the 2D shear
!c   cavity driven problem are generated.
!c     itimestep : Current time step                                 [in]
!c     ntotal : Number of particles                                  [in]
!c     nvirt  : Number of virtual particles                         [out]
!c     hsml   : Smoothing Length                                 [in|out]
!c     mass   : Particle masses                                  [in|out]
!c     x      : Coordinates of all particles                     [in|out]
!c     vx     : Velocities of all particles                      [in|out]
!c     rho    : Density                                          [in|out]
!c     u      : internal energy                                  [in|out]
!c     itype   : type of particles                               [in|out]

      implicit none
      include 'param.inc'
      integer itimestep, ntotal, nvirt, itype(maxn)
      double precision hsml(maxn),mass(maxn),x(dim,maxn),vx(dim,maxn),&
     &                 rho(maxn), u(maxn), p(maxn),dt
      integer i, j, d, im, mp
      double precision xl, dx, v_inf
      double precision  time
      CHARACTER(LEN=80) :: FILENAME,a

      if (vp_input) then

        open(1,file="C:/Users/admin/Desktop/SPH/yunyong/lanjie2.csv")
        read(1,*) nvirt
        do j = 1, nvirt
          i = ntotal + j

     read(1,*)im, (x(d, i),d = 1, dim)
        enddo
        close(1)
	  do i = 1, nvirt
	  rho (ntotal + i) = 2000.
	  mass(ntotal + i) = rho (ntotal + i) *0.0001
	  p(ntotal + i) = 0.
	  u(ntotal + i) = 357.1
	  itype(ntotal + i) = -3
	  hsml(ntotal + i) = 0.5
        enddo

	else

	nvirt =  0
    mp = 50
	xl =  0.02
	dx = xl / mp
	v_inf=0.!-0.05

!!c     Monaghan type virtual particle on the Upper side
!
!      do i = 1,mp+1
!   	  nvirt = nvirt+1
!	  x(1, ntotal + nvirt) = 0.06-(i-1)*dx
!          x(2, ntotal + nvirt) = 0.076-dx+v_inf*dt*itimestep-dx
!          vx(1, ntotal + nvirt) = 0
!	  vx(2, ntotal + nvirt) = v_inf
!        enddo
!              do i = 1,mp+1
!   	  nvirt = nvirt+1
!	  x(1, ntotal + nvirt) = 0.06-(i-1)*dx
!          x(2, ntotal + nvirt) = 0.076-dx+v_inf*dt*itimestep-dx+dx
!          vx(1, ntotal + nvirt) = 0
!	  vx(2, ntotal + nvirt) = v_inf
!        enddo
!
!!c     Monaghan type virtual particle on the Lower side
!
!        do i = 1, mp+1
!   	  nvirt = nvirt + 1
!	  x(1, ntotal + nvirt) = 0.06-(i-1)*dx
!          x(2, ntotal + nvirt) = 0.024+dx+dx
!          vx(1, ntotal + nvirt) = 0.
!	  vx(2, ntotal + nvirt) =0
!        enddo
!               do i = 1, mp+1
!   	  nvirt = nvirt + 1
!	  x(1, ntotal + nvirt) = 0.06-(i-1)*dx
!          x(2, ntotal + nvirt) = 0.024+dx+dx-dx
!          vx(1, ntotal + nvirt) = 0.
!	  vx(2, ntotal + nvirt) =0
!        enddo
!
!	do i = 1, nvirt
!	  rho (ntotal + i) = 2690
!	  mass(ntotal + i) = rho (ntotal + i) * dx * dx
!	  p(ntotal + i) = 0.
!	  u(ntotal + i) = 357.1
!	  itype(ntotal + i) = -3
!	  hsml(ntotal + i) = dx
!        enddo

      endif
 if (itimestep==10) then
  WRITE(a,'(i6)') itimestep
        open(13,file="data/"//trim(adjustl(a))//".txt")!,position="append")
         write(13,*)"N,x,y"
       do i = ntotal + 1, ntotal + nvirt
          write(13,1001) i, (x(d, i), d=1,dim)
        enddo
1001    format(I6, 2(",", e14.8))

        close(13)
        endif
      end



!subroutine virt_part(itimestep, ntotal,nvirt,hsml,mass,x,vx,&
!     &           rho,u,p,itype,dt)
!
!!c----------------------------------------------------------------------
!!c   Subroutine to determine the information of virtual particles
!!c   Here only the Monaghan type virtual particles for the 2D shear
!!c   cavity driven problem are generated.
!!c     itimestep : Current time step                                 [in]
!!c     ntotal : Number of particles                                  [in]
!!c     nvirt  : Number of virtual particles                         [out]
!!c     hsml   : Smoothing Length                                 [in|out]
!!c     mass   : Particle masses                                  [in|out]
!!c     x      : Coordinates of all particles                     [in|out]
!!c     vx     : Velocities of all particles                      [in|out]
!!c     rho    : Density                                          [in|out]
!!c     u      : internal energy                                  [in|out]
!!c     itype   : type of particles                               [in|out]
!
!      implicit none
!      include 'param.inc'
!      integer itimestep, ntotal, nvirt, itype(maxn)
!      double precision hsml(maxn),mass(maxn),x(dim,maxn),vx(dim,maxn),&
!     &                 rho(maxn), u(maxn), p(maxn),dt
!      integer i, j, d, im, mp
!      double precision xl, dx, v_inf
!      double precision  time
!      CHARACTER(LEN=80) :: FILENAME,a
!
!      if (vp_input) then
!
!        open(1,file="C:/Users/admin/Desktop/SPH/yunyong/lanjie2.csv")
!        read(1,*) nvirt
!        do j = 1, nvirt
!          i = ntotal + j
!
!     read(1,*)im, (x(d, i),d = 1, dim)
!        enddo
!        close(1)
!	  do i = 1, nvirt
!	  rho (ntotal + i) = 2000.
!	  mass(ntotal + i) = rho (ntotal + i) *0.0001
!	  p(ntotal + i) = 0.
!	  u(ntotal + i) = 357.1
!	  itype(ntotal + i) = -3
!	  hsml(ntotal + i) = 0.5
!        enddo
!
!	else
!
!	nvirt =  0
!    mp = 120
!	xl =  0.06
!	dx = xl / mp
!	v_inf=-0.2
!
!!c     Monaghan type virtual particle on the Upper side
!
!      do i = 1,mp+1
!   	  nvirt = nvirt+1
!	  x(1, ntotal + nvirt) = -0.005+(i-1)*dx+v_inf*dt*itimestep
!          x(2, ntotal + nvirt) = 0.05+5.e-4
!          vx(1, ntotal + nvirt) = 0
!	  vx(2, ntotal + nvirt) = v_inf
!        enddo
!
!!c     Monaghan type virtual particle on the Lower side
!
!        do i = 1, mp+1
!   	  nvirt = nvirt + 1
!	  x(1, ntotal + nvirt) = -0.005+(i-1)*dx
!          x(2, ntotal + nvirt) = -0.05-5.e-4
!          vx(1, ntotal + nvirt) = 0.
!	  vx(2, ntotal + nvirt) =0
!        enddo
!!
!!!!c     Monaghan type virtual particle on the Left side
!!
!!        do i = 1,3
!!   	  nvirt = nvirt + 1
!!	  x(1, ntotal + nvirt) = -0.0015
!!          x(2, ntotal + nvirt) = -0.05-5.e-4+i*dx
!!          vx(1, ntotal + nvirt) = 0.
!!	  vx(2, ntotal + nvirt) = 0.
!!        enddo
!!        do i = 1,3
!!   	  nvirt = nvirt + 1
!!	  x(1, ntotal + nvirt) = 0.0495
!!          x(2, ntotal + nvirt) = -0.05-5.e-4+i*dx
!!          vx(1, ntotal + nvirt) = 0.
!!	  vx(2, ntotal + nvirt) = 0.
!!        enddo
!!!
!!!!c     Monaghan type virtual particle on the Right side
!!
!!        do i = 1,3
!!   	  nvirt = nvirt + 1
!!	  x(1, ntotal + nvirt) = -0.0015
!!          x(2, ntotal + nvirt) = 0.05+5.e-4
!!          vx(1, ntotal + nvirt) = 0.
!!	  vx(2, ntotal + nvirt) = 0.
!!        enddo
!!        do i = 1,3
!!   	  nvirt = nvirt + 1
!!	  x(1, ntotal + nvirt) = 0.0495
!!          x(2, ntotal + nvirt) = 0.05+5.e-4
!!          vx(1, ntotal + nvirt) = 0.
!!	  vx(2, ntotal + nvirt) = 0.
!!        enddo
!
!	do i = 1, nvirt
!	  rho (ntotal + i) = 2372
!	  mass(ntotal + i) = rho (ntotal + i) * dx * dx
!	  p(ntotal + i) = 0.
!	  u(ntotal + i) = 357.1
!	  itype(ntotal + i) = -3
!	  hsml(ntotal + i) = dx
!        enddo
!
!      endif
! if (itimestep==100) then
!  WRITE(a,'(i6)') itimestep
!        open(13,file="data/"//trim(adjustl(a))//".txt")!,position="append")
!         write(13,*)"N,x,y"
!       do i = ntotal + 1, ntotal + nvirt
!          write(13,1001) i, (x(d, i), d=1,dim)
!        enddo
!1001    format(I6, 2(",", e14.8))
!
!        close(13)
!        endif
!      end
