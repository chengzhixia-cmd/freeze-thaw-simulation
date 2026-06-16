
subroutine time_integration(x,vx, mass, rho, p, u, c, s, e, itype, &
     &hsml, ntotal,ntotal1,ntotal2,ntotal3, maxtimestep, dt,EE,miu,&
     gxx,gyy,coh,fai,KL,wd,st,stype,dtype)

!c----------------------------------------------------------------------
!c      x-- coordinates of particles                       [input/output]
!c      vx-- velocities of particles                       [input/output]
!c      mass-- mass of particles                                  [input]
!c      rho-- dnesities of particles                       [input/output]
!c      p-- pressure  of particles                         [input/output]
!c      u-- internal energy of particles                   [input/output]
!c      c-- sound velocity of particles                          [output]
!c      s-- entropy of particles, not used here                  [output]
!c      e-- total energy of particles                            [output]
!c      itype-- types of particles                               [input]
!c           =1   ideal gas
!c           =2   water
!c           =3   tnt
!c      hsml-- smoothing lengths of particles              [input/output]
!c      ntotal-- total particle number                            [input]
!c      maxtimestep-- maximum timesteps                           [input]
!c      dt-- timestep                                             [input]
!c      EE-- elstic module                                        [input]
!c      miu--boso ratio                                           [input]

      implicit none
      include 'param.inc'

      integer itype(maxn), ntotal, ntotal1,ntotal2,ntotal3,maxtimestep,dtype(maxn)
      double precision x(dim, maxn), vx(dim, maxn), mass(maxn), &
     &       rho(maxn), p(maxn), u(maxn), c(maxn), s(maxn), e(maxn), &
     &       hsml(maxn), dt,EE(maxn),miu(maxn)
      integer i, j, k, itimestep, d, current_ts, nstart,stype(maxn)
      double precision  x_min(dim, maxn), v_min(dim, maxn), u_min(maxn),&
     &       rho_min(maxn), dx(dim,maxn), dvx(dim, maxn), du(maxn),  &
     &       drho(maxn),  av(dim, maxn), ds(maxn), sigxx(maxn), sigyy(maxn), sigzz(maxn),&
     &   sigxy(maxn), sigxz(maxn), sigyz(maxn),&
     &       t(maxn), tdsdt(maxn),txx_min(maxn),txx(maxn),txy_min(maxn),txy(maxn),&
             txz_min(maxn),txz(maxn),tyy_min(maxn),tyy(maxn),tyz_min(maxn),&
             tyz(maxn),tzz_min(maxn),tzz(maxn),detxx(maxn), detyy(maxn),&
     &       detzz(maxn), detxy(maxn), detxz(maxn), detyz(maxn),hxx(maxn),hyy(maxn),hxy(maxn),he,je
      double precision  time, temp_rho, temp_u,gxx(maxn),gyy(maxn),sumgyy(maxn),sumtyy(maxn), sumptyy(maxn), av_wd(maxn)
    doubleprecision coh(maxn),fai(maxn),sig1(maxn),sig3(maxn),sig(maxn),tao(maxn),mi,sigc,gxy(maxn),KL(maxn),&
    ax(dim,maxn),zongweiyi(maxn),chuweiyi(dim, maxn),wd(maxn),wd_min(maxn),dwddt(maxn),&
    ks(dim,maxn),WP(maxn),dxx,st(maxn),dhdt(maxn),st_min(maxn),damage_index(maxn),vxz(maxn)
      integer m ,sfs,jfs,cfs
      ! 在程序变量声明部分添加以下变量
integer, parameter :: CYCLE_DURATION = 10000   ! 单个完整循环的总时间步数
integer, parameter :: NEG_DURATION = CYCLE_DURATION / 2  ! 负半周期持续时间
integer, parameter :: POS_DURATION = CYCLE_DURATION / 2  ! 正半周期持续时间
integer, parameter :: MAX_CYCLES = 160         ! 最大循环次数
integer :: current_cycle      ! 当前循环次数
integer :: cycle_position     ! 当前循环中的位置

      CHARACTER(LEN=80) :: FILENAME,a
      integer istatus1,istatus2,istatus5,istatus3,istatus4,istatus6,istatus7
      character( len=56 ) name1,name2,name3

      nstart = 0
      current_ts = 0
      name1='storage1'
      !istatus1=system( "Md "//trim( name ) ) !建立文件夹
      istatus2=CHDIR( trim( name1 ) ) !定位文件夹
        WRITE(a,'(e12.6)') time
        WRITE(FILENAME,*) trim(adjustl("0"))//".txt"
        open(13,file=FILENAME)!,position="append")
!         write(13,*)"x,y,z,vx,vy,vz,ax,ay,az,sig1,sig3,sig,tao"
          do i=1,ntotal
            WP(i)=1000*10.*st(i)
            write(13,130) x(1,i),x(2,i),0.0,vx(1,i),vx(2,i),0.0,dvx(1,i),dvx(2,i),0.0,coh(i),sigyy(i),sigxx(i),&
                           sig1(i),sig3(i),x(1,i)-chuweiyi(1,i),x(2,i)-chuweiyi(2,i),zongweiyi(i),dtype(i)+1.,sigxy(i),&
                           itype(i)+1.,wd(i),i*1.,0.0,0.0,damage_index(i),stype(i)+1.
          end do
          istatus5=CHDIR( ".." )
!     The stress tensor for the simulation：
      do i = 1, ntotal
        sigxx(i) = 0.e0
        sigyy(i) = 0.e0
        sigzz(i) = 0.e0
        sigxy(i) = 0.e0
        sigxz(i) = 0.e0
        sigyz(i) = 0.e0
        txx(i) = 0.e0
        tyy(i) = 0.e0
        tzz(i) = 0.e0
        txy(i) = 0.e0
        txz(i) = 0.e0
        tyz(i) = 0.e0
        do d = 1, dim
          av(d, i) = 0.
        enddo
      enddo
      do itimestep = nstart+1, nstart+maxtimestep

        current_ts=current_ts+1
        if (mod(itimestep,print_step).eq.0) then
         write(*,*)'______________________________________________'
         write(*,*)'  current number of time step =',&
     &           itimestep,'     current time=', real(time+dt)
         write(*,*)'______________________________________________'
        endif

!c     If not first time step, then update thermal energy, density and
!c     velocity half a time step
        if (itimestep .ne. 1) then
          do i = 1, ntotal
            u_min(i) = u(i)

            temp_u=0.
		    txx_min(i) = txx(i)
		    txy_min(i) = txy(i)
		    txz_min(i) = txz(i)
		    tyy_min(i) = tyy(i)
		    tyz_min(i) = tyz(i)
		    tzz_min(i) = tzz(i)
	    if (dim.eq.1) temp_u=-nsym*p(i)*vx(1,i)/x(1,i)/rho(i)
            u(i) = u(i) + (dt/2.)* (du(i)+temp_u)
            if(u(i).lt.0)  u(i) = 0.
            txx(i) = txx(i) + detxx(i) * (dt/2.)
		    txy(i) = txy(i) + detxy(i) * (dt/2.)
		    txz(i) = txz(i) + detxz(i) * (dt/2.)
		    tyy(i) = tyy(i) + detyy(i) * (dt/2.)
		    tyz(i) = tyz(i) + detyz(i) * (dt/2.)
		    tzz(i) = tzz(i) + detzz(i) * (dt/2.)
            if (.not.summation_density) then
              rho_min(i) = rho(i)
                wd_min(i) = wd(i)
                st_min(i) = st(i)
	             temp_rho=0.
	      if (dim.eq.1) temp_rho=-nsym*rho(i)*vx(1,i)/x(1,i)

              rho(i) = rho(i) +(dt/2.)*( drho(i)+ temp_rho)

            endif

              wd(i) = wd(i) +(dt/2.)*dwddt(i)
              st(i) = st(i) +(dt/2.)*dhdt(i)
           if(wd(i)<=-20.)then
              wd(i)=-20.
              elseif(wd(i)>=20.)then
              wd(i)=20.
              endif
!! 冻结
!if (itimestep >= 10000) then
!!    if(stype(i)==2)then
!                wd(i) = -28.0
!!    endif
!endif

! 在粒子循环中的代码
!if (stype(i) == 2) then
    ! 计算当前循环信息
    current_cycle = (itimestep - 1) / CYCLE_DURATION + 1
    cycle_position = mod(itimestep - 1, CYCLE_DURATION) + 1

    ! 检查是否在有效循环范围内
    if (current_cycle <= MAX_CYCLES) then
        ! 根据循环位置设置载荷
        if (cycle_position <= NEG_DURATION) then
            wd(i) = -20.0   ! 负半周期（冻结）
        else
            wd(i) = 20.0    ! 正半周期（融化）
        end if
    else
        ! 超出循环次数后的处理（可选）
        wd(i) = 0.0         ! 停止加载
    end if
!end if

            do d = 1, dim
              v_min(d, i) = vx(d, i)
              if(dtype(i)==2 .or. dtype(i)==3  )then
                vx(d, i) = vx(d, i)+ (dt/2.)*dvx(d, i)
              else
                vx(d, i) = vx(d, i)+ (dt/2.)*dvx(d, i)
              end if
            enddo

          enddo

        endif
!
!c---  Definition of variables out of the function vector:

        call single_step(itimestep, dt, ntotal,ntotal1,ntotal2,ntotal3,hsml, mass, x, vx,&
     &           u, s,rho, p, t, tdsdt, dx, dvx, du, ds, drho,itype, av,&
     &           sigxx, sigyy, sigzz, sigxy, sigxz, sigyz, txx, tyy, &
     &           tzz, txy, txz, tyz, detxx, detxy, detxz, detyy, detyz,&
     &           detzz,coh,fai,sig1,sig3,sig,tao,EE,miu,gxx,gyy,gxy,KL,&
                 ax,wd,dwddt,st,dhdt,ks,stype,damage_index,dtype,av_wd)


        if (itimestep .eq. 1) then

          do i=1,ntotal
            temp_u=0.
   	    if (dim.eq.1) temp_u=-nsym*p(i)*vx(1,i)/x(1,i)/rho(i)
            u(i) = u(i) + (dt/2.)*(du(i) + temp_u)
            if(u(i).lt.0)  u(i) = 0.
            txx(i) = txx(i) + detxx(i) * (dt/2.)
		          txy(i) = txy(i) + detxy(i) * (dt/2.)
		          txz(i) = txz(i) + detxz(i) * (dt/2.)
		          tyy(i) = tyy(i) + detyy(i) * (dt/2.)
		          tyz(i) = tyz(i) + detyz(i) * (dt/2.)
		          tzz(i) = tzz(i) + detzz(i) * (dt/2.)
            if (.not.summation_density ) then
	      temp_rho=0.
	      if (dim.eq.1) temp_rho=-nsym*rho(i)*vx(1,i)/x(1,i)
              rho(i) = rho(i) + (dt/2.)* (drho(i)+temp_rho)


            endif
              wd(i) = wd(i) +(dt/2.)*dwddt(i)+av_wd(i)
           if(wd(i)<=-20.)then
              wd(i)=-20.
              elseif(wd(i)>=20.)then
              wd(i)=20.
              endif
              st(i) = st(i) +(dt/2.)*dhdt(i)

! 在粒子循环中的代码
!if (stype(i) == 2) then
    ! 计算当前循环信息
    current_cycle = (itimestep - 1) / CYCLE_DURATION + 1
    cycle_position = mod(itimestep - 1, CYCLE_DURATION) + 1

    ! 检查是否在有效循环范围内
    if (current_cycle <= MAX_CYCLES) then
        ! 根据循环位置设置载荷
        if (cycle_position <= NEG_DURATION) then
            wd(i) = -20.0   ! 负半周期（冻结）
        else
            wd(i) = 20.0    ! 正半周期（融化）
        end if
    else
        ! 超出循环次数后的处理（可选）
        wd(i) = 0.0         ! 停止加载
    end if
!end if
            do d = 1, dim

                if(dtype(i)==2 .or. dtype(i)==3  )then
                    vx(d, i) = vx(d, i) + (dt/2.) * dvx(d, i)
                else
                    vx(d, i) = vx(d, i) + (dt/2.) * dvx(d, i) + av(d, i)
                end if
              x(d, i) = x(d, i) + dt * vx(d, i)
              chuweiyi(d,i)=x(d, i)
            enddo
          enddo

        else

          do i=1,ntotal
            temp_u=0.
	    if (dim.eq.1) temp_u=-nsym*p(i)*vx(1,i)/x(1,i)/rho(i)
            u(i) = u_min(i) + dt*(du(i)+temp_u)
            if(u(i).lt.0)  u(i) = 0.
            txx(i) = txx(i) + detxx(i) * (dt)
		          txy(i) = txy(i) + detxy(i) * (dt)
		          txz(i) = txz(i) + detxz(i) * (dt)
		          tyy(i) = tyy(i) + detyy(i) * (dt)
		          tyz(i) = tyz(i) + detyz(i) * (dt)
		          tzz(i) = tzz(i) + detzz(i) * (dt)
            if (.not.summation_density ) then
              temp_rho=0.
	      if (dim.eq.1) temp_rho=-nsym*rho(i)*vx(1,i)/x(1,i)
              rho(i) = rho_min(i) + dt*(drho(i)+temp_rho)

            endif
              wd(i) = wd_min(i) +(dt/2.)*dwddt(i)+av_wd(i)
           if(wd(i)<=-20.)then
              wd(i)=-20.
              elseif(wd(i)>=20.)then
              wd(i)=20.
              endif
              st(i) = st_min(i) +(dt/2.)*dhdt(i)

! 在粒子循环中的代码
!if (stype(i) == 2) then
    ! 计算当前循环信息
    current_cycle = (itimestep - 1) / CYCLE_DURATION + 1
    cycle_position = mod(itimestep - 1, CYCLE_DURATION) + 1

    ! 检查是否在有效循环范围内
    if (current_cycle <= MAX_CYCLES) then
        ! 根据循环位置设置载荷
        if (cycle_position <= NEG_DURATION) then
            wd(i) = -20.0   ! 负半周期（冻结）
        else
            wd(i) = 20.0    ! 正半周期（融化）
        end if
    else
        ! 超出循环次数后的处理（可选）
        wd(i) = 0.0         ! 停止加载
    end if
!end if
!! 冻结
!if (itimestep >= 10000) then
!!    if(stype(i)==2)then
!                wd(i) = -28.0
!!    endif
!endif

            do d = 1, dim

                if(dtype(i)==2 .or. dtype(i)==3  )then
                   vx(d, i) = v_min(d, i) + dt * dvx(d, i)
                else
                    vx(d, i) = v_min(d, i) + dt * dvx(d, i) + av(d, i)
                end if
              x(d, i) = x(d, i) + dt * vx(d, i)
            enddo
          enddo

        endif

        time = time + dt

!	if (mod(itimestep,save_step).eq.0) then
!          call output(x, vx, mass, rho, p, u, c, itype, hsml, ntotal)
!	endif

        if (mod(itimestep,print_step).eq.0) then
          write(*,*)
          write(*,101)'x','y','velocity-x','velocity-y','dvx','dvy'
          write(*,100)x(1,moni_particle),x(2,moni_particle),&
                    vx(1,moni_particle),vx(2,moni_particle), &
                    dvx(1,moni_particle),dvx(2,moni_particle)
        endif

101     format(1x,6(2x,a12))
100     format(1x,6(2x,e12.6))
        if (mod(itimestep,print_step).eq.0 ) then

        istatus2=CHDIR( trim( name1 ) ) !定位文件夹istatus2=CHDIR( trim( name ) ) !定位文件夹
        if(itimestep>=000 )then
        WRITE(a,'(i6)') itimestep
        WRITE(FILENAME,*) trim(adjustl(a)),".txt"

        open(13,file=FILENAME)!,position="append")
!         write(13,*)"x,y,z,vx,vy,vz,ax,ay,az,sig1,sig3,sig,tao"

          do i=1,ntotal
             zongweiyi(i)=((x(1,i)-chuweiyi(1,i))**2+(x(2,i)-chuweiyi(2,i))**2)**0.5
             WP(i)=1000*10.*st(i)
            write(13,130) x(1,i),x(2,i),0.0,vx(1,i),vx(2,i),0.0,dvx(1,i),dvx(2,i),0.0,coh(i),sigyy(i),sigxx(i),&
                           sig1(i),sig3(i),x(1,i)-chuweiyi(1,i),x(2,i)-chuweiyi(2,i),zongweiyi(i),dtype(i)+1.,sigxy(i),&
                           itype(i)+1.,wd(i),i*1.,0.0,0.0,damage_index(i),stype(i)+1.
            vxz(i)=(vx(1,i)**2+vx(2,i)**2)**0.5
          end do
           end if
      istatus5=CHDIR( ".." )
          sfs=0
          jfs=0
          cfs=0
      name2='monitor data/'
      istatus3=CHDIR( trim( name2 ) )
       open(20,file="moniter_line.txt")


!最小主应力
            write(20,1001)itimestep*dt,sig3(14527),sig3(14526),sig3(14525),sig3(14524),sig3(14523),&
                           sig3(14522),sig3(14521),sig3(14520),sig3(14519),sig3(14518),sig3(14517),&
                           sig3(14516),sig3(14515),sig3(14514),sig3(14513)
!            write(22,1001)itimestep*dt*10, sfs/(24200-sum(joint_particles))
      istatus4=CHDIR( ".." )
endif
      name3='monitor data/'
      istatus6=CHDIR( trim( name3 ) )
       open(21,file="moniter_point.txt")

!最小主应力
            write(21,1003)itimestep*dt,sig3(14520)
      istatus7=CHDIR( ".." )

130     format(e14.8,26(","e14.8))
1001     format(e14.8,30(","e14.8))
1002     format(e14.8,",",i6,2(","i6),","e14.8)
1003     format(e14.8,2(","e14.8))
      enddo
      nstart=current_ts
        close(13)
       close(20)
       close(21)
!       close(22)
!       close(23)
!       close(24)
      end
