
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
      integer :: slope_flag(maxn)  ! 0=基座, 1=斜坡, 2=坡顶
            ! ==== 房屋冲击力、损伤、能量监测 ====
      logical :: is_house(maxn), is_house_facade(maxn)
      double precision :: x_house_max, hsml_min_house, dxh_facade
      double precision :: F_impact_total, F_impact_mean,current_impact_force
      double precision :: dmg_sum_house, dmg_mean_house
      double precision :: dmg_sum_facade, dmg_mean_facade
      double precision :: KE_house, IE_house, E_house_total, vmag2
      integer :: n_house, n_facade
      double precision :: energy_conversion_rate,kinetic_energy_gain,total_input_energy
      double precision ::  dmg_max_house
      integer :: n_damaged_house, n_damaged_facade
      double precision :: damage_threshold,current_force,f_impact_increase,impact_increase_threshold,&
      initial_f_impact_total,initial_single_force,contact_damage_ratio_threshold
      ! 在变量声明部分添加
double precision :: initial_vx(maxn), initial_vy(maxn), initial_vz(maxn)
double precision :: KE_impact_induced, delta_vx, delta_vy, delta_vz, delta_vmag2
double precision :: impact_induced_velocity_x, impact_induced_velocity_y, impact_induced_velocity_mag
double precision :: total_house_mass
double precision ::  impact_work_increment, impact_force_x, displacement_increment
logical :: contact_detected
double precision :: contact_threshold, min_distance
integer :: n_contact_particles,impact_force,total_impact_force
! 声明变量类型（根据错误信息补充）
real :: contact_distance,vertical_tolerance   ! 接触距离
real :: distance            ! 距离
real :: diff_x, diff_y                  ! y方向增量
integer :: min_contact_particles  ! 最小接触粒子数
real :: vertical_toleases   ! 垂直容差（根据变量名推测）
double precision ::  damage_ratio, complete_damage_ratio,current_damage,contact_distance_threshold,impact_force_threshold
integer ::  n_completely_damaged
double precision :: contact_ax_min(dim, maxn)  ! 添加这一行

            ! --- 能量监测辅助变量（新增） ---
      double precision :: initial_KE_house, initial_IE_house, initial_E_house_total
      double precision :: prev_E_house_total, cumulative_dissipated
      double precision :: deltaKE, deltaIE, energy_loss_step
      save initial_KE_house, initial_IE_house, initial_E_house_total
      save prev_E_house_total, cumulative_dissipated

      !滑动过程中停止温度循环
logical :: sliding_started
double precision :: wd_sliding_start(maxn)
save sliding_started, wd_sliding_start
integer, parameter :: SLIDE_STEP_START = 70000   ! 启滑判定步数
logical :: slide_snap_done
save slide_snap_done
double precision :: wd_half(maxn)

      ! 在程序变量声明部分添加以下变量
integer, parameter :: CYCLE_DURATION = 20000   ! 单个完整循环的总时间步数
integer, parameter :: NEG_DURATION = CYCLE_DURATION / 2  ! 负半周期持续时间
integer, parameter :: POS_DURATION = CYCLE_DURATION / 2  ! 正半周期持续时间
integer, parameter :: MAX_CYCLES = 160         ! 最大循环次数
integer :: current_cycle      ! 当前循环次数
integer :: cycle_position     ! 当前循环中的位置

      CHARACTER(LEN=80) :: FILENAME,a
      integer istatus1,istatus2,istatus5,istatus3,istatus4
      character( len=56 ) name1,name2

      nstart = 0
      current_ts = 0
                  sliding_started = .false.
      do i = 1, maxn
          wd_sliding_start(i) = 0.d0
      enddo
        slide_snap_done = .false.
      name1='storage1'
      !istatus1=system( "Md "//trim( name ) ) !建立文件夹
      istatus2=CHDIR( trim( name1 ) ) !定位文件夹
        WRITE(a,'(e12.6)') time
        WRITE(FILENAME,*) trim(adjustl("0"))//".txt"
        open(13,file=FILENAME)!,position="append")
!         write(13,*)"x,y,z,vx,vy,vz,ax,ay,az,sig1,sig3,sig,tao"
          do i=1,ntotal
            WP(i)=1000*10.*st(i)
            write(13,130) x(1,i),x(2,i),0.0,vx(1,i),vx(2,i),0.0&
            ,dvx(1,i),dvx(2,i),0.0,KL(i),sigxx(i),sigxy(i),sig3(i),sig1(i)&
             ,itype(i)+1.,stype(i)+1.,0.0,coh(i),dtype(i)+1.,wd(i),damage_index(i)
!            rho(i),p(i),coh(i),fai(i)!,u(i)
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
        damage_index(i) = 0.0d0
        do d = 1, dim
          av(d, i) = 0.
        enddo
        do d = 1, dim
          contact_ax(d,i) = 0.d0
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
             ! ====== 在第 36000 步，用“半步更新后的当下温度”做一次性快照并启动滑动 ======
if (itimestep == SLIDE_STEP_START .and. .not. slide_snap_done) then
    ! 先对所有粒子计算本步的半步温度（与原来 wd 半步更新公式一致，并做限幅）
    do i = 1, ntotal
        wd_half(i) = wd(i) + (dt/2.d0) * dwddt(i)+ av_wd(i)
        if (wd_half(i) < -10.d0) wd_half(i) = -10.d0
        if (wd_half(i) >  10.d0) wd_half(i) =  10.d0
    end do

    ! 用半步温度做快照，作为“滑动后的固定温度”
    do i = 1, ntotal
        wd_sliding_start(i) = wd_half(i)
    end do

    sliding_started  = .true.
    slide_snap_done  = .true.
endif
          do i = 1, ntotal

         ! 保存 contact_ax 的中间值
            do d = 1, dim
              contact_ax_min(d,i) = contact_ax(d,i)
            enddo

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
        if (sliding_started .and. slide_snap_done .and. stype(i)==3 ) then
         ! 启滑后的步（含第 36000 步的剩余计算）：直接使用冻结温度
             wd(i) = wd_sliding_start(i)
        else
              wd(i) = wd(i) +(dt/2.)*dwddt(i)
              if(wd(i)<=-10)then
              wd(i)=-10
              elseif(wd(i)>=10)then
              wd(i)=10.
              endif
        endif
!              if(itimestep==240000)then
!                wd(i)=-10.
!              end if
!              if(itimestep==480000)then
!                wd(i)=10.
!              end if
!              if(itimestep==720000)then
!                wd(i)=-10.
!              end if
!              if(itimestep==960000)then
!                wd(i)=10.
!              end if
!              if(itimestep==120000)then
!                wd(i)=-10.
!              end if
!              if(itimestep==144000)then
!                wd(i)=10.
!              end if
!              if(itimestep==168000)then
!                wd(i)=-10.
!              end if
!              if(itimestep==192000)then
!                wd(i)=10.
!              end if

              st(i) = st(i) +(dt/2.)*dhdt(i)
              !渗透边界
!        if (stype(i)==1)then
!              if (st(i)<=2000)then
!               st(i)=itimestep*0.2
!               else
!               st(i)=2000
!               endif
!
!        endif
! 在粒子循环中的代码
if (stype(i) == 3) then
     if (.not. sliding_started) then
        ! 滑动前：继续冻融循环
    ! 计算当前循环信息
    current_cycle = (itimestep - 1) / CYCLE_DURATION + 1
    cycle_position = mod(itimestep - 1, CYCLE_DURATION) + 1

    ! 检查是否在有效循环范围内
    if (current_cycle <= MAX_CYCLES) then
        ! 根据循环位置设置载荷
        if (cycle_position <= NEG_DURATION) then
            wd(i) = -10.0   ! 负半周期（冻结）
        else
            wd(i) = 10.0    ! 正半周期（融化）
        end if
    else
        ! 超出循环次数后的处理（可选）
        wd(i) = 0.0         ! 停止加载
    end if
        else
        ! 滑动后：使用滑动开始时的温度
        wd(i) = wd_sliding_start(i)
    end if
end if
            do d = 1, dim
              v_min(d, i) = vx(d, i)
              if(dtype(i)==2 .or. dtype(i)==3  )then
                   vx(d, i) = vx(d, i)+ (dt/2.)*dvx(d, i)
                else
               vx(d, i) = vx(d, i) + (dt/2.)*dvx(d, i)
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
                 ax,wd,dwddt,st,dhdt,ks,stype,damage_index,dtype,av_wd,contact_ax)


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
            if (sliding_started .and. slide_snap_done .and. stype(i)==3 ) then
         ! 启滑后的步（含第 36000 步的剩余计算）：直接使用冻结温度
             wd(i) = wd_sliding_start(i)
            else
        !未启滑的步
              wd(i) = wd(i) +(dt/2.)*dwddt(i)+av_wd(i)
           if(wd(i)<=-10)then
              wd(i)=-10
              elseif(wd(i)>=10)then
              wd(i)=10.
              endif
            endif
              st(i) = st(i) +(dt/2.)*dhdt(i)

!        if (stype(i)==1)then
!              if (st(i)<=2000)then
!               st(i)=itimestep*0.2
!               else
!               st(i)=2000
!               endif
!!                wd(i)=20.
!        endif
! 在粒子循环中的代码
if (stype(i) == 3) then
    if (.not. sliding_started) then

    ! 计算当前循环信息
    current_cycle = (itimestep - 1) / CYCLE_DURATION + 1
    cycle_position = mod(itimestep - 1, CYCLE_DURATION) + 1

    ! 检查是否在有效循环范围内
    if (current_cycle <= MAX_CYCLES) then
        ! 根据循环位置设置载荷
        if (cycle_position <= NEG_DURATION) then
            wd(i) = -10.0   ! 负半周期（冻结）
        else
            wd(i) = 10.0    ! 正半周期（融化）
        end if
    else
        ! 超出循环次数后的处理（可选）
        wd(i) = 0.0         ! 停止加载
    end if
    else
            ! 滑动后：使用滑动开始时的温度
        wd(i) = wd_sliding_start(i)
    end if
end if

            do d = 1, dim

                                   if(dtype(i)==2 .or. dtype(i)==3  )then
                   vx(d, i) =  vx(d, i) + (dt/2.) * dvx(d, i)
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
             if(wd(i)<=-10)then
              wd(i)=-10
              elseif(wd(i)>=10)then
              wd(i)=10.
              endif
              st(i) = st_min(i) +(dt/2.)*dhdt(i)
              !渗透边界
!        if (stype(i)==1)then
!              if (st(i)<=2000)then
!               st(i)=itimestep*0.2
!               else
!               st(i)=2000
!               endif
!!                wd(i)=20.
!        endif
!if(stype(i)==3)then
!   if(itimestep<=100000)then
!            wd(i)=-10.
!        if(itimestep<=1920000)then
!            wd(i)=10.
!            if(itimestep<=168000)then
!                wd(i)=-10.
!        if(itimestep<=144000)then
!            wd(i)=10.
!            if(itimestep<=120000)then
!                wd(i)=-10.
!        if(itimestep<=96000)then
!            wd(i)=10.
!            if(itimestep<=72000)then
!                wd(i)=-10.
!    if(itimestep<=48000)then
!      wd(i)=10.
!      if(itimestep<=24000)then
!        wd(i)=-10.
!                if(itimestep<=6000)then
!                    wd(i)=-10.
!                end if
!            end if
!      end if
!      end if
!      end if
!      end if
!        end if
!      end if
!    end if
!end if


! 在粒子循环中的代码
if (stype(i) == 3) then
     if (.not. sliding_started) then
        ! 滑动前：继续冻融循环
    ! 计算当前循环信息
    current_cycle = (itimestep - 1) / CYCLE_DURATION + 1
    cycle_position = mod(itimestep - 1, CYCLE_DURATION) + 1

    ! 检查是否在有效循环范围内
    if (current_cycle <= MAX_CYCLES) then
        ! 根据循环位置设置载荷
        if (cycle_position <= NEG_DURATION) then
            wd(i) = -10.0   ! 负半周期（冻结）
        else
            wd(i) = 10.0    ! 正半周期（融化）
        end if
    else
        ! 超出循环次数后的处理（可选）
        wd(i) = 0.0         ! 停止加载
    end if
    else
   ! 滑动后：使用滑动开始时的温度
     wd(i) = wd_sliding_start(i)
    end if
end if


!               write(*,*),1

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
            write(13,130)x(1,i),x(2,i),x(3,i),vx(1,i),vx(2,i),vx(3,i),dvx(1,i),dvx(2,i),dvx(3,i),&
            KL(i),sigxx(i),sigxy(i),sig3(i),sig1(i),&
            itype(i)+1.,stype(i)+1.,zongweiyi(i),coh(i),dtype(i)+1.,wd(i),damage_index(i)
!            rho(i),p(i),coh(i),fai(i)!,u(i)
            vxz(i)=(vx(1,i)**2+vx(2,i)**2)**0.5
          end do
           end if
      istatus5=CHDIR( ".." )
          sfs=0
          jfs=0
          cfs=0
      name2='monitor data/'
      istatus3=CHDIR( trim( name2 ) )
       open(20,file="90-1.txt")
!       open(22,file="damage.txt")
!       open(23,file="3.txt",position="append")
!       open(24,file="ALL.txt",position="append")
! ========= 房屋监测 - 基于初始标记的永久追踪 =========
n_house = 0
n_facade = 0
hsml_min_house = 1.0d30
x_house_max = -1.0d30

! 初始化所有为非房屋粒子
do i = 1, ntotal
   is_house(i) = .false.
   is_house_facade(i) = .false.
end do

! 标记初始的房屋粒子
if (house_initialized) then
   do k = 1, n_house_total
      i = house_particles(k)
      if (i > 0 .and. i <= ntotal) then
         is_house(i) = .true.
         n_house = n_house + 1

         if (hsml(i) < hsml_min_house) hsml_min_house = hsml(i)
         if (x(1,i) > x_house_max) x_house_max = x(1,i)
      endif
   end do
endif

! 如果没有找到房屋粒子，尝试重新初始化
if (n_house == 0 .and. .not.house_initialized) then
   write(*,*) 'Warning: No house particles found, attempting to identify...'
   ! 这里可以添加基于坐标的初始识别作为备用方案
endif

! ========= 关键修改：基于损伤比例的接触检测 =========
contact_detected = .false.
n_contact_particles = 0

! 先计算房屋损伤统计
if (n_house > 0) then
   ! 1) 选取"靠滑坡一侧立面"
   dxh_facade = 2.0d0 * hsml_min_house
   n_facade = 0
   do i = 1, ntotal
      if (is_house(i)) then
         if ( x(1,i) >= x_house_max - dxh_facade ) then
            is_house_facade(i) = .true.
            n_facade = n_facade + 1
         else
            is_house_facade(i) = .false.
         end if
      end if
   end do

   ! 2) 计算损伤统计
   damage_threshold = 1.0d-6
   contact_damage_ratio_threshold = 1.0d-2  ! 1% 损伤比例阈值

   dmg_sum_house = 0.0d0
   n_damaged_house = 0
   dmg_max_house = 0.0d0

   do i = 1, ntotal
      if (is_house(i)) then
         current_damage = damage_index(i)
         dmg_sum_house = dmg_sum_house + current_damage

         if (current_damage > dmg_max_house) dmg_max_house = current_damage
         if (current_damage > damage_threshold) then
            n_damaged_house = n_damaged_house + 1
         endif
      end if
   end do

   ! 计算平均损伤和损伤比例
   if (n_house > 0) then
      dmg_mean_house = dmg_sum_house / dble(n_house)
      damage_ratio = dble(n_damaged_house) / dble(n_house)
   else
      dmg_mean_house = 0.0d0
      damage_ratio = 0.0d0
   end if

   ! 接触判定：基于损伤比例超过0.1%
   if (damage_ratio > contact_damage_ratio_threshold) then
      contact_detected = .true.
      n_contact_particles = n_damaged_house  ! 接触粒子数 = 损伤粒子数
   else
      contact_detected = .false.
      n_contact_particles = 0
   end if

   ! 3) 计算立面冲击力（无论是否接触都计算，用于输出）
   F_impact_total = 0.0d0
   do i = 1, ntotal
      if (is_house(i)) then
         F_impact_total = F_impact_total + abs(sigxx(i)*hsml(i)*hsml(i))
      end if
   end do

   if (n_facade > 0) then
      F_impact_mean = F_impact_total / dble(n_facade)
   else
      F_impact_mean = 0.0d0
   end if
else
   F_impact_total = 0.0d0
   F_impact_mean = 0.0d0
   dmg_mean_house = 0.0d0
   dmg_max_house = 0.0d0
   damage_ratio = 0.0d0
   contact_detected = .false.
   n_contact_particles = 0
end if

! ========= 关键修改：只有检测到接触时才计算详细监测值 =========
if (contact_detected) then  ! 一旦有显著损伤就监测

   ! 4) 详细损伤计算
   dmg_sum_facade = 0.0d0
   n_damaged_facade = 0
   n_completely_damaged = 0   ! 完全破坏计数

   do i = 1, ntotal
      if (is_house(i)) then
         current_damage = damage_index(i)

         if (is_house_facade(i)) then
            dmg_sum_facade = dmg_sum_facade + current_damage
            if (current_damage > damage_threshold) n_damaged_facade = n_damaged_facade + 1
         end if

         if (current_damage >= 0.95d0) n_completely_damaged = n_completely_damaged + 1  ! 完全破坏
      end if
   end do

   ! 计算立面平均损伤和完全破坏比例
   if (n_facade > 0) then
      dmg_mean_facade = dmg_sum_facade / dble(n_facade)
   else
      dmg_mean_facade = 0.0d0
   end if

   complete_damage_ratio = dble(n_completely_damaged) / dble(n_house)  ! 完全破坏比例

   ! 5) 修正的能量监测
   KE_house = 0.0d0
   IE_house = 0.0d0
   KE_impact_induced = 0.0d0
   total_house_mass = 0.0d0

   ! 初始化基准速度（在真正的第一步记录）
   if (itimestep == nstart+1) then
      do i = 1, ntotal
         if (is_house(i)) then
            initial_vx(i) = vx(1,i)
            initial_vy(i) = vx(2,i)
            if (dim == 3) initial_vz(i) = vx(3,i)
         end if
      end do
      total_input_energy = 0.0d0
      initial_KE_house = 0.0d0
      do i = 1, ntotal
         if (is_house(i)) then
            vmag2 = vx(1,i)*vx(1,i)
            if (dim >= 2) vmag2 = vmag2 + vx(2,i)*vx(2,i)
            if (dim == 3) vmag2 = vmag2 + vx(3,i)*vx(3,i)
            initial_KE_house = initial_KE_house + 0.5d0 * mass(i) * vmag2
         end if
      end do
   end if

   do i = 1, ntotal
      if (is_house(i)) then
         ! 计算总动能
         vmag2 = vx(1,i)*vx(1,i)
         if (dim >= 2) vmag2 = vmag2 + vx(2,i)*vx(2,i)
         if (dim == 3) vmag2 = vmag2 + vx(3,i)*vx(3,i)
         KE_house = KE_house + 0.5d0 * mass(i) * vmag2

         ! 计算由于冲击获得的速度对应的动能
         delta_vx = vx(1,i) - initial_vx(i)
         delta_vy = vx(2,i) - initial_vy(i)
         if (dim == 3) then
            delta_vz = vx(3,i) - initial_vz(i)
         else
            delta_vz = 0.0d0
         end if

         delta_vmag2 = delta_vx*delta_vx + delta_vy*delta_vy + delta_vz*delta_vz
         KE_impact_induced = KE_impact_induced + 0.5d0 * mass(i) * delta_vmag2

         IE_house = IE_house + mass(i) * u(i)
         total_house_mass = total_house_mass + mass(i)
      end if
   end do

   ! 计算冲击力做功
   impact_work_increment = 0.0d0
   do i = 1, ntotal
      if (is_house(i)) then
         impact_force_x = abs(sigxx(i)*hsml(i)*hsml(i))  ! 绝对值
         displacement_increment = vx(1,i) * dt
         impact_work_increment = impact_work_increment + impact_force_x * abs(displacement_increment)
      end if
   end do

   ! 累积总输入能量
   if (itimestep > nstart+1) then
      total_input_energy = total_input_energy + impact_work_increment
   end if

   ! 计算能量转化率
   if (abs(total_input_energy) > 1.0d-10) then
      energy_conversion_rate = KE_impact_induced / total_input_energy
      energy_conversion_rate = max(-1.0d0, min(1.0d0, energy_conversion_rate))
   else
      energy_conversion_rate = 0.0d0
   end if

   ! 计算由于冲击获得的速度统计
   impact_induced_velocity_mag = 0.0d0
   impact_induced_velocity_x = 0.0d0
   impact_induced_velocity_y = 0.0d0
   do i = 1, ntotal
      if (is_house(i)) then
         delta_vx = vx(1,i) - initial_vx(i)
         delta_vy = vx(2,i) - initial_vy(i)
         impact_induced_velocity_x = impact_induced_velocity_x + mass(i) * delta_vx
         impact_induced_velocity_y = impact_induced_velocity_y + mass(i) * delta_vy
      end if
   end do
   if (total_house_mass > 0.0d0) then
      impact_induced_velocity_x = impact_induced_velocity_x / total_house_mass
      impact_induced_velocity_y = impact_induced_velocity_y / total_house_mass
      impact_induced_velocity_mag = sqrt(impact_induced_velocity_x**2 + impact_induced_velocity_y**2)
   end if

else
   ! ========= 未检测到接触时，详细监测值设为0 =========
   F_impact_total = 0.0d0
   F_impact_mean = 0.0d0
   dmg_mean_facade = 0.0d0
   complete_damage_ratio = 0.0d0
   n_damaged_facade = 0
   total_input_energy = 0.0d0
   KE_impact_induced = 0.0d0
   energy_conversion_rate = 0.0d0
   impact_work_increment = 0.0d0
   impact_induced_velocity_x = 0.0d0
   impact_induced_velocity_y = 0.0d0
   impact_induced_velocity_mag = 0.0d0
   if (itimestep > nstart+1) then
      KE_house = initial_KE_house  ! 保持初始动能
   else
      KE_house = 0.0d0
   end if
end if

! 6) 分别写三个文件（追加）

! impact_force.txt - 6个变量
open(26, file="impact_force.txt",position="append")
write(26,'(4(e14.8,","),L1,",",e14.8)') &
      itimestep*dt*100.0d0, F_impact_total, F_impact_mean, dble(n_facade), &
      contact_detected, dble(n_contact_particles)
close(26)

! damage_index.txt - 6个变量
open(27, file="damage_index.txt",position="append")
write(27,'(7(e14.8,","),L1)') &
      itimestep*dt*100.0d0, dmg_mean_house, dmg_max_house, &
      dble(n_house), damage_ratio, complete_damage_ratio, &
      dble(n_damaged_house), contact_detected
close(27)

! energy_index.txt - 10个变量
open(28, file="energy_index.txt",position="append")
write(28,'(9(e14.8,","),L1)') &
      itimestep*dt*100.0d0, total_input_energy, KE_impact_induced, &
      energy_conversion_rate, KE_house, impact_work_increment, &
      impact_induced_velocity_x, impact_induced_velocity_y, impact_induced_velocity_mag, &
      contact_detected
close(28)

       open(21,file="liexi.txt")
            do i=1,ntotal
            if(itype(i)==4)then
            cfs=cfs+1

            end if

            if(itype(i)>=2 .and. itype(i)<=3 )then
            sfs=sfs+1
            end if
!剪切裂纹
            if(itype(i)==3.)then
            jfs=jfs+1
            end if
            if (i == 24220)then
            write(21,1002)itimestep*dt*10,sfs,jfs,sfs-jfs,sfs/(24200.0-cfs)
            endif
            enddo
           write(*,*) cfs


!总位移，总速度与温度
            write(20,1001)itimestep*dt*10,&
            zongweiyi(27695),zongweiyi(25107),zongweiyi(20600),zongweiyi(52128),&
            vxz(27695),vxz(25107),vxz(20600),vxz(52128),&
            wd(27695),wd(25107),wd(20600),wd(52128)
!            write(22,1001)itimestep*dt*10, sfs/(24200-sum(joint_particles))
      istatus4=CHDIR( ".." )
endif
130     format(e14.8,20(","e14.8))
1001     format(e14.8,12(","e14.8))
1002     format(e14.8,",",i6,2(","i6),","e14.8)



      enddo
      nstart=current_ts
        close(13)
       close(20)
       close(21)
!       close(22)
!       close(23)
!       close(24)
      end
