subroutine input(x, vx, mass, rho, p, u, itype, hsml, ntotal, ntotal1, &
                ntotal2, ntotal3, EE, miu, coh, fai, KL, faifai, cohcoh, wd, st, stype, dtype)
! 非均质岩边坡模型
      implicit none
      include 'param.inc'
      integer itype(maxn), ntotal, ntotal1, ntotal2, ntotal3
      double precision x(dim, maxn), vx(dim, maxn), mass(maxn), &
                       p(maxn), u(maxn), hsml(maxn), rho(maxn), &
                       faifai, cohcoh
      double precision EE(maxn),m,miu(maxn),WB(maxn),coh(maxn), fai(maxn), KL(maxn), &
                      wd(maxn), st(maxn), dx, SRF
      integer i, j, k, seed(33), dtype(maxn), stype(maxn), ii, k1,jx,jy
      real(8) xrr, rand_num
      double precision x_pos, y_pos
      double precision total_length, total_height
      doubleprecision ce,houdu,length,l,yi,hou,yid,jieju,angle
      doubleprecision x_center, y_center, crack_length, crack_width
      doubleprecision crack_angle, cos_angle, sin_angle
      doubleprecision x_rot, y_rot, x_local, y_local
      real(8) :: rand_perturb_x, rand_perturb_y

        m=20
        do k=1,33
        seed=3
        enddo
        call random_seed(put=seed)

      total_length = 60.0
      total_height = 120.0
      dx = 0.5
      SRF = 1.0
      ntotal = 0

! ====================== 1. 生成粒子 ======================
      write(*,*) '  Generating rock matrix particles...'
      do i = 1, nint(total_length/dx)
          do j = 1, nint(total_height/dx)
            call random_number(rand_perturb_x)
            call random_number(rand_perturb_y)
            x_pos = (i-1)*dx + (rand_perturb_x - 0.5) * 0.2 * dx
            y_pos = (j-1)*dx + (rand_perturb_y - 0.5) * 0.2 * dx
            ntotal = ntotal + 1
            x(1, ntotal) = x_pos
            x(2, ntotal) = y_pos
          enddo
      enddo
      write(*,*) '  Total particles generated: ', ntotal

! ====================== 2. 初始化属性 (回归单一物理场) ======================
      do i = 1, ntotal
          EE(i) = 5e9
          rho(i) = 2306.0
          miu(i) = 0.0
          fai(i) = 0.0
          coh(i) = 16.0e6
          KL(i)  = 18.0e6
          wd(i) = 20.0
          vx(1, i) = 0.0
          vx(2, i) = 0.0
          hsml(i) = 1.0*dx
          mass(i) = rho(i) * hsml(i)**2
          p(i) = 0.0
          u(i) = 357.1

          call random_number(xrr)
          WB(i)=(-log(xrr))**(1/m)
          coh(i)=coh(i)*WB(i)
          KL(i)=KL(i)*WB(i)

          itype(i) = 1
          stype(i) = 0
          dtype(i) = 1
      enddo

      x_center = total_length/2.0
      y_center = total_height/2.0
      crack_length = 10
      crack_width = 2
      crack_angle = 30.0
      cos_angle = cos(crack_angle * 3.1415926/180.0)
      sin_angle = sin(crack_angle * 3.1415926/180.0)

! ====================== 3. 标记预制裂缝 ======================
      do i = 1, ntotal
        x_local = x(1,i) - x_center
        y_local = x(2,i) - y_center
        x_rot = x_local * cos_angle + y_local * sin_angle
        y_rot = -x_local * sin_angle + y_local * cos_angle

        if (abs(x_rot) <= crack_length/2.0 .and. abs(y_rot) <= crack_width/2.0) then
            stype(i) = 1
            itype(i)=4
            coh(i)=0.
            KL(i)=0.
            cycle
        endif
      enddo

!! ====================== 3.5 诱导区 (单一过程区，不分段) ======================
!      write(*,*) '  Setting up Fracture Process Zone (FPZ)...'
!      do i = 1, ntotal
!        if (stype(i) == 0 .and. itype(i) == 1) then
!            x_local = x(1,i) - x_center
!            y_local = x(2,i) - y_center
!            x_rot = x_local * cos_angle + y_local * sin_angle
!            y_rot = -x_local * sin_angle + y_local * cos_angle
!
!
!
!            if ( abs(y_rot) < 1.5 * dx .and. &
!                 abs(x_rot) >= (crack_length/2.0 + 0.1*dx) .and. &
!                 abs(x_rot) <= (crack_length/2.0 + 2.0*dx) ) then
!
!                 coh(i) = 0.05e6   ! 50 kPa
!                 KL(i)  = 1.0e20   ! 禁拉
!
!                 ! 刚度保持不变！(避免软化导致的膨胀)
!                 EE(i) = 4e9
!            endif
!        endif
!      enddo

! ====================== 4. 边界 ======================
      write(*,*) '  Setting boundary conditions (Fixed)...'
      do i = 1, ntotal
          x_pos = x(1,i)
          y_pos = x(2,i)
          if (x_pos < dx) then
              stype(i) = 2
              dtype(i) = 3
          endif
          if (x_pos > total_length - 2*dx) then
              stype(i) = 2
              dtype(i) = 3
          endif
          if (y_pos > total_height - 2*dx) then
              stype(i) = 2
              dtype(i) = 3
          endif
          if (y_pos < dx) then
              dtype(i) = 3
              stype(i) = 2
          endif
      enddo

      write(*,*) '  Particle initialization completed.'
      write(*,*) '  Total particles: ', ntotal

      contains
end subroutine input
