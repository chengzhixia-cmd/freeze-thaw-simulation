subroutine av_vel(ntotal, mass, niac, pair_i, pair_j, &
                 w, vx, rho, av, wd, av_wd, itype)

!----------------------------------------------------------------------
!c     Enhanced Subroutine to calculate average velocity and temperature
!c     for preventing penetration and smoothing temperature fields
!c
!c     ntotal : Number of particles                                  [in]
!c     mass   : Particle masses                                      [in]
!c     niac   : Number of interaction pairs                          [in]
!c     pair_i : List of first partner of interaction pair            [in]
!c     pair_j : List of second partner of interaction pair           [in]
!c     w      : Kernel for all interaction pairs                     [in]
!c     vx     : Velocity of each particle                            [in]
!c     rho    : Density of each particle                             [in]
!c     wd     : Temperature of each particle                         [in]
!c     av     : Average velocity of each particle                   [out]
!c     av_wd  : Average temperature correction                     [out]
!c     itype  : Particle type                                        [in]

implicit none
include 'param.inc'

integer ntotal, niac, pair_i(max_interaction), pair_j(max_interaction)
double precision mass(maxn), w(max_interaction), vx(dim, maxn), &
                 rho(maxn), av(dim, maxn), wd(maxn), av_wd(maxn)
integer i, j, k, d, itype(maxn)
double precision vcc, dvx(dim), epsilon_v(maxn), epsilon_t(maxn), &
                 temp_diff, h_ij, rho_ij

! 初始化参数和数组
do i = 1, ntotal
    ! 速度平滑参数 - 基于粒子类型
    if (itype(i) == 1) then  ! 岩石/土壤
        epsilon_v(i) = 0.005
    else if (itype(i) >= 2 ) then  ! 冰/水
        epsilon_v(i) = 0.005
    end if

    ! 温度平滑参数 - 独立设置
    ! 对温度梯度大的区域使用更强的平滑
    if (itype(i) == 1) then  ! 岩石/土壤
        epsilon_t(i) = 0.01d0
    else if (wd(i)<0 .and. itype(i) >= 2) then  ! 冰
        epsilon_t(i) = 0.023d0
    else if (wd(i)>=0 .and. itype(i) >= 2) then  ! 水/相变区
        epsilon_t(i) = 0.023d0
    end if

    ! 初始化输出数组
    do d = 1, dim
        av(d, i) = 0.d0
    end do
    av_wd(i) = 0.d0
end do

! 主循环 - 计算速度和温度的平均值
do k = 1, niac
    i = pair_i(k)
    j = pair_j(k)

    ! 计算中间量
    rho_ij = 0.5d0 * (rho(i) + rho(j))
    h_ij = w(k) / rho_ij

    do d = 1, dim
        ! 速度差
        dvx(d) = vx(d, i) - vx(d, j)

        ! 速度平滑项
        av(d, i) = av(d, i) - 2.d0 * mass(j) * dvx(d) * h_ij
        av(d, j) = av(d, j) + 2.d0 * mass(i) * dvx(d) * h_ij
    end do

    ! 温度平滑项
    temp_diff = wd(i) - wd(j)
    av_wd(i) = av_wd(i) - mass(j) * temp_diff * h_ij
    av_wd(j) = av_wd(j) + mass(i) * temp_diff * h_ij
end do

! 应用平滑系数
do i = 1, ntotal
    do d = 1, dim
        av(d, i) = epsilon_v(i) * av(d, i)
    end do
    av_wd(i) = epsilon_t(i) * av_wd(i)
end do

end subroutine
!subroutine av_vel(ntotal,mass,niac,pair_i,pair_j,&
!     &           w, vx, rho, av,itype)
!
!!c----------------------------------------------------------------------
!!c     Subroutine to calculate the average velocity to correct velocity
!!c     for preventing.penetration (monaghan, 1992)
!!
!!c     ntotal : Number of particles                                  [in]
!!c     mass   : Particle masses                                      [in]
!!c     niac   : Number of interaction pairs                          [in]
!!c     pair_i : List of first partner of interaction pair            [in]
!!c     pair_j : List of second partner of interaction pair           [in]
!!c     w      : Kernel for all interaction pairs                     [in]
!!c     vx     : Velocity of each particle                            [in]
!!c     rho    : Density of each particle                             [in]
!!c     av     : Average velocityof each particle                    [out]
!
!      implicit none
!      include 'param.inc'
!
!      integer ntotal, niac, pair_i(max_interaction),&
!     &        pair_j(max_interaction)
!      double precision   mass(maxn),w(max_interaction),&
!     &       vx(dim,maxn), rho(maxn), av(dim, maxn),x(dim,maxn)
!      integer i,j,k,d,itype(maxn)
!      double precision   vcc, dvx(dim), epsilon(maxn),dx(maxn),ax(dim,maxn)
!
!!c     epsilon --- a small constants chosen by experence, may lead to instability.
!!c     for example, for the 1 dimensional shock tube problem, the E <= 0.3
!
!do i=1, ntotal
!if ( itype(i)==1) then
!      epsilon(i) = 0.01!0.005!0.4
!      elseif(itype(i)>=2)then
!      epsilon(i) = 0.023!0.002!0.05
!endif
!enddo
!      do i = 1, ntotal
!        do d = 1, dim
!          av(d,i) = 0.
!        enddo
!      enddo
!
!      do k=1,niac
!        i = pair_i(k)
!        j = pair_j(k)
!        do d=1,dim
!          dvx(d) = vx(d,i) - vx(d,j)
!          av(d, i) = av(d,i) - 2*mass(j)*dvx(d)/(rho(i)+rho(j))*w(k)
!          av(d, j) = av(d,j) + 2*mass(i)*dvx(d)/(rho(i)+rho(j))*w(k)
!        enddo
!      enddo
!
!      do i = 1, ntotal
!        do d = 1, dim
!          av(d,i) = epsilon(i) * av(d,i)
!        enddo
!      enddo
!!
!!      end
!
!
!!!!
!!      do k=1,niac
!!        i = pair_i(k)
!!        j = pair_j(k)
!!        do d=1,dim
!!          dx(d) = x(d,i) - x(d,j)
!!          ax(d, i) = ax(d,i) - 2*mass(j)*dx(d)/(rho(i)+rho(j))*w(k)
!!          ax(d, j) = ax(d,j) + 2*mass(i)*dx(d)/(rho(i)+rho(j))*w(k)
!!        enddo
!!      enddo
!!
!!      do i = 1, ntotal
!!        do d = 1, dim
!!          ax(d,i) = epsilon(i) * ax(d,i)
!!        enddo
!!      enddo
!
!
!
!      end
